#include "projected_links.h"
#include "flat_key_map.h"
#include "log.h"
#include "recmosh.h"
#include "shell.h"
#include "tensor_me.h"
#include "threej.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <gsl/gsl_sf_coupling.h>
#include <map>
#include <memory>
#include <unordered_map>

namespace lca {

double clebsch( int ja, int ma, int jb, int mb, int J, int M )
{
    const double phase = ((ja-jb+M) & 1)? -1. : 1.;
    return phase*sqrt( 2.*J+1. )*threej::local().get( 2*ja, 2*jb, 2*J, 2*ma, 2*mb, -2*M );
}

double recoupling( int lp, int S, int j, int L, int Lambda, int J )
{
    double sum= 0.;
    for( int MS= -S; MS <= S; MS++ ) { // at M = J, the result does not depend on M
        const int mu = J-MS;
        const double cg = clebsch( Lambda, mu, S, MS, J, J );
        if( cg == 0. ) {
            continue;
        }
        for( int ML= -L; ML <= L; ML++ ) {
            const int mlp = mu-ML;
            sum+= cg*clebsch( lp, mlp, L, ML, Lambda, mu )*clebsch( lp, mlp, S, MS, j, mlp+MS )*clebsch( j, mlp+MS, L, ML, J, J );
        }
    }
    return sum;
}

VectorCoupling::VectorCoupling( int jA, int LA, int jB, int LB )
    : jA( jA ), LA( LA ), jB( jB ), LB( LB ), ref{ 0, 0, 0, 0 }, largest( 0. )
{
    for( int mjA= -jA; mjA <= jA; mjA++ ) {
        for( int MLA= -LA; MLA <= LA; MLA++ ) {
            for( int mjB= std::max( -jB, mjA-1 ); mjB <= std::min( jB, mjA+1 ); mjB++ ) {
                const Projections m = { mjA, MLA, mjB, mjA+MLA-mjB };
                const double g = G( m );
                if( std::fabs( g ) > std::fabs( largest )+1e-12 ) { // 1e-12: the choice does not depend on rounding
                    largest = g;
                    ref = m;
                }
            }
        }
    }
}

double VectorCoupling::G( const Projections& m ) const
{
    const int q = m.mjA-m.mjB;
    if( std::abs( q ) > 1 || std::abs( m.MLB ) > LB || m.MLA != m.MLB-q ) {
        return 0.;
    }
    return ((q & 1)? -1. : 1.)*clebsch( jB, m.mjB, 1, q, jA, m.mjA )*clebsch( LB, m.MLB, 1, -q, LA, m.MLA );
}

double VectorCoupling::ratio( int J ) const
{
    double sum= 0.; // at M = J
    for( int mjA= std::max( -jA, J-LA ); mjA <= std::min( jA, J+LA ); mjA++ ) {
        for( int mjB= std::max( std::max( -jB, J-LB ), mjA-1 ); mjB <= std::min( std::min( jB, J+LB ), mjA+1 ); mjB++ ) {
            sum+= clebsch( jA, mjA, LA, J-mjA, J, J )*clebsch( jB, mjB, LB, J-mjB, J, J )*G( { mjA, J-mjA, mjB, J-mjB } );
        }
    }
    return sum/largest;
}

double VectorCoupling::unit_vector() const
{
    return largest*clebsch( LB, 0, 1, 0, LA, 0 )*std::sqrt( ( 2.*LB+1. )/( 2.*LA+1. ) );
}

std::vector<ShellPair> shell_pairs( int A, int Z )
{
    // occupation of the shells of one species: number of nucleons in shell i
    const auto occupation = []( int nucleons ) {
        int last, capacity;
        Shell::get_shell_max( nucleons, last, capacity );
        std::vector<int> n;
        for( int i= 0; i <= last; i++ ) {
            n.push_back( Shell::shells[i].getTwo_j()+1 );
        }
        n[last]-= capacity-nucleons;
        return n;
    };
    const std::vector<int> protons = occupation( Z ), neutrons = occupation( A-Z );
    const auto fraction = []( const std::vector<int>& n, int i ) {
        return double( n[i] )/( Shell::shells[i].getTwo_j()+1 );
    };
    const auto like = [&]( const std::vector<int>& n, int i1, int i2 ) {
        if( i1 > i2 || i2 >= (int)n.size() ) {
            return 0.;
        }
        if( i1 == i2 ) { // the 1/2 counts every pair once
            const double q = Shell::shells[i1].getTwo_j()+1;
            return 0.5*n[i1]*(n[i1]-1.)/( q*(q-1.) );
        }
        return fraction( n, i1 )*fraction( n, i2 );
    };
    std::vector<ShellPair> pairs;
    const int most = std::max( protons.size(), neutrons.size() );
    for( int i1= 0; i1 < most; i1++ ) {
        for( int i2= 0; i2 < most; i2++ ) {
            const bool np = i1 < (int)neutrons.size() && i2 < (int)protons.size();
            const ShellPair pair = { i1, i2, like( protons, i1, i2 ), like( neutrons, i1, i2 ), np? fraction( neutrons, i1 )*fraction( protons, i2 ) : 0. };
            if( pair.pp > 0. || pair.nn > 0. || pair.np > 0. ) {
                pairs.push_back( pair );
            }
        }
    }
    return pairs;
}

namespace {

/// Isospin factor <1/2 t1 1/2 t2|T MT> of an antisymmetrised pair, phase convention of Newcoef (2 t1, 2 t2: -1 neutron, 1 proton)
double isospin_factor( int two_t1, int two_t2, int T )
{
    const double cg = std::sqrt( 2.*T+1. )*threej::local().get( 1, 1, 2*T, two_t1, two_t2, -(two_t1+two_t2) );
    return two_t1+two_t2 != 0? -cg : cg;
}

} // namespace

EnergyShell::EnergyShell( int E ) : size( 0 )
{
    for( int S= 0; S <= 1; S++ ) {
        for( int n= 0; 2*n <= E; n++ ) {
            for( int l= 0; 2*n+l <= E; l++ ) {
                const int T = (l+S+1)%2; // antisymmetry: l+S+T odd
                for( int N= 0; 2*n+l+2*N <= E; N++ ) {
                    const int L = E-2*n-l-2*N;
                    for( int j= std::abs( l-S ); j <= l+S; j++ ) {
                        states.push_back( { n, l, S, j, T, N, L } );
                        offset.push_back( size );
                        size+= 2*std::min( j, L )+1;
                    }
                }
            }
        }
    }
}

std::vector<double> pair_overlaps( const EnergyShell& energy, const Shell& s1, const Shell& s2, const std::string& path )
{
    const int l1 = s1.getL(), l2 = s2.getL(), two_j1 = s1.getTwo_j(), two_j2 = s2.getTwo_j();
    const int Jlow = std::abs( two_j1-two_j2 )/2, Jhigh = (two_j1+two_j2)/2;
    const int Lambda_low = std::abs( l1-l2 ), Lambda_high = l1+l2;
    const int nJ = Jhigh-Jlow+1, nLambda = Lambda_high-Lambda_low+1;
    RecMosh& mosh = RecMosh::createRecMosh( s1.getN(), l1, s2.getN(), l2, path );

    // jj -> LS recoupling of the two nucleons
    std::vector<double> ninej( 2*nJ*nLambda );
    for( int S= 0; S <= 1; S++ ) {
        for( int Lambda= Lambda_low; Lambda <= Lambda_high; Lambda++ ) {
            for( int J= std::max( Jlow, std::abs( Lambda-S ) ); J <= std::min( Jhigh, Lambda+S ); J++ ) {
                ninej[ (S*nLambda+Lambda-Lambda_low)*nJ+J-Jlow ] = std::sqrt( (two_j1+1.)*(two_j2+1.)*(2.*S+1.)*(2.*Lambda+1.) )
                    * gsl_sf_coupling_9j( 2*l1, 1, two_j1, 2*l2, 1, two_j2, 2*Lambda, 2*S, 2*J );
            }
        }
    }

    std::vector<double> R( energy.size, 0. );
    std::vector<double> brackets( nLambda );
    for( size_t i= 0; i < energy.states.size(); i++ ) {
        const ProjectedLinks::State& st = energy.states[i];
        const int low = std::max( Lambda_low, std::abs( st.l-st.L ) ), high = std::min( Lambda_high, st.l+st.L );
        if( i == 0 || st.n != energy.states[i-1].n || st.l != energy.states[i-1].l || st.N != energy.states[i-1].N ) { // independent of S, j
            for( int Lambda= low; Lambda <= high; Lambda++ ) {
                brackets[Lambda-Lambda_low] = mosh.getCoefficient( st.n, st.l, st.N, st.L, Lambda );
            }
        }
        const int Jmin = std::abs( st.j-st.L );
        for( int J= std::max( Jmin, Jlow ); J <= std::min( st.j+st.L, Jhigh ); J++ ) {
            double sum= 0.;
            for( int Lambda= std::max( low, std::abs( J-st.S ) ); Lambda <= std::min( high, J+st.S ); Lambda++ ) {
                const double sixj = std::sqrt( (2.*Lambda+1.)*(2.*st.j+1.) )*gsl_sf_coupling_6j( 2*st.j, 2*st.L, 2*J, 2*Lambda, 2*st.S, 2*st.l );
                sum+= ((st.j+Lambda+st.S+st.L) & 1? -1. : 1.)*sixj*ninej[ (st.S*nLambda+Lambda-Lambda_low)*nJ+J-Jlow ]*brackets[Lambda-Lambda_low];
            }
            R[ energy.offset[i]+J-Jmin ] = std::sqrt( 2. )*sum; // 1/sqrt(2) of the antisymmetrisation times 1-(-1)^(l+S+T) = 2
        }
    }
    return R;
}

/**
 * @brief The overlaps R_J of the states with the pairs of shells, times the square root of (2J+1)*weight: one matrix [state][pair] for every J.
 *
 * Only the pairs of shells that can be coupled to J are columns, those of pp, nn and np pairs next to each other, so a strength is a scalar product of two rows.
 */
class ProjectedLinks::Overlaps
{
public:
    enum Type { PP, NN, NP, TYPES };
    /// @param states the states @param offset position of J = |j-L| of every state in the arrays of add()
    Overlaps( const std::vector<State>& states, const std::vector<size_t>& offset ) : states( states ), offset( offset )
    {
        for( size_t a= 0; a < states.size(); a++ ) {
            const int Jmin = std::abs( states[a].j-states[a].L ), Jmax = states[a].j+states[a].L;
            first_row.push_back( row.size() );
            if( Jmax >= (int)matrices.size() ) matrices.resize( Jmax+1 );
            for( int J= Jmin; J <= Jmax; J++ ) {
                row.push_back( matrices[J].states.size() );
                matrices[J].states.push_back( offset[a]+J-Jmin );
            }
        }
    }
    /// Announces the columns of the pairs of shells, all before the first add(). @param pairs the pairs of shells
    void set_pairs( const std::vector<const ShellPair*>& pairs )
    {
        for( size_t J= 0; J < matrices.size(); J++ ) {
            Matrix& m = matrices[J];
            for( int t= 0; t < TYPES; t++ ) {
                m.begin[t]= m.columns;
                for( const ShellPair* p : pairs ) {
                    m.column.push_back( weight( *p, t ) > 0. && couples( *p, J )? m.columns++ : -1 );
                }
            }
            m.begin[TYPES]= m.columns;
            m.values.assign( m.states.size()*m.columns, 0. );
        }
        number= pairs.size();
    }
    /**
     * @brief Stores the overlaps of one pair of shells; for different pairs it can be called in parallel.
     * @param k number of the pair in set_pairs() @param pair the pair
     * @param type which kind of pairs has these overlaps
     * @param R [offset of the state + J-|j-L|]
     */
    void add( size_t k, const ShellPair& pair, int type, const std::vector<double>& R )
    {
        for( size_t J= 0; J < matrices.size(); J++ ) {
            Matrix& m = matrices[J];
            const int column = m.column[type*number+k];
            if( column < 0 ) continue;
            const double factor = std::sqrt( ( 2.*J+1. )*weight( pair, type ) );
            for( size_t i= 0; i < m.states.size(); i++ ) m.values[i*m.columns+column]= factor*R[m.states[i]];
        }
    }
    /// @param a, b states @param J total angular momentum that both can have @param type kind of pairs @return sum over the pairs of shells
    double product( size_t a, size_t b, int J, int type ) const
    {
        const Matrix& m = matrices[J];
        const double *x = m.values.data()+position( a, J )*m.columns, *y = m.values.data()+position( b, J )*m.columns;
        double sum= 0.;
        #pragma omp simd reduction( + : sum )
        for( int k= m.begin[type]; k < m.begin[type+1]; k++ ) sum+= x[k]*y[k];
        return sum;
    }

private:
    struct Matrix {
        std::vector<size_t> states; ///< position in the arrays of add() of every row
        std::vector<int> column; ///< [type*number of pairs + pair], -1: none
        std::array<int, TYPES+1> begin; ///< first column of every type
        int columns= 0;
        std::vector<double> values;
    };
    static double weight( const ShellPair& p, int type ) { return type == PP? p.pp : type == NN? p.nn : p.np; }
    static bool couples( const ShellPair& p, int J )
    {
        const int two_j1 = Shell::shells[p.i1].getTwo_j(), two_j2 = Shell::shells[p.i2].getTwo_j();
        return 2*J >= std::abs( two_j1-two_j2 ) && 2*J <= two_j1+two_j2;
    }
    size_t position( size_t a, int J ) const { return row[ first_row[a]+J-std::abs( states[a].j-states[a].L ) ]; }

    const std::vector<State>& states;
    const std::vector<size_t>& offset;
    std::vector<size_t> first_row, row; ///< row in the matrix of J of every state and J
    std::vector<Matrix> matrices; ///< [J]
    size_t number= 0;
};

ProjectedLinks::ProjectedLinks( const std::vector<ShellPair>& pairs, const std::string& mosh_path )
{
    std::map< int, std::vector<const ShellPair*> > by_energy; // the pair states have the oscillator energy of the two nucleons
    for( const ShellPair& p : pairs ) {
        const Shell& s1 = Shell::shells[p.i1];
        const Shell& s2 = Shell::shells[p.i2];
        by_energy[ 2*s1.getN()+s1.getL()+2*s2.getN()+s2.getL() ].push_back( &p );
    }
    for( const auto& entry : by_energy ) {
        const std::vector<const ShellPair*>& shells = entry.second;
        const EnergyShell energy( entry.first );
        Overlaps overlaps( energy.states, energy.offset );
        overlaps.set_pairs( shells );
        #pragma omp parallel for schedule( dynamic, 1 )
        for( size_t k= 0; k < shells.size(); k++ ) {
            const std::vector<double> R = pair_overlaps( energy, Shell::shells[shells[k]->i1], Shell::shells[shells[k]->i2], mosh_path );
            for( int t= 0; t < Overlaps::TYPES; t++ ) overlaps.add( k, *shells[k], t, R ); // the radial functions are the same for protons and neutrons
        }
        add_links( energy.states, overlaps, 1e-14 );
    }
}

ProjectedLinks::ProjectedLinks( const std::vector<ShellPair>& pairs, const MeanField& field, const std::string& mosh_path, double cut )
{
    for( int parity= 0; parity <= 1; parity++ ) { // of the pair; it separates the states with even and odd energies
        std::vector<const ShellPair*> shells;
        int Emax= -1;
        std::vector< std::array<MeanField::Expansion, 4> > c; // of every pair: first nucleon proton, neutron; second nucleon proton, neutron
        for( const ShellPair& p : pairs ) {
            const int l1 = Shell::shells[p.i1].getL(), l2 = Shell::shells[p.i2].getL();
            if( ((l1+l2) & 1) != parity ) {
                continue;
            }
            shells.push_back( &p );
            c.emplace_back();
            if( p.pp > 0. ) c.back()[0]= field.expansion( Species::Proton, p.i1 );
            if( p.nn > 0. || p.np > 0. ) c.back()[1]= field.expansion( Species::Neutron, p.i1 );
            if( p.pp > 0. || p.np > 0. ) c.back()[2]= field.expansion( Species::Proton, p.i2 );
            if( p.nn > 0. ) c.back()[3]= field.expansion( Species::Neutron, p.i2 );
            const int size1 = std::max( c.back()[0].size(), c.back()[1].size() ), size2 = std::max( c.back()[2].size(), c.back()[3].size() );
            Emax= std::max( Emax, 2*size1-2+l1+2*size2-2+l2 );
        }
        if( shells.empty() ) {
            continue;
        }
        // the states of all energies in one list
        std::vector<EnergyShell> energies;
        std::vector<State> all;
        std::vector<size_t> offset, start;
        size_t size= 0;
        for( int E= parity; E <= Emax; E+= 2 ) {
            energies.emplace_back( E );
            start.push_back( size );
            all.insert( all.end(), energies.back().states.begin(), energies.back().states.end() );
            for( size_t o : energies.back().offset ) offset.push_back( size+o );
            size+= energies.back().size;
        }
        // overlaps: sum over the products of oscillator functions
        Overlaps overlaps( all, offset );
        overlaps.set_pairs( shells );
        #pragma omp parallel for schedule( dynamic, 1 )
        for( size_t k= 0; k < shells.size(); k++ ) {
            const Shell& s1 = Shell::shells[shells[k]->i1];
            const Shell& s2 = Shell::shells[shells[k]->i2];
            const bool on[3] = { shells[k]->pp > 0., shells[k]->nn > 0., shells[k]->np > 0. };
            const int first[3] = { 0, 1, 1 }, second[3] = { 2, 3, 2 }; // np: nucleon 1 is the neutron
            std::array<std::vector<double>, 3> R; // pp, nn, np
            for( int t= 0; t < 3; t++ ) {
                if( on[t] ) R[t].assign( size, 0. );
            }
            const int size1 = std::max( c[k][0].size(), c[k][1].size() ), size2 = std::max( c[k][2].size(), c[k][3].size() );
            for( int n1= 0; n1 < size1; n1++ ) {
                for( int n2= 0; n2 < size2; n2++ ) {
                    double product[3];
                    for( int t= 0; t < 3; t++ ) {
                        const MeanField::Expansion &x = c[k][first[t]], &y = c[k][second[t]];
                        product[t]= on[t] && n1 < (int)x.size() && n2 < (int)y.size()? x[n1]*y[n2] : 0.;
                    }
                    if( std::max( std::fabs( product[0] ), std::max( std::fabs( product[1] ), std::fabs( product[2] ) ) ) < 1e-14 ) {
                        continue;
                    }
                    const int e = ( 2*n1+s1.getL()+2*n2+s2.getL()-parity )/2;
                    const std::vector<double> overlap = pair_overlaps( energies[e], Shell( n1, s1.getL(), s1.getTwo_j() ), Shell( n2, s2.getL(), s2.getTwo_j() ), mosh_path );
                    for( int t= 0; t < 3; t++ ) {
                        if( product[t] == 0. ) {
                            continue;
                        }
                        for( size_t i= 0; i < overlap.size(); i++ ) R[t][start[e]+i]+= product[t]*overlap[i];
                    }
                }
            }
            for( int t= 0; t < 3; t++ ) {
                if( on[t] ) overlaps.add( k, *shells[k], t, R[t] );
            }
        }
        add_links( all, overlaps, cut );
    }
}

void ProjectedLinks::add_links( const std::vector<State>& states, const Overlaps& overlaps, double cut )
{
    const double iso_pp = isospin_factor( 1, 1, 1 ), iso_nn = isospin_factor( -1, -1, 1 );
    const double iso_np[2] = { isospin_factor( -1, 1, 0 ), isospin_factor( -1, 1, 1 ) };
    const int first = state_list.size();
    state_list.insert( state_list.end(), states.begin(), states.end() );

    // |s_J(a,b)| <= bound(a) bound(b) (Cauchy-Schwarz inequality for every J and channel): most pairs of states can be left out without a calculation
    std::vector<double> bound( states.size(), 0. );
    #pragma omp parallel for schedule( static )
    for( size_t a= 0; a < states.size(); a++ ) {
        const int Ja = std::abs( states[a].j-states[a].L );
        for( int J= Ja; J <= states[a].j+states[a].L; J++ ) {
            for( int type= 0; type < Overlaps::TYPES; type++ ) bound[a]= std::max( bound[a], overlaps.product( a, a, J, type ) );
        }
        bound[a]= std::sqrt( bound[a] );
    }

    struct Row { // links of one first state, to keep the order independent of the threads
        std::vector<Stored> links;
        std::vector<double> values;
    };
    std::vector<Row> rows( states.size() );
    #pragma omp parallel for schedule( dynamic, 1 )
    for( size_t a= 0; a < states.size(); a++ ) {
        const State& sa = states[a];
        const int Ja = std::abs( sa.j-sa.L );
        std::vector<double> s; // of one link
        for( size_t b= a; b < states.size(); b++ ) {
            if( bound[a]*bound[b] <= cut ) {
                continue;
            }
            const State& sb = states[b];
            const int Jb = std::abs( sb.j-sb.L );
            const int Jmin = std::max( Ja, Jb ), Jmax = std::min( sa.j+sa.L, sb.j+sb.L );
            if( sa.S != sb.S || Jmin > Jmax ) {
                continue; // no contribution to a scalar operator summed over spin
            }
            s.clear();
            const bool like = sa.T == 1 && sb.T == 1;
            const double np_p = 0.5*iso_np[sa.T]*iso_np[sb.T]; // isospin projection of the np pairs: 1/2, and a sign for the neutron if T differs
            double largest= 0.;
            for( int J= Jmin; J <= Jmax; J++ ) {
                const double pp = like? overlaps.product( a, b, J, Overlaps::PP ) : 0., nn = like? overlaps.product( a, b, J, Overlaps::NN ) : 0., np = overlaps.product( a, b, J, Overlaps::NP );
                s.insert( s.end(), { iso_pp*iso_pp*pp, iso_nn*iso_nn*nn, np_p*np } );
                largest = std::max( largest, std::max( std::fabs( np ), std::max( std::fabs( pp ), std::fabs( nn ) ) ) );
            }
            if( largest > cut ) { // many strengths cancel, e.g. for a != b in closed shells
                rows[a].links.push_back( { first+(int)a, first+(int)b, Jmin, Jmax-Jmin+1, rows[a].values.size() } );
                rows[a].values.insert( rows[a].values.end(), s.begin(), s.end() );
            }
        }
    }
    size_t links= stored.size(), values= strengths.size();
    for( const Row& row : rows ) {
        links+= row.links.size();
        values+= row.values.size();
    }
    stored.reserve( links );
    strengths.reserve( values );
    for( Row& row : rows ) {
        for( Stored link : row.links ) {
            link.first+= strengths.size();
            stored.push_back( link );
        }
        strengths.insert( strengths.end(), row.values.begin(), row.values.end() );
        row= Row(); // free the memory
    }
}

ProjectedLinks::ProjectedLinks( const ProjectedLinks& all, const StateSelection& selection ) : state_list( all.state_list )
{
    for( Stored link : all.stored ) {
        const double weight = selection.weight( state_list[link.a], state_list[link.b] );
        if( weight == 0. ) continue;
        const double* source = all.strengths.data()+link.first;
        link.first= strengths.size();
        stored.push_back( link );
        for( int i= 0; i < 3*link.count; i++ ) strengths.push_back( source[i]*weight );
    }
}

ProjectedLinks::ProjectedLinks( const NucleusIso& nucleus )
{
    // the pair states with the index of their state without projections, M and the Clebsch-Gordan coefficients <j mj L ML|J M> for J = |j-L| ... j+L
    struct Projected {
        int state;
        int M;
        std::vector<double> cg;
    };
    std::map< std::array<int,7>, int > index;
    std::unordered_map< const IsoPaircoef*, Projected > projected;
    const std::map< std::string, IsoPaircoef >& coefs = nucleus.getIsoPaircoefs();
    projected.reserve( coefs.size() );
    for( const auto& entry : coefs ) {
        const IsoPaircoef& pc = entry.second;
        const State st = { pc.getn(), pc.getl(), pc.getS(), pc.getj(), pc.getT(), pc.getN(), pc.getL() };
        const std::array<int,7> key = {{ st.n, st.l, st.S, st.j, st.T, st.N, st.L }};
        const auto found = index.insert( std::make_pair( key, (int)state_list.size() ) );
        if( found.second ) {
            state_list.push_back( st );
        }
        Projected p = { found.first->second, pc.getmj()+pc.getML(), std::vector<double>() };
        for( int J= std::abs( st.j-st.L ); J <= st.j+st.L; J++ ) {
            p.cg.push_back( clebsch( st.j, pc.getmj(), st.L, pc.getML(), J, p.M ) );
        }
        projected.emplace( &pc, std::move( p ) );
    }

    FlatKeyMap<int> pairs; // (a,b) -> index in stored
    const auto accumulate = [&]( const Projected& A, const Projected& B, const Isolinkstrength& v, double weight ) {
        if( A.M != B.M || state_list[A.state].S != state_list[B.state].S ) {
            return; // no contribution to a scalar operator summed over spin
        }
        const bool ordered = A.state <= B.state;
        const Projected& first = ordered? A : B;
        const Projected& second = ordered? B : A;
        const State& a = state_list[first.state];
        const State& b = state_list[second.state];
        const int Ja = std::abs( a.j-a.L ), Jb = std::abs( b.j-b.L );
        const int Jmin = std::max( Ja, Jb ), Jmax = std::min( a.j+a.L, b.j+b.L );
        if( Jmin > Jmax ) {
            return;
        }
        const FlatKeyMap<int>::Key key = FlatKeyMap<int>::Key( first.state )*state_list.size() + second.state;
        const int* known = pairs.find( key );
        const int position = known? *known : (int)stored.size();
        if( !known ) {
            pairs.insert( key, position );
            stored.push_back( { first.state, second.state, Jmin, Jmax-Jmin+1, strengths.size() } );
            strengths.resize( strengths.size()+3*( Jmax-Jmin+1 ), 0. );
        }
        double* s = &strengths[stored[position].first];
        // isospin projection of the np pairs: factor 1/2, and a sign for the neutron if T differs (Strengths; manual, isospin projection part)
        const double val[3] = { v.pplink, v.nnlink, 0.5*v.nplink };
        for( int J= Jmin; J <= Jmax; J++ ) {
            for( int c= 0; c < 3; c++ ) s[3*( J-Jmin )+c]+= val[c]*(weight*first.cg[J-Ja]*second.cg[J-Jb]);
        }
    };
    for( const auto& entry : coefs ) {
        const IsoPaircoef& pc = entry.second;
        const Projected& A = projected.at( &pc );
        accumulate( A, A, pc.get_linkvalue(), 1. );
        for( const auto& link : pc.getLinksmap() ) { // a link is stored with one of its two states only
            const Projected& B = projected.at( link.first );
            // (A,B) and (B,A): one goes to s(a,b) and the other to s(b,a), or both to s(a,a)
            accumulate( A, B, link.second, A.state == B.state? 2. : 1. );
        }
    }
}

std::vector<OrbitalTable::Multipole> OrbitalTable::multipoles( int LA, int LB, const MultipoleRange& range )
{
    std::vector<Multipole> list;
    for( int lb= std::max( 0, LA-range.max ); lb <= LA+range.max; lb++ ) {
        for( int la= std::max( 0, LB-range.max ); la <= LB+range.max; la++ ) {
            if( (LA-LB+lb-la) & 1 ) {
                continue; // i^a[1+(-1)^a] vanishes for odd a
            }
            int qlow = std::max( std::max( std::abs( LA-lb ), std::abs( LB-la ) ), range.min );
            const int qhigh = std::min( std::min( LA+lb, LB+la ), range.max );
            if( (LA+lb+qlow) & 1 ) {
                qlow++; // the 3j symbols with zero projections vanish
            }
            if( qlow > qhigh ) {
                continue;
            }
            if( !range.resolve ) {
                list.push_back( { lb, la, -1 } );
                continue;
            }
            for( int q= qlow; q <= qhigh; q+= 2 ) {
                list.push_back( { lb, la, q } );
            }
        }
    }
    return list;
}

OrbitalTable::OrbitalTable( int lpA, int LA, int lpB, int LB, const MultipoleRange& range )
    : Lmin( std::max( std::abs( lpA-LA ), std::abs( lpB-LB ) ) ), Lmax( std::min( lpA+LA, lpB+LB ) ), entries( 0 )
{
    if( Lmin > Lmax ) {
        return;
    }
    threej::Table& t3 = threej::local();
    const std::vector<Multipole> list = multipoles( LA, LB, range );
    for( size_t i= 0; i < list.size(); i++ ) {
        const int lb = list[i].lb, la = list[i].la;
        if( (lpB+lb+lpA+la) & 1 ) {
            continue; // the parities of k from the two sides differ
        }
        int kmin= std::max( std::max( std::abs( lpB-lb ), std::abs( lpA-la ) ), range.kmin );
        if( (kmin+lpB+lb) & 1 ) {
            kmin++;
        }
        const int kmax = std::min( std::min( lpB+lb, lpA+la ), range.kmax );
        if( kmin > kmax ) {
            continue;
        }
        const Block block = { (int)i, kmin, (kmax-kmin)/2+1, entries };
        block_list.push_back( block );
        entries+= block.nk;
    }
    g.assign( (Lmax-Lmin+1)*entries, 0. );

    // projection at mu = Lmin, which exists for all Lambda; coefficients <lpA mlpA LA MLA|Lambda mu> and the same for B
    const int mu = Lmin, nL = Lmax-Lmin+1;
    std::vector<double> cgA( (2*LA+1)*nL ), cgB( (2*LB+1)*nL );
    for( int i= 0; i < nL; i++ ) {
        for( int M= -LA; M <= LA; M++ ) {
            cgA[(M+LA)*nL+i]= clebsch( lpA, mu-M, LA, M, Lmin+i, mu );
        }
        for( int M= -LB; M <= LB; M++ ) {
            cgB[(M+LB)*nL+i]= clebsch( lpB, mu-M, LB, M, Lmin+i, mu );
        }
    }
    const double hats = sqrt( (2.*LA+1.)*(2.*LB+1.)*(2.*lpA+1.)*(2.*lpB+1.) );
    for( const Block& block : block_list ) {
        const int lb = list[block.index].lb, la = list[block.index].la, only = list[block.index].q;
        const int qlow = only < 0? std::max( std::max( std::abs( LA-lb ), std::abs( LB-la ) ), range.min ) : only;
        const int qhigh = only < 0? std::min( std::min( LA+lb, LB+la ), range.max ) : only;
        const double phase = ((LA-LB+lb-la) & 2)? -2. : 2.; // see distribution_iso_ob::get_me12_factor
        std::vector<double> zero( block.nk );
        for( int i= 0; i < block.nk; i++ ) {
            const int k = block.kmin+2*i;
            zero[i]= phase*hats*(2*lb+1)*(2*la+1)*(2*k+1)*t3.get( 2*lpB, 2*lb, 2*k, 0, 0, 0 )*t3.get( 2*lpA, 2*la, 2*k, 0, 0, 0 );
        }
        // the sum over q does not involve k: w(MLA, MLB, mlb) first (mq = -MLA-mlb), then the sum over mlb for every k
        for( int MA= std::max( -LA, mu-lpA ); MA <= std::min( LA, mu+lpA ); MA++ ) {
            const int mlpA = mu-MA;
            for( int MB= std::max( -LB, mu-lpB ); MB <= std::min( LB, mu+lpB ); MB++ ) {
                const int mlpB = mu-MB;
                for( int mlb= std::max( -lb, -la-MA+MB ); mlb <= std::min( lb, la-MA+MB ); mlb++ ) {
                    const int mq = -mlb-MA, mla = -mq-MB, mk = -mlb-mlpB;
                    double w= 0.;
                    for( int q= std::max( qlow, std::abs( mq ) ); q <= qhigh; q++ ) {
                        if( (LA+lb+q) & 1 ) {
                            continue; // the 3j symbols with zero projections vanish
                        }
                        w+= (2*q+1)*t3.get( 2*LA, 2*lb, 2*q, 0, 0, 0 )*t3.get( 2*LB, 2*la, 2*q, 0, 0, 0 )
                            *t3.get( 2*LA, 2*lb, 2*q, -2*MA, -2*mlb, -2*mq )*t3.get( 2*LB, 2*la, 2*q, 2*MB, 2*mla, 2*mq );
                    }
                    if( w == 0. ) {
                        continue;
                    }
                    for( int i= 0; i < block.nk; i++ ) {
                        const int k = block.kmin+2*i;
                        const double f = w*zero[i]*t3.get( 2*lpB, 2*lb, 2*k, 2*mlpB, 2*mlb, 2*mk )*t3.get( 2*lpA, 2*la, 2*k, -2*mlpA, -2*mla, -2*mk );
                        if( f == 0. ) {
                            continue;
                        }
                        for( int L= 0; L < nL; L++ ) {
                            g[L*entries+block.offset+i]+= f*cgA[(MA+LA)*nL+L]*cgB[(MB+LB)*nL+L];
                        }
                    }
                }
            }
        }
    }
}

int largest_order( const ProjectedLinks& projected, int qmax )
{
    int largest= 0;
    for( const ProjectedLinks::Link& link : projected.links() ) {
        const ProjectedLinks::State& a = projected.states()[link.a];
        const ProjectedLinks::State& b = projected.states()[link.b];
        largest= std::max( largest, std::min( b.l+2+a.L, a.l+2+b.L )+qmax ); // +2: the tensor operator
    }
    return largest;
}

void project_strengths( const ProjectedLinks& projected, const MultipoleRange& range, const Correlators& on, const Selection& selection, const StrengthSink& sink )
{
    typedef ProjectedLinks::State State;
    const std::vector<State>& states = projected.states();
    const ProjectedLinks::Links links = projected.links();
    logger::debug() << "[project_strengths] " << states.size() << " states without projections, " << links.size() << " linked pairs" << std::endl;

    // orbital angular momenta that a state has after no (first entry) or the tensor (all entries) correlation operator, with the tensor matrix element
    struct Orbital {
        int lp;
        double met;
    };
    std::vector< std::vector<Orbital> > orbitals( states.size() );
    std::vector<double> mes( states.size(), 0. ); // spin-isospin matrix element, diagonal in l
    for( size_t i= 0; i < states.size(); i++ ) {
        const State& st = states[i];
        assert( (st.l+st.S+st.T) % 2 == 1 ); // antisymmetry requirement
        double met;
        tensor_me( st.l, st.l, st.S, st.j, st.T, met ); // 0 if it vanishes
        orbitals[i].push_back( { st.l, met } );
        for( int lp= std::max( 0, st.j-1 ); on.tensor && lp <= st.j+1; lp++ ) {
            if( lp != st.l && tensor_me( lp, st.l, st.S, st.j, st.T, met ) ) {
                orbitals[i].push_back( { lp, met } );
            }
        }
        mes[i] = (4*st.S-3)*(4*st.T-3);
    }

    // the pairs of states selected by nA, lA, nB, lB (-1: all), in both orders
    const auto selected = [&]( const State& a, const State& b ) {
        return (selection.nA < 0 || a.n == selection.nA) && (selection.lA < 0 || a.l == selection.lA) && (selection.nB < 0 || b.n == selection.nB) && (selection.lB < 0 || b.l == selection.lB);
    };
    // grouped by (LA, LB): the angular tables are only shared within a group, so they can be released after it (all tables of 208Pb at once
    // take several GB when q is kept)
    std::map< std::pair<int,int>, std::vector<size_t> > groups; // numbers of the links
    size_t number= 0;
    for( size_t i= 0; i < links.size(); i++ ) {
        const ProjectedLinks::Link link = links[i];
        const State& a = states[link.a];
        const State& b = states[link.b];
        double largest= 0.;
        for( size_t k= 0; k < link.s.size(); k++ ) {
            const IsoMatrixElement s = link.s[k];
            largest= std::max( largest, std::max( std::max( std::fabs( s.pp_res ), std::fabs( s.nn_res ) ), std::max( std::fabs( s.np_p_res ), std::fabs( s.np_n_res ) ) ) );
        }
        if( largest < 1e-13 || !( selected( a, b ) || selected( b, a ) ) ) {
            continue; // (the strengths of many links cancel in the sum over the projections, e.g. for a != b in closed shells)
        }
        groups[ std::make_pair( a.L, b.L ) ].push_back( i );
        number++;
    }
    logger::debug() << "[project_strengths] " << number << " pairs with a projected strength in " << groups.size() << " groups (LA, LB)" << std::endl;

    typedef std::array<int,4> OrbitalKey; // lpA, LA, lpB, LB
    for( const auto& group : groups ) {
        const std::vector<size_t>& todo = group.second;
        std::map< OrbitalKey, std::unique_ptr<OrbitalTable> > tables;
        for( size_t i : todo ) {
            const ProjectedLinks::Link link = links[i];
            for( const Orbital& oa : orbitals[link.a] ) {
                for( const Orbital& ob : orbitals[link.b] ) {
                    tables[ {{ oa.lp, group.first.first, ob.lp, group.first.second }} ];
                }
            }
        }
        std::vector< std::pair<const OrbitalKey, std::unique_ptr<OrbitalTable>>* > table_list;
        table_list.reserve(tables.size());
        for( auto& entry : tables ) {
            table_list.push_back( &entry );
        }
        #pragma omp parallel for schedule( dynamic, 1 )
        for( size_t i= 0; i < table_list.size(); i++ ) {
            const OrbitalKey& key = table_list[i]->first;
            table_list[i]->second = std::make_unique<OrbitalTable>( key[0], key[1], key[2], key[3], range );
        }

        #pragma omp parallel
        {
            // W(lb, la, k) of a pair of states: without tensor operator, tensor operator on a, on b and on both
            enum { PLAIN, TENSOR_A, TENSOR_B, TENSOR_AB, PARTS };
            std::vector<IsoMatrixElement> w[PARTS];
            #pragma omp for schedule( dynamic, 4 )
            for( size_t ip= 0; ip < todo.size(); ip++ ) {
                const ProjectedLinks::Link link = links[todo[ip]];
                const State& a = states[link.a];
                const State& b = states[link.b];
                const std::vector<OrbitalTable::Multipole> multipoles = OrbitalTable::multipoles( a.L, b.L, range );
                // the orders k have the index k/2-kfirst: k has the parity of lB+lb (the tensor operator keeps the parity of lB)
                const int kfirst = range.kmin/2, nk = std::min( std::min( b.l+2+a.L+range.max, a.l+2+b.L+range.max ), range.kmax )/2+1-kfirst;
                if( nk <= 0 ) {
                    continue;
                }
                for( auto& part : w ) {
                    part.assign( multipoles.size()*nk, IsoMatrixElement() );
                }
                for( const Orbital& oa : orbitals[link.a] ) {
                    for( const Orbital& ob : orbitals[link.b] ) {
                        const OrbitalTable& table = *tables.find( {{ oa.lp, a.L, ob.lp, b.L }} )->second;
                        const bool plain_a = oa.lp == a.l, plain_b = ob.lp == b.l;
                        const double factor[PARTS] = { plain_a && plain_b? 1. : 0., plain_b? oa.met : 0., plain_a? ob.met : 0., oa.met*ob.met };
                        for( int Lambda= table.lambda_min(); Lambda <= table.lambda_max(); Lambda++ ) {
                            IsoMatrixElement strength; // sum over J
                            for( size_t i= 0; i < link.s.size(); i++ ) {
                                const int J = link.Jmin+(int)i;
                                const double c = recoupling( oa.lp, a.S, a.j, a.L, Lambda, J )*recoupling( ob.lp, b.S, b.j, b.L, Lambda, J );
                                strength+= link.s[i]*c;
                            }
                            if( strength.is_zero() ) {
                                continue;
                            }
                            const double* g = table.values( Lambda );
                            for( int part= 0; part < PARTS; part++ ) {
                                if( factor[part] == 0. || (part != PLAIN && !on.tensor) ) {
                                    continue;
                                }
                                const double v[4] = { factor[part]*strength.pp_res, factor[part]*strength.nn_res, factor[part]*strength.np_p_res, factor[part]*strength.np_n_res };
                                for( const OrbitalTable::Block& block : table.blocks() ) {
                                    IsoMatrixElement* target = &w[part][ block.index*nk + block.kmin/2-kfirst ];
                                    const double* source = g+block.offset;
                                    for( int i= 0; i < block.nk; i++ ) {
                                        target[i].pp_res+= v[0]*source[i];
                                        target[i].nn_res+= v[1]*source[i];
                                        target[i].np_p_res+= v[2]*source[i];
                                        target[i].np_n_res+= v[3]*source[i];
                                    }
                                }
                            }
                        }
                    }
                }

                const double ab = selected( a, b )? 1. : 0., ba = selected( b, a )? 1. : 0.;
                const double mesA = mes[link.a], mesB = mes[link.b];
                const auto negligible = []( const IsoMatrixElement& x ) { // rounding noise of terms that cancel
                    return std::max( std::max( std::fabs( x.pp_res ), std::fabs( x.nn_res ) ), std::max( std::fabs( x.np_p_res ), std::fabs( x.np_n_res ) ) ) < 1e-12;
                };
                for( size_t im= 0; im < multipoles.size(); im++ ) {
                    const int lb = multipoles[im].lb, la = multipoles[im].la, q = multipoles[im].q;
                    for( int i= 0; i < nk; i++ ) {
                        const int k = 2*(kfirst+i)+((b.l+lb) & 1);
                        const size_t position = im*nk+i;
                        // The operator is symmetric: W(b,a; la,lb,k) = W(a,b; lb,la,k), with the operators on a and b interchanged. In the terms with
                        // two different sets (also: correlated and none) the first state of add() belongs to the first one; they come from both orders.
                        const auto store = [&]( Term table, const IsoMatrixElement& on_ab, double weight_ab, const IsoMatrixElement& on_ba, double weight_ba ) {
                            if( weight_ab != 0. && !negligible( on_ab ) ) {
                                sink( table, a, b, lb, la, k, q, on_ab*weight_ab );
                            }
                            if( link.a != link.b && weight_ba != 0. && !negligible( on_ba ) ) {
                                sink( table, b, a, la, lb, k, q, on_ba*weight_ba );
                            }
                        };
                        const IsoMatrixElement& plain = w[PLAIN][position];
                        store( Term::MF, plain, ab, plain, ba );
                        if( on.central ) {
                            store( Term::C, plain, ab+ba, plain, ab+ba );
                            store( Term::CC, plain, ab, plain, ba );
                        }
                        if( on.spinisospin ) {
                            store( Term::S, plain, (ab+ba)*mesA, plain, (ab+ba)*mesB );
                            store( Term::SS, plain, ab*mesA*mesB, plain, ba*mesA*mesB );
                        }
                        if( on.central && on.spinisospin ) {
                            store( Term::CS, plain, (ab+ba)*mesB, plain, (ab+ba)*mesA );
                        }
                        if( on.tensor ) {
                            const IsoMatrixElement& onA = w[TENSOR_A][position];
                            const IsoMatrixElement& onB = w[TENSOR_B][position];
                            store( Term::T, onA, ab+ba, onB, ab+ba );
                            store( Term::TT, w[TENSOR_AB][position], ab, w[TENSOR_AB][position], ba );
                            if( on.central ) {
                                store( Term::CT, onB, ab+ba, onA, ab+ba );
                            }
                            if( on.spinisospin ) {
                                store( Term::ST, onB, (ab+ba)*mesA, onA, (ab+ba)*mesB );
                            }
                        }
                    }
                }
            }
        }
    }
}

std::vector<std::vector<double>> pair_overlaps( const std::vector<EnergyShell>& energies, const Shell& s1, const MeanField::Expansion& c, const Shell& s2, const MeanField::Expansion& d,
                                                const std::string& path, double cut )
{
    std::vector<std::vector<double>> R( c.size()+d.size()-1 );
#pragma omp parallel for schedule(dynamic, 1)
    for( int k = 0; k < int( R.size() ); k++ ) {
        const EnergyShell& energy = energies.at( 2*k+s1.getL()+s2.getL() );
        R[k].assign( energy.size, 0. );
        for( int n = std::max( 0, k+1-int( d.size() ) ); n <= std::min( k, int( c.size() )-1 ); n++ ) {
            const double product = c[n]*d[k-n];
            if( std::fabs( product ) < cut || product == 0. ) continue;
            const std::vector<double> one = pair_overlaps( energy, Shell( n, s1.getL(), s1.getTwo_j() ), Shell( k-n, s2.getL(), s2.getTwo_j() ), path );
            for( size_t x = 0; x < one.size(); x++ ) R[k][x] += product*one[x];
        }
    }
    return R;
}

std::vector<PairStateNumber> pair_state_numbers( const NucleusIso& nucleus )
{
    const MeanField& field = nucleus.mean_field();
    const auto expansion = [&]( Species t, int i ) {
        if( !field.oscillator() ) return field.expansion( t, i );
        MeanField::Expansion c( Shell::shells[i].getN()+1, 0. );
        c.back() = 1.;
        return c;
    };
    std::vector<EnergyShell> energies;
    std::map<std::array<int, 8>, double> sums;
    for( const ShellPair& pair : shell_pairs( nucleus.getA(), nucleus.getZ() ) ) {
        const double weight[3] = {pair.pp, pair.nn, pair.np};
        const Shell &a = Shell::shells[pair.i1], &b = Shell::shells[pair.i2];
        for( int type = 0; type < 3; type++ ) {
            if( !( weight[type] > 0. ) ) continue;
            const MeanField::Expansion c = expansion( type == 0? Species::Proton : Species::Neutron, pair.i1 ), d = expansion( type == 1? Species::Neutron : Species::Proton, pair.i2 );
            const int highest = 2*int( c.size()+d.size()-2 )+a.getL()+b.getL();
            while( int( energies.size() ) <= highest ) energies.emplace_back( int( energies.size() ) );
            const std::vector<std::vector<double>> R = pair_overlaps( energies, a, c, b, d, nucleus.getInputdir(), 1e-6 );
            for( size_t k = 0; k < R.size(); k++ ) {
                const EnergyShell& energy = energies[2*k+a.getL()+b.getL()];
                for( size_t i = 0; i < energy.states.size(); i++ ) {
                    const ProjectedLinks::State& s = energy.states[i];
                    if( type < 2 && s.T == 0 ) continue;
                    const size_t end = i+1 < energy.offset.size()? energy.offset[i+1] : energy.size;
                    double sum = 0.;
                    for( size_t x = energy.offset[i]; x < end; x++ ) sum += ( 2*( std::abs( s.j-s.L )+int( x-energy.offset[i] ) )+1 )*R[k][x]*R[k][x];
                    // np: half of the pair is in T = 0 and half in T = 1, each of them normalised like a pair of like nucleons
                    if( sum > 0. ) sums[{type, pair.i1, pair.i2, s.n, s.l, s.S, s.j, s.T}] += weight[type]*( type == 2? 0.5 : 1. )*sum;
                }
            }
        }
    }
    std::vector<PairStateNumber> numbers;
    for( const auto& x : sums )
        if( x.second > 1e-14 ) numbers.push_back( {x.first[0], x.first[1], x.first[2], x.first[3], x.first[4], x.first[5], x.first[6], x.first[7], x.second} );
    return numbers;
}

} // namespace lca
