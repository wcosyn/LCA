#include "spectator_density.h"
#include "lca_error.h"
#include "correlation_functions.h"
#include "log.h"
#include "one_body_density.h"
#include "pair_waves.h"
#include "projected_links.h"
#include "shell.h"
#include "sphbessel.h"
#include "tensor_me.h"
#include "threej.h"
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_sf_legendre.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <numeric>
#include <string>

namespace lca {

namespace {

const int CORRELATION_TERMS = SpectatorDensity::TERMS;
const int XVALUES = 8; ///< number of values of the Fourier variable x that are calculated together
typedef double XVector __attribute__( ( vector_size( XVALUES*sizeof( double ) ) ) ); ///< numbers for XVALUES values of x (GCC and Clang)
const double RELATIVE_RANGE = 0.6; ///< range of x if only n2(k) is asked for, relative to the one of n2(k, P): exp(-3/8 nu x^2) instead of exp(-1/8 nu x^2); 0.5 gives the same to 1e-13 of the maximum, 0.4 to 1e-9
const int STENCIL = 8; ///< points of the Lagrange interpolation in the table of F(p2)

double sign( int power ) { return power & 1? -1. : 1.; }

double dot3( const std::vector<double>& a, const double* b )
{
    double sum= 0.;
    #pragma omp simd reduction( + : sum )
    for( size_t i= 0; i < a.size(); i++ ) sum+= a[i]*b[i];
    return sum;
}

/// <(l s)j||C_K||(lp s)jp>
double reduced_spin( int l, int two_s, int two_j, int K, int lp, int two_jp )
{
    return sign( (2*l+two_s+two_jp)/2+K )*std::sqrt( (two_j+1.)*(two_jp+1.) )*gsl_sf_coupling_6j( 2*l, two_j, two_s, two_jp, 2*lp, 2*K )*reduced( l, K, lp );
}

/// <(l s)j||[C_K sigma]_k||(lp sp)jp>, all but l, K, k, lp doubled; spin: reduced matrix element <s||sigma||sp> of the spin operator
double reduced_spin_vector( int l, int two_s, int two_j, int K, int k, int lp, int two_sp, int two_jp, double spin )
{
    return std::sqrt( (two_j+1.)*(two_jp+1.)*(2.*k+1.) )*gsl_sf_coupling_9j( 2*l, 2*lp, 2*K, two_s, two_sp, 2, two_j, two_jp, 2*k )*reduced( l, K, lp )*spin;
}

/// <S||sigma_2||Sp>, the spin of the second nucleon between states of total spin S and Sp
double reduced_second_spin( int S, int Sp )
{
    return sign( S )*std::sqrt( (2.*S+1.)*(2.*Sp+1.) )*gsl_sf_coupling_6j( 1, 2*S, 1, 2*Sp, 1, 2 )*std::sqrt( 6. );
}

/// <j1 m1 j2 m2|J M>, all arguments doubled
double clebsch_doubled( int j1, int m1, int j2, int m2, int J, int M )
{
    return sign( (j1-j2+M)/2 )*std::sqrt( J+1. )*threej::local().get( j1, j2, J, m1, m2, -M );
}

int quanta( int shell ) { return 2*Shell::shells[shell].getN()+Shell::shells[shell].getL(); }

/// Number of nucleons in every occupied shell, for one species
std::vector<int> occupation( int nucleons )
{
    std::vector<int> n;
    for( const Shell& shell : Shell::shells ) {
        if( nucleons <= 0 ) break;
        n.push_back( std::min( nucleons, shell.getTwo_j()+1 ) );
        nucleons-= n.back();
    }
    return n;
}

/// Protons [0] and neutrons [1]
typedef std::array<std::vector<int>, 2> Occupation;

/// Species (0 proton, 1 neutron) and shell
typedef std::array<int, 2> Orbit;

/**
 * Probability that three different states of these shells are occupied, if the nucleons of a shell are distributed evenly over its states.
 * Without three different states the value does not matter (0 here): the direct and the exchange terms cancel.
 */
double weight( const Occupation& filled, const std::array<Orbit, 3>& s )
{
    double w= 1.;
    for( int i= 0; i < 3; i++ ) {
        const int before = std::count( s.begin(), s.begin()+i, s[i] ); // nucleons in the same shell that are counted already
        const int n = filled[s[i][0]][s[i][1]]-before, states = Shell::shells[s[i][1]].getTwo_j()+1-before;
        if( n <= 0 ) return 0.;
        w*= double( n )/states;
    }
    return w;
}

/**
 * The basis |n (l S)j mj; N L ML> of the correlated pair. The relative states are sorted by the parity and then by the energy e = 2n+l, separately for every (S, mj) (states
 * with j >= |mj|), the c.m. states by N, L for every energy and |ML|. T follows from S and e: l+S+T is odd.
 *
 * A pair of oscillator shells has one energy E = 2n+l+2N+L, a pair of other functions (lca::MeanField) all energies of one parity from a lowest one up to Emax.
 */
struct Basis {
    struct Relative {
        int n, l, S, j, T, e;
    };
    struct Centre {
        int N, L;
    };
    /// All states with one (S, mj) and c.m. energy in a pair state: a matrix [c.m.][relative], the relative states are consecutive ones
    struct Block {
        int S, mj, centre, ML, rows, columns;
        int first; ///< first relative state
        int odd; ///< parity of the relative energies
        size_t offset;
    };
    struct Layout {
        int M = 0; ///< projection of the angular momentum of the pair
        std::vector<Block> blocks;
        std::vector<size_t> first; ///< first block of (S, mj), index group(); one more at the end
        size_t size = 0;
    };

    /// @param Emax largest energy of a pair @param several the pair states have all energies up to Emax
    Basis( int Emax, bool several ) : Emax( Emax ), jmax( Emax+1 ), several( several )
    {
        for( int S= 0; S <= 1; S++ ) {
            relative[S].resize( 2*jmax+1 );
            start[S].resize( 2*jmax+1 );
            for( int mj= -jmax; mj <= jmax; mj++ ) {
                std::vector<Relative>& list = relative[S][mj+jmax];
                std::vector<std::array<int, 2>>& range = start[S][mj+jmax];
                range.resize( Emax+1 );
                for( int odd= 0; odd <= 1; odd++ ) {
                    for( int e= odd; e <= Emax; e+= 2 ) {
                        range[e][0]= list.size();
                        for( int l= e & 1; l <= e; l+= 2 ) {
                            for( int j= std::max( std::abs( l-S ), std::abs( mj ) ); j <= l+S; j++ ) {
                                list.push_back( { (e-l)/2, l, S, j, (l+S+1)%2, e } );
                            }
                        }
                        range[e][1]= list.size();
                    }
                }
            }
        }
        for( int e= 0; e <= Emax; e++ ) {
            centre.push_back( std::vector<std::vector<Centre>>( Emax+1 ) );
            for( int ML= 0; ML <= Emax; ML++ ) {
                for( int L= e & 1; L <= e; L+= 2 ) {
                    if( L >= ML ) centre[e][ML].push_back( { (e-L)/2, L } );
                }
            }
        }
        layouts.resize( size_t( Emax+1 )*(2*jmax+1) );
        for( int E= 0; E <= Emax; E++ ) {
            for( int M= -jmax; M <= jmax; M++ ) {
                Layout& layout = layouts[size_t( E )*(2*jmax+1)+M+jmax];
                layout.M= M;
                const int highest = this->highest( E );
                for( int S= 0; S <= 1; S++ ) {
                    for( int mj= -jmax; mj <= jmax; mj++ ) {
                        layout.first.push_back( layout.blocks.size() );
                        const int ML = M-mj;
                        for( int f= std::abs( ML ); f <= highest; f++ ) {
                            const int e = E >= f? E-f : ( highest-f ) & 1; // smallest relative energy
                            const int first = start[S][mj+jmax][e][0], columns = start[S][mj+jmax][highest-f][1]-first, rows = centre[f][std::abs( ML )].size();
                            if( rows*columns == 0 ) continue;
                            layout.blocks.push_back( { S, mj, f, ML, rows, columns, first, e & 1, layout.size } );
                            layout.size+= rows*columns;
                        }
                    }
                }
                layout.first.push_back( layout.blocks.size() );
            }
        }
    }
    size_t group( int S, int mj ) const { return size_t( S )*(2*jmax+1)+mj+jmax; }
    /// @param E lowest energy of the pair state @return the largest one
    int highest( int E ) const { return several? Emax-( ( Emax-E ) & 1 ) : E; }
    /// @param E lowest energy of the pair state @param M projection of its angular momentum @return the positions of the components
    const Layout& layout( int E, int M ) const { return layouts[size_t( E )*(2*jmax+1)+M+jmax]; }

    /// @param S total spin @param mj projection @param odd parity of the energy @param e an energy @return end of the relative states with this parity and at most this energy
    int end( int S, int mj, int odd, int e ) const
    {
        e= std::min( e, Emax );
        if( ( e-odd ) & 1 ) e--;
        return e < odd? 0 : start[S][mj+jmax][e][1];
    }

    int Emax, jmax;
    bool several;
    std::array<std::vector<std::vector<Relative>>, 2> relative; ///< [S][mj+jmax]
    std::array<std::vector<std::vector<std::array<int, 2>>>, 2> start; ///< [S][mj+jmax][e]: first state with energy e and the one after the last
    std::vector<std::vector<std::vector<Centre>>> centre; ///< [e][|ML|]
    std::vector<Layout> layouts;
};

/**
 * The pair states (|alpha m, beta m_beta> - |beta m_beta, alpha m>)/sqrt(2) in the basis, without isospin (that of T = 0 with a plus sign). The overlaps with states coupled to J
 * are stored, the pair states are made from them when they are needed. For the functions of a MeanField they depend on the charges of the two nucleons.
 */
class PairVectors
{
public:
    PairVectors( const Basis& basis, const Occupation& filled, const MeanField& field, const std::string& mosh ) : basis( basis ), shells( std::max( filled[0].size(), filled[1].size() ) ), first( shells+1, 0 )
    {
        for( int i= 0; i < shells; i++ ) {
            const int two_j = Shell::shells[i].getTwo_j();
            for( int m= -two_j; m <= two_j; m+= 2 ) two_m.push_back( m );
            first[i+1]= two_m.size();
        }
        std::vector<EnergyShell> energies;
        std::map<std::array<int, 6>, std::uint32_t> position; // offset of J = |j-L| in the overlaps
        std::vector<size_t> start;
        size_t size= 0;
        for( int E= 0; E <= basis.Emax; E++ ) {
            energies.push_back( EnergyShell( E ) );
            const size_t begin = basis.several && E > 1? start[E-2]+energies[E-2].size : 0; // all energies of a parity one after the other
            start.push_back( begin );
            size= std::max( size, begin+energies[E].size );
            for( size_t i= 0; i < energies[E].states.size(); i++ ) {
                const ProjectedLinks::State& s = energies[E].states[i];
                position[{{ s.n, s.l, s.S, s.j, s.N, s.L }}]= begin+energies[E].offset[i];
            }
        }
        // the coefficients <j mj L ML|J M> for all J, and for every component of a pair state its overlaps and its coefficients
        std::map<std::array<int, 4>, std::uint32_t> known;
        components.resize( basis.layouts.size() );
        for( size_t l= 0; l < basis.layouts.size(); l++ ) {
            const Basis::Layout& layout = basis.layouts[l];
            for( const Basis::Block& B : layout.blocks ) {
                const Basis::Relative* states = basis.relative[B.S][B.mj+basis.jmax].data()+B.first;
                for( const Basis::Centre& c : basis.centre[B.centre][std::abs( B.ML )] ) {
                    for( int i= 0; i < B.columns; i++ ) {
                        const int j = states[i].j, low = std::abs( j-c.L );
                        const auto found = known.insert( {{{ j, B.mj, c.L, B.ML }}, (std::uint32_t)coefficients.size() } );
                        if( found.second ) {
                            for( int J= low; J <= j+c.L; J++ ) coefficients.push_back( J < std::abs( layout.M )? 0. : clebsch( j, B.mj, c.L, B.ML, J, layout.M ) );
                        }
                        components[l].push_back( { position.at( {{ states[i].n, states[i].l, B.S, j, c.N, c.L }} ), found.first->second, std::int16_t( low ), std::int16_t( j+c.L ) } );
                    }
                }
            }
        }
        overlaps.resize( size_t( kinds() )*shells*shells );
        #pragma omp parallel for collapse( 2 ) schedule( dynamic, 1 )
        for( int al= 0; al < shells; al++ ) {
            for( int be= 0; be < shells; be++ ) {
                const Shell &A = Shell::shells[al], &B = Shell::shells[be];
                if( !basis.several ) {
                    const int E = quanta( al )+quanta( be );
                    overlaps[index( 0, 0, al, be )]= pair_overlaps( energies[E], A, B, mosh );
                    continue;
                }
                std::array<MeanField::Expansion, 2> c, d;
                for( int t= 0; t < 2; t++ ) {
                    if( al < (int)filled[t].size() ) c[t]= field.expansion( Species( t ), al );
                    if( be < (int)filled[t].size() ) d[t]= field.expansion( Species( t ), be );
                    for( int u= 0; u < 2; u++ ) {
                        if( al < (int)filled[t].size() && be < (int)filled[u].size() ) overlaps[index( t, u, al, be )].assign( size, 0. );
                    }
                }
                for( int n= 0; n < (int)std::max( c[0].size(), c[1].size() ); n++ ) {
                    for( int m= 0; m < (int)std::max( d[0].size(), d[1].size() ); m++ ) {
                        const int E = 2*n+A.getL()+2*m+B.getL();
                        if( E > basis.Emax ) continue;
                        const std::vector<double> R = pair_overlaps( energies[E], Shell( n, A.getL(), A.getTwo_j() ), Shell( m, B.getL(), B.getTwo_j() ), mosh );
                        for( int t= 0; t < 2; t++ ) {
                            for( int u= 0; u < 2; u++ ) {
                                std::vector<double>& sum = overlaps[index( t, u, al, be )];
                                if( sum.empty() || n >= (int)c[t].size() || m >= (int)d[u].size() ) continue;
                                for( size_t i= 0; i < R.size(); i++ ) sum[start[E]+i]+= c[t][n]*d[u][m]*R[i];
                            }
                        }
                    }
                }
            }
        }
    }

    /// @param al, be shells @return the lowest energy of the pair state, see Basis::layout()
    int lowest( int al, int be ) const { return basis.several? Shell::shells[al].getL()+Shell::shells[be].getL() : quanta( al )+quanta( be ); }
    /**
     * The components of a pair state, at the positions of the layout.
     * @param ta, tb charges of the nucleons (without meaning for the oscillator)
     * @param al, be shells
     * @param ma, mb twice the projections
     * @param[out] v the values
     * @return the layout
     */
    const Basis::Layout* get( int ta, int tb, int al, int be, int ma, int mb, std::vector<double>& v ) const
    {
        const int M = (ma+mb)/2, ja = Shell::shells[al].getTwo_j(), jb = Shell::shells[be].getTwo_j(), Jlow = std::max( std::abs( ja-jb )/2, std::abs( M ) ), Jhigh = (ja+jb)/2;
        const Basis::Layout& layout = basis.layout( lowest( al, be ), M );
        const std::vector<Component>& list = components[&layout-basis.layouts.data()];
        const std::vector<double>& R = overlaps[index( ta, tb, al, be )];
        std::array<double, 64> coupled;
        for( int J= Jlow; J <= Jhigh; J++ ) coupled[J]= clebsch_doubled( ja, ma, jb, mb, 2*J, 2*M );
        v.resize( layout.size );
        for( size_t i= 0; i < v.size(); i++ ) {
            const Component& c = list[i];
            const double *f = coefficients.data()+c.coefficients-c.low, *r = R.data()+c.overlaps-c.low;
            double sum= 0.;
            for( int J= std::max<int>( Jlow, c.low ); J <= std::min<int>( Jhigh, c.high ); J++ ) sum+= coupled[J]*f[J]*r[J];
            v[i]= sum;
        }
        return &layout;
    }

private:
    struct Component {
        std::uint32_t overlaps, coefficients; ///< positions of the values for J = low
        std::int16_t low, high; ///< range of J of the state
    };
    int kinds() const { return basis.several? 4 : 1; }
    size_t index( int ta, int tb, int al, int be ) const { return ( size_t( basis.several? ta+2*tb : 0 )*shells+al )*shells+be; }

    const Basis& basis;
    int shells;
    std::vector<double> coefficients;
    std::vector<std::vector<Component>> components; ///< [layout]
    std::vector<std::vector<double>> overlaps; ///< [index()]

public:
    std::vector<int> two_m; ///< 2m of every single-particle state
    std::vector<int> first; ///< first state of every shell
};

/// The relative wave functions in every partial wave after the correlation operator, and the c.m. ones, at the nodes of the momentum integrals
class Waves
{
public:
    Waves( const Basis& basis, const options::Settings& s, double nu, const Nodes& kappa, const Nodes& K ) : kappa( kappa ), K( K )
    {
        const WavefunctionP wf( s.central, nu );
        const auto position = [&]( const std::array<int, 4>& q ) {
            size_t i= 0;
            while( i < functions.size() && functions[i].q != q ) i++;
            if( i == functions.size() ) functions.push_back( { q, {} } );
            return int( i );
        };
        for( int S= 0; S <= 1; S++ ) {
            const std::vector<Basis::Relative>& states = basis.relative[S][basis.jmax]; // mj = 0: all of them
            for( size_t i= 0; i < states.size(); i++ ) {
                const int l = states[i].l;
                for( int lp= l < 2? l : l-2; lp <= l+2; lp+= 2 ) {
                    double tensor= 0.;
                    if( !s.corr.tensor || !tensor_me( lp, l, S, states[i].j, states[i].T, tensor ) ) tensor= 0.;
                    if( lp != l && tensor == 0. ) continue;
                    waves[S].push_back( { states[i], lp, tensor, lp == l? position( {{ 0, states[i].n, l, lp }} ) : -1, tensor != 0.? position( {{ 1, states[i].n, l, lp }} ) : -1 } );
                }
            }
        }
        const std::array<const MapWavefunctionP*, 3> plain = {{ &wf.bare, &wf.central, &wf.spinisospin }};
        const std::array<bool, 3> on = {{ true, s.corr.central, s.corr.spinisospin }};
        #pragma omp parallel for schedule( dynamic, 1 )
        for( size_t w= 0; w < functions.size(); w++ ) {
            const std::array<int, 4>& q = functions[w].q;
            for( int c= 0; c < ( q[0]? 1 : 3 ); c++ ) {
                for( size_t i= 0; i < kappa.x.size(); i++ ) {
                    const double p = kappa.x[i], root = p*std::sqrt( kappa.w[i] );
                    functions[w].f[c].push_back( q[0]? root*wf.tensor.get( q[1], q[2], q[3], p ) : on[c]? root*plain[c]->get( q[1], q[2], q[3], p ) : 0. );
                }
            }
        }
        for( int e= 0; e <= basis.Emax; e++ ) {
            centre.push_back( {} );
            for( const Basis::Centre& c : basis.centre[e][0] ) {
                std::vector<double> f;
                for( size_t i= 0; i < K.x.size(); i++ ) f.push_back( wf.bare.get( c.N, c.L, c.L, K.x[i] )*K.x[i]*std::sqrt( K.w[i] ) );
                centre[e][c.L]= f;
            }
        }
    }

    /**
     * A radial function, times p sqrt(weight). It does not depend on S, j and T: these are only in the matrix element of the tensor operator and in the factor
     * (4S-3)(4T-3) of the spin-isospin operator.
     */
    struct Function {
        std::array<int, 4> q; ///< tensor (0 or 1), n, l, orbital angular momentum after the correlation operator
        std::array<std::vector<double>, 3> f; ///< without, with the central, with the spin-isospin function; or only the tensor function [0]
    };
    struct Wave {
        Basis::Relative state;
        int lp; ///< orbital angular momentum after the correlation operator
        double tensor; ///< matrix element of the tensor operator
        int plain, with_tensor; ///< indices in functions, -1 if there is none
        double spinisospin() const { return (4*state.S-3)*(4*state.T-3); } ///< factor of the spin-isospin function
    };
    Nodes kappa, K;
    std::vector<Function> functions;
    std::array<std::vector<Wave>, 2> waves; ///< [S]
    std::vector<std::map<int, std::vector<double>>> centre; ///< [e][L]
};

/**
 * What acts on the spin of nucleon 2: nothing, or sigma (rank 1) with the projection q. The relative part of the operator is then the sum over u and k of [C_u sigma]_kq
 * (rank 0: C_u and k = u, q = 0). ordered: all pairs of states (a, b) instead of a <= b, which does for operators that are the same for (b, a).
 */
struct SpinOperator {
    int rank;
    bool ordered;
    int qmax() const { return rank; }
};

/// Two partial waves with the angular matrix elements of the operator
struct WavePair {
    struct Multipole {
        int u, k;
        double factor; ///< (2u+1) i^(la-lb-u) <a||[C_u sigma]_k||b>, times the weight in the selection
    };
    int S, Sp; ///< total spin of a and b
    size_t a, b; ///< indices in Waves::waves[S], [Sp]
    std::vector<Multipole> multipoles;
};

/// All pairs of partial waves that the operator connects
std::vector<WavePair> wave_pairs( const Waves& waves, const StateSelection& selection, const SpinOperator& spin )
{
    std::vector<WavePair> pairs;
    for( int S= 0; S <= 1; S++ ) {
        for( int Sp= 0; Sp <= 1; Sp++ ) {
            if( Sp != S && spin.rank == 0 ) continue;
            const double sigma = spin.rank == 0? 1. : reduced_second_spin( S, Sp );
            if( sigma == 0. ) continue;
            for( size_t a= 0; a < waves.waves[S].size(); a++ ) {
                for( size_t b= spin.ordered? 0 : a; b < waves.waves[Sp].size(); b++ ) {
                    const Waves::Wave &A = waves.waves[S][a], &B = waves.waves[Sp][b];
                    const double selected = selection.weight( A.state, B.state );
                    if( selected == 0. ) continue;
                    WavePair pair = { S, Sp, a, b, {} };
                    for( int u= std::abs( A.lp-B.lp ); u <= A.lp+B.lp; u+= 2 ) {
                        for( int k= std::max( std::abs( u-spin.rank ), std::abs( A.state.j-B.state.j ) ); k <= std::min( u+spin.rank, A.state.j+B.state.j ); k++ ) {
                            const double angle = spin.rank == 0? reduced_spin( A.lp, 2*S, 2*A.state.j, u, B.lp, 2*B.state.j )
                                                              : reduced_spin_vector( A.lp, 2*S, 2*A.state.j, u, k, B.lp, 2*Sp, 2*B.state.j, sigma );
                            const double c = selected*angle*(2.*u+1.)*sign( (A.lp-B.lp-u)/2 );
                            if( c != 0. ) pair.multipoles.push_back( { u, k, c } );
                        }
                    }
                    if( !pair.multipoles.empty() ) pairs.push_back( std::move( pair ) );
                }
            }
        }
    }
    return pairs;
}

/**
 * The c.m. part of the operator exp(i x p2_z), p2 = (K - kappa)/sqrt(2), between pair states, for every S, mj and ML (conserved, because x is along z). The factors
 * i^L of the wave functions in momentum space are included, everything is real. As a function of x every element is a polynomial times exp(-nu x^2/8).
 */
class CentreMotion
{
public:
    CentreMotion( const Basis& basis, const Waves& waves, double x ) : basis( basis ), matrices( size_t( basis.Emax+1 )*(basis.Emax+1)*(basis.Emax+1) )
    {
        std::vector<std::vector<double>> j;
        bessel_table( 2*basis.Emax, x/std::sqrt( 2. ), waves.K.x, j );
        threej::Table& three = threej::local();
        for( int e= 0; e <= basis.Emax; e++ ) {
            for( int f= 0; f <= basis.Emax; f++ ) {
                for( int ML= 0; ML <= std::min( e, f ); ML++ ) {
                    const std::vector<Basis::Centre> &rows = basis.centre[e][ML], &columns = basis.centre[f][ML];
                    std::vector<double>& m = matrices[position( e, f, ML )];
                    m.assign( rows.size()*columns.size(), 0. );
                    for( size_t r= 0; r < rows.size(); r++ ) {
                        for( size_t c= 0; c < columns.size(); c++ ) {
                            const int L = rows[r].L, Lp = columns[c].L;
                            const std::vector<double> &a = waves.centre[e].at( L ), &b = waves.centre[f].at( Lp );
                            for( int v= std::abs( L-Lp ); v <= L+Lp; v+= 2 ) {
                                double sum= 0.;
                                #pragma omp simd reduction( + : sum )
                                for( size_t i= 0; i < a.size(); i++ ) sum+= a[i]*b[i]*j[v][i];
                                m[r*columns.size()+c]+= sum*(2.*v+1.)*sign( (L-Lp+v)/2 )*sign( L-ML )*three.get( 2*L, 2*v, 2*Lp, -2*ML, 0, 2*ML )*reduced( L, v, Lp );
                            }
                        }
                    }
                }
            }
        }
    }
    /// The matrix [c.m. states of energy e][c.m. states of energy f] for |ML|
    const std::vector<double>& get( int e, int f, int ML ) const { return matrices[position( e, f, ML )]; }

private:
    size_t position( int e, int f, int ML ) const { return ( size_t( e )*(basis.Emax+1)+f )*(basis.Emax+1)+ML; }
    const Basis& basis;
    std::vector<std::vector<double>> matrices;
};

/**
 * The products of two pair states and a c.m. matrix, summed over the c.m. states and over a list of pair states: numbers for every pair of relative states, the bra with S
 * and mj and the ket with Sp and mj-q. Without spin operator S = Sp and q = 0. One (S, Sp, mj) at a time, so that the matrix stays in the cache.
 */
class RelativeProducts
{
public:
    /// Two pair states, the ket has the projection of the bra minus q
    struct Item {
        const std::vector<double> *bra, *ket;
        const Basis::Layout *bra_layout, *ket_layout;
    };
    explicit RelativeProducts( const Basis& basis ) : basis( basis ) {}

    /**
     * Calculates the sum of bra*(c.m. matrix)*ket.
     * @param S total spin of the bra
     * @param Sp total spin of the ket
     * @param mj projection of the relative state of the bra
     * @param q the ket has mj-q
     * @param items the pair states
     * @param centre the c.m. matrices
     * @param limit only pairs of relative states with at most this energy together; the others are not calculated
     * @return the matrix [bra][ket] of the states basis.relative[S][mj+jmax] and basis.relative[Sp][mj-q+jmax], null if it is zero
     */
    const double* matrix( int S, int Sp, int mj, int q, const std::vector<Item>& items, const CentreMotion& centre, int limit )
    {
        const size_t n = basis.relative[Sp][mj-q+basis.jmax].size(), bra_group = basis.group( S, mj ), ket_group = basis.group( Sp, mj-q );
        const std::vector<Basis::Relative>& bra_states = basis.relative[S][mj+basis.jmax];
        bool any= false;
        for( const Item& item : items ) {
            const Basis::Layout &in = *item.ket_layout, &out = *item.bra_layout;
            const size_t begin = in.first[ket_group], end = in.first[ket_group+1];
            if( begin == end || out.first[bra_group] == out.first[bra_group+1] ) continue;
            if( !any ) sum.assign( basis.relative[S][mj+basis.jmax].size()*n, 0. );
            any= true;
            for( int odd= 0; odd <= 1; odd++ ) { // the relative states of one parity are next to each other
                int low= n, high= 0;
                for( size_t k= begin; k < end; k++ ) {
                    const Basis::Block& K = in.blocks[k];
                    if( K.odd != odd ) continue;
                    low= std::min( low, K.first );
                    high= std::max( high, K.first+K.columns );
                }
                const int length = high-low;
                if( length <= 0 ) continue;
                for( size_t block= out.first[bra_group]; block < out.first[bra_group+1]; block++ ) {
                    const Basis::Block& B = out.blocks[block];
                    const int last = basis.end( Sp, mj-q, odd, limit-bra_states[B.first].e ); // of the ket states that are needed, the energies are ascending
                    if( last <= low ) continue;
                    half.assign( size_t( B.rows )*length, 0. );
                    for( size_t k= begin; k < end; k++ ) {
                        const Basis::Block& K = in.blocks[k];
                        const int columns = std::min( K.columns, last-K.first );
                        if( K.odd != odd || columns <= 0 ) continue;
                        const std::vector<double>& eps = centre.get( B.centre, K.centre, std::abs( B.ML ) );
                        for( int t= 0; t < B.rows; t++ ) add_rows( columns, K.rows, &eps[t*K.rows], 1, item.ket->data()+K.offset, K.columns, half.data()+size_t( t )*length+K.first-low );
                    }
                    double* target = sum.data()+B.first*n+low;
                    for( int i= 0; i < B.columns; i++ ) {
                        const int wanted = std::min( length, basis.end( Sp, mj-q, odd, limit-bra_states[B.first+i].e )-low );
                        if( wanted <= 0 ) break;
                        add_rows( wanted, B.rows, item.bra->data()+B.offset+i, B.columns, half.data(), length, target+i*n );
                    }
                }
            }
        }
        return any? sum.data() : nullptr;
    }

    static void axpy( int n, double a, const double* x, double* y )
    {
        #pragma omp simd
        for( int i= 0; i < n; i++ ) y[i]+= a*x[i];
    }
    /**
     * y += sum_r a[r*step] x[r], four rows at a time (y is loaded and stored less often).
     * @param n length of a row
     * @param rows number of rows
     * @param a, step the factors and the distance between them
     * @param x, stride the rows and the distance between them
     * @param[in,out] y the sum
     */
    static void add_rows( int n, int rows, const double* a, int step, const double* x, int stride, double* y )
    {
        int r= 0;
        for( ; r+4 <= rows; r+= 4, a+= 4*step, x+= 4*size_t( stride ) ) {
            const double a0 = a[0], a1 = a[step], a2 = a[2*step], a3 = a[3*step];
            const double *x0 = x, *x1 = x+stride, *x2 = x1+stride, *x3 = x2+stride;
            #pragma omp simd
            for( int i= 0; i < n; i++ ) y[i]+= a0*x0[i]+a1*x1[i]+a2*x2[i]+a3*x3[i];
        }
        for( ; r < rows; r++, a+= step, x+= stride ) axpy( n, *a, x, y );
    }

private:
    const Basis& basis;
    std::vector<double> sum, half;
};

/**
 * The relative part of the operator, correlated minus uncorrelated: all different radial integrals. An element between the states a and b (before the correlation operator)
 * with projection mj is sum_u (-1)^(ja-mj) (ja u jb; -mj 0 mj) D_abu(x), so the pair states are needed only in the sums over mj with this 3j symbol. With the spin
 * operator it is sum_uk (-1)^(ja-mj) (ja k jb; -mj q mj-q) <u 0 1 q|k q> D_abuk(x). The integrals are sorted by the class of a and b, T(a) + 2 T(b) + 4 (parity of the
 * relative energies), and then by the energy of a and b. If the pairs are not ordered, T(a) != T(b) has T(a) = 0.
 */
class RelativeIntegrals
{
public:
    /**
     * The element <a|b> of a matrix of RelativeProducts: it is multiplied with (-1)^(ja-mj) (ja k jb; -mj q mj-q) and added to the reduced elements (a, b, k). These
     * coefficients are the same for all states with ja and jb.
     */
    struct Place {
        std::uint32_t at, transposed; ///< positions of <a|b> and <b|a> in the matrix (both the same if <b|a> is not needed)
        std::uint32_t reduced; ///< position of the first k
        std::uint16_t energy; ///< of a and b together
        std::uint32_t threej : 24, count : 7, negative : 1; ///< first coefficient, number of k, sign of <b|a> relative to <a|b>
    };
    static constexpr int CLASSES = 8;
    static constexpr size_t BLOCK = 256; ///< number of radial integrals that are summed together

    RelativeIntegrals( const Basis& basis, const Waves& waves, const std::vector<WavePair>& pairs, const SpinOperator& spin )
        : rank( spin.rank ), jmax( basis.jmax )
    {
        // the pairs of waves that belong to the same integral
        typedef std::array<int, 6> Key; // S, a, Sp, b, u, k; a, b: positions among the states with mj = 0
        std::map<Key, std::vector<std::array<int, 2>>> found; // pair of waves and its multipole
        std::array<std::vector<int>, 2> state; // of every wave
        for( int S= 0; S <= 1; S++ ) {
            for( const Waves::Wave& w : waves.waves[S] ) {
                const std::vector<Basis::Relative>& list = basis.relative[S][basis.jmax];
                int i= 0;
                while( list[i].n != w.state.n || list[i].l != w.state.l || list[i].j != w.state.j ) i++;
                state[S].push_back( i );
            }
        }
        for( size_t p= 0; p < pairs.size(); p++ ) {
            const WavePair& pair = pairs[p];
            for( size_t i= 0; i < pair.multipoles.size(); i++ ) {
                found[{{ pair.S, state[pair.S][pair.a], pair.Sp, state[pair.Sp][pair.b], pair.multipoles[i].u, pair.multipoles[i].k }}].push_back( {{ (int)p, (int)i }} );
            }
        }
        std::vector<std::pair<std::array<int, 2>, Key>> order; // class and energy first
        for( const auto& f : found ) {
            const Basis::Relative &a = basis.relative[f.first[0]][basis.jmax][f.first[1]], &b = basis.relative[f.first[2]][basis.jmax][f.first[3]];
            const int isospin = a.T != b.T && !spin.ordered? 2 : a.T+2*b.T;
            order.push_back( {{{ isospin+4*( ( a.e+b.e ) & 1 ), a.e+b.e }}, f.first } );
        }
        std::sort( order.begin(), order.end() );
        for( std::vector<std::vector<Place>>& p : places ) p.resize( 4*(2*jmax+1) );
        for( std::vector<size_t>& e : reduced_end ) e.assign( 2*basis.Emax+1, 0 );
        struct Entry { // integral D
            int kind, energy; // class; quanta of a and b together
            std::uint32_t reduced;
            std::array<double, 3> coupling; // [q+1] <u 0 1 q|k q>
        };
        std::vector<Entry> entries;
        std::vector<Use> uses;
        std::map<std::array<int, 4>, size_t> known;
        std::map<std::array<int, 6>, size_t> known_threej; // q, ja, jb, mj, first k, number
        std::map<std::array<int, 3>, int> known_radial;
        for( const auto& o : order ) {
            const int S = o.second[0], ia = o.second[1], Sp = o.second[2], ib = o.second[3], u = o.second[4], k = o.second[5], entry = entries.size();
            for( const std::array<int, 2>& use : found[o.second] ) {
                const WavePair& pair = pairs[use[0]];
                const double orders = !spin.ordered && ia == ib && pair.a != pair.b? 2. : 1.; // two partial waves of the same state: both orders belong to the same element
                add_uses( waves, waves.waves[S][pair.a], waves.waves[Sp][pair.b], u, entry, orders*pair.multipoles[use[1]].factor, known_radial, uses );
            }
            const Basis::Relative &a = basis.relative[S][basis.jmax][ia], &b = basis.relative[Sp][basis.jmax][ib];
            // the reduced elements have all k from the lowest possible one, without the spin operator only those with the parity of l+l'
            const int kstep = rank == 0? 2 : 1, kmin = std::abs( a.j-b.j )+( rank == 0? ( a.j-b.j+a.l+b.l ) & 1 : 0 ), count = ( a.j+b.j-kmin )/kstep+1;
            const auto position = known.insert( {{{ S, ia, Sp, ib }}, nreduced } );
            if( position.second ) {
                const double transposed = ia == ib || spin.ordered? 0. : sign( a.l+b.l );
                for( int q= -rank; q <= rank; q++ ) {
                    for( int mj= std::max( -a.j, q-b.j ); mj <= std::min( a.j, q+b.j ); mj++ ) {
                        const auto place = [&]( const Basis::Relative& s, int m ) {
                            const std::vector<Basis::Relative>& list = basis.relative[s.S][m+basis.jmax];
                            return size_t( std::find_if( list.begin(), list.end(), [&]( const Basis::Relative& x ) { return x.n == s.n && x.l == s.l && x.j == s.j; } )-list.begin() );
                        };
                        const auto coefficients = known_threej.insert( {{{ q, a.j, b.j, mj, kmin, count }}, threej.size() } );
                        if( coefficients.second ) {
                            for( int i= 0; i < count; i++ ) threej.push_back( sign( a.j-mj )*threej::local().get( 2*a.j, 2*(kmin+i*kstep), 2*b.j, -2*mj, 2*q, 2*(mj-q) ) );
                        }
                        const size_t n = basis.relative[Sp][mj-q+basis.jmax].size(), row = place( a, mj ), column = place( b, mj-q ), at = row*n+column;
                        places[q+1][group( S, Sp, mj )].push_back( { std::uint32_t( at ), std::uint32_t( transposed != 0.? column*n+row : at ), std::uint32_t( nreduced ), std::uint16_t( a.e+b.e ), std::uint32_t( coefficients.first->second ),
                                                                     std::uint32_t( count ), transposed < 0. } );
                    }
                }
                nreduced+= count;
                reduced_end[o.first[0]][a.e+b.e]= nreduced;
            }
            Entry e = { o.first[0], o.first[1], std::uint32_t( position.first->second+( k-kmin )/kstep ), {} };
            for( int q= -rank; q <= rank; q++ ) e.coupling[q+1]= rank == 0? 1. : clebsch( u, 0, 1, q, k, q );
            entries.push_back( e );
        }
        for( std::vector<std::vector<Place>>& all : places ) {
            for( std::vector<Place>& list : all ) std::stable_sort( list.begin(), list.end(), []( const Place& x, const Place& y ) { return x.energy < y.energy; } );
        }
        // the radial integrals of every class, by class and energy, and the matrix from the reduced elements to them
        typedef std::array<int, 7> Order; // class, energy, part, radial integral, slot, factors
        const auto order_of = [&]( const Use& use ) { return Order{{ entries[use.entry].kind, entries[use.entry].energy, use.part, use.radial, use.slot, use.g[0], use.g[1] }}; };
        std::stable_sort( uses.begin(), uses.end(), [&]( const Use& x, const Use& y ) { return order_of( x ) < order_of( y ); } );
        first.fill( 0 );
        first_reduced.fill( 0 );
        for( int c= 0; c < CLASSES; c++ ) { // the reduced elements are in the order of the classes and the energies, too
            for( size_t e= 0; e < reduced_end[c].size(); e++ ) reduced_end[c][e]= std::max( reduced_end[c][e], e == 0? first_reduced[c] : reduced_end[c][e-1] );
            first_reduced[c+1]= reduced_end[c].back();
        }
        for( size_t i= 0; i < uses.size(); i++ ) {
            const Order o = order_of( uses[i] );
            if( i == 0 || o != order_of( uses[i-1] ) ) {
                columns.push_back( { o[1], uses[i].part, uses[i].radial, uses[i].slot, uses[i].g, 0 } );
                first_weight.push_back( weights.size() );
                for( int c= o[0]+1; c <= CLASSES; c++ ) first[c]= columns.size();
                if( i == 0 || !std::equal( o.begin(), o.begin()+3, order_of( uses[i-1] ).begin() ) || columns.size()-runs.back().begin > BLOCK ) runs.push_back( { columns.size()-1, 0, o[0], o[1], o[2] } );
                runs.back().end= columns.size();
            }
            const Entry& e = entries[uses[i].entry];
            const auto same = std::find_if( weights.begin()+first_weight.back(), weights.end(), [&]( const Weight& w ) { return w.reduced == e.reduced; } );
            Weight& w = same != weights.end()? *same : *weights.insert( weights.end(), { e.reduced, {} } );
            for( int q= 0; q < 3; q++ ) w.factor[q]+= uses[i].factor*e.coupling[q];
        }
        first_weight.push_back( weights.size() );
        nintegrals= entries.size();
        if( threej.size() >> 24 || 2*jmax+3 > 127 ) throw Error( "SpectatorDensity: too many relative states" );
    }

    /// Number of radial integrals, those that belong to several classes counted for every one
    size_t size() const { return columns.size(); }
    /// Number of the integrals D
    size_t integrals() const { return nintegrals; }

    /// Number of reduced elements (a, b, k)
    size_t reduced_size() const { return nreduced; }
    /**
     * The sums over mj of products of pair states.
     * @param products workspace
     * @param q projection of the spin operator
     * @param items the pair states
     * @param centre the c.m. matrices
     * @param limit only elements with at most this energy of a and b together, the others are 0
     * @param[out] reduced the elements (a, b, k)
     */
    void project( RelativeProducts& products, int q, const std::vector<RelativeProducts::Item>& items, const CentreMotion& centre, int limit, std::vector<double>& reduced ) const
    {
        reduced.assign( nreduced, 0. );
        for( int S= 0; S <= 1; S++ ) {
            for( int Sp= 0; Sp <= 1; Sp++ ) {
                for( int mj= -jmax; mj <= jmax; mj++ ) {
                    const std::vector<Place>& list = places[q+1][group( S, Sp, mj )];
                    const double* m = list.empty() || list[0].energy > limit? nullptr : products.matrix( S, Sp, mj, q, items, centre, limit );
                    if( !m ) continue;
                    for( const Place& p : list ) {
                        if( p.energy > limit ) break;
                        double value= m[p.at];
                        if( p.transposed != p.at ) value+= p.negative? -m[p.transposed] : m[p.transposed];
                        if( value == 0. ) continue;
                        const double* t = threej.data()+p.threej;
                        double* y = reduced.data()+p.reduced;
                        #pragma omp simd
                        for( unsigned k= 0; k < p.count; k++ ) y[k]+= value*t[k];
                    }
                }
            }
        }
    }
    /**
     * From the reduced elements to the factors of the radial integrals, for one q. An integral D is a sum of radial integrals, so sum_i D_i(x) V_i is a sum over the radial
     * integrals and the integrals D are never calculated. Several numbers per element at the same time: the coefficients of the oscillator functions of x.
     * @param q projection of the spin operator
     * @param begin, end columns of the same energy
     * @param N numbers per element
     * @param reduced [element][N] the reduced elements, from the one with the index first on
     * @param first index of the first one
     * @param[in,out] out [column][N] the factors of the radial integrals are added
     */
    void add_integrals( int q, size_t begin, size_t end, int N, const double* reduced, size_t first, double* out ) const
    {
        for( size_t i= begin; i < end; i++, out+= N ) {
            for( size_t k= first_weight[i]; k < first_weight[i+1]; k++ ) {
                const double w = weights[k].factor[q+1], *in = reduced+( weights[k].reduced-first )*N;
                #pragma omp simd
                for( int n= 0; n < N; n++ ) out[n]+= w*in[n];
            }
        }
    }

    /**
     * Calculates the radial integrals, for all x.
     * @param waves the wave functions
     * @param x the values of x
     * @param umax largest multipole
     */
    void calculate( const Waves& waves, const std::vector<double>& x, int umax )
    {
        // the different numbers among the columns, sorted by radial integral; their positions are in the order of the columns
        std::map<std::array<int, 4>, size_t> known; // radial integral, slot, factors
        for( Column& column : columns ) column.position= known.insert( { {{ column.radial, column.slot, column.g[0], column.g[1] }}, known.size() } ).first->second;
        nvalues= known.size();
        const size_t groups = ( x.size()+XVALUES-1 )/XVALUES;
        table.assign( groups*nvalues, XVector{} );
        #pragma omp parallel
        {
            std::vector<std::vector<double>> j;
            #pragma omp for schedule( dynamic, 1 )
            for( size_t group= 0; group < groups; group++ ) {
                for( size_t ix= group*XVALUES; ix < std::min( x.size(), (group+1)*XVALUES ); ix++ ) {
                    bessel_table( umax, x[ix]/std::sqrt( 2. ), waves.kappa.x, j );
                    int last= -1;
                    std::array<double, PRODUCTS> f = {};
                    for( const auto& value : known ) {
                        const int i = value.first[0], slot = value.first[1], ga = value.first[2], gb = value.first[3];
                        const Radial& R = radial[i];
                        if( i != last ) f= integrate( waves.functions[R.a], waves.functions[R.b], j[R.u] );
                        last= i;
                        double y= f[slot];
                        if( ga != 0 ) y= slot == 1? gb*f[1]+ga*f[2]+ga*gb*f[3] : gb*f[4]+ga*f[5];
                        table[group*nvalues+value.second][ix-group*XVALUES]= y;
                    }
                }
            }
        }
    }
    /// @param group the group of x: XVALUES*group, ... @return the values that belong to Column::position
    const XVector* values( size_t group ) const { return table.data()+group*nvalues; }

    /// A radial integral of one class
    struct Column {
        int energy, part; ///< quanta of a and b together; term of the correlated part
        int radial, slot;
        std::array<int, 2> g; ///< see Use
        size_t position; ///< in values()
    };
    std::vector<Column> columns; ///< sorted by class, energy and part
    /// Consecutive columns (at most BLOCK) of the same class, energy and part
    struct Run {
        size_t begin, end;
        int kind, energy, part;
    };
    std::vector<Run> runs;
    std::array<size_t, CLASSES+1> first; ///< first column of every class
    std::array<size_t, CLASSES+1> first_reduced; ///< first reduced element of every class
    std::array<std::vector<size_t>, CLASSES> reduced_end; ///< [e]: end of the reduced elements with at most this energy of a and b together

private:
    static constexpr int PRODUCTS = 6; ///< products of the functions of a and b
    /// The integral of two radial functions and j_u; a tensor function comes last
    struct Radial {
        int a, b, u;
    };
    /**
     * Term of an integral D (entry): factor times a number made from a radial integral. Slot 0, 1, 2 with one tensor function are the products b t, c t, s t; without they are
     * the terms c, s and cs with the spin-isospin factors g of a and b, which are the same for all states of a class: T and l fix S.
     */
    struct Use {
        int radial, slot, part, entry;
        std::array<int, 2> g; ///< 0 if not needed
        double factor;
    };
    /// Element of the matrix from the reduced elements to the radial integrals
    struct Weight {
        std::uint32_t reduced;
        std::array<double, 3> factor; ///< [q+1]
    };

    /// The integrals without tensor function: correlated minus uncorrelated with the central function, then b s, s b, s s, c s, s c (b bare, c central, s spin-isospin); with one: b t, c t, s t; with two: t t
    static std::array<double, PRODUCTS> integrate( const Waves::Function& A, const Waves::Function& B, const std::vector<double>& j )
    {
        const size_t n = j.size();
        const double *a0 = A.f[0].data(), *a1 = A.f[1].data(), *a2 = A.f[2].data(), *b0 = B.f[0].data(), *b1 = B.f[1].data(), *b2 = B.f[2].data(), *z = j.data();
        double s0= 0., s1= 0., s2= 0., s3= 0., s4= 0., s5= 0.;
        if( A.q[0] ) {
            #pragma omp simd reduction( + : s0 )
            for( size_t i= 0; i < n; i++ ) s0+= a0[i]*b0[i]*z[i];
        } else if( B.q[0] ) {
            #pragma omp simd reduction( + : s0, s1, s2 )
            for( size_t i= 0; i < n; i++ ) {
                const double t = b0[i]*z[i];
                s0+= a0[i]*t;
                s1+= a1[i]*t;
                s2+= a2[i]*t;
            }
        } else {
            #pragma omp simd reduction( + : s0, s1, s2, s3, s4, s5 )
            for( size_t i= 0; i < n; i++ ) {
                const double A0 = a0[i]*z[i], A1 = a1[i]*z[i], A2 = a2[i]*z[i];
                s0+= A1*(b0[i]+b1[i])+A0*b1[i];
                s1+= A0*b2[i];
                s2+= A2*b0[i];
                s3+= A2*b2[i];
                s4+= A1*b2[i];
                s5+= A2*b1[i];
            }
        }
        return {{ s0, s1, s2, s3, s4, s5 }};
    }

    /// The radial integrals of two waves with the matrix elements of the operators: c times correlated minus uncorrelated belongs to the entry
    void add_uses( const Waves& waves, const Waves::Wave& A, const Waves::Wave& B, int u, int entry, double c, std::map<std::array<int, 3>, int>& known, std::vector<Use>& uses )
    {
        for( const int with : { 0, 1 } ) { // tensor function in the first, in the second
            for( const int in : { 0, 1 } ) {
                int a = with? A.with_tensor : A.plain, b = in? B.with_tensor : B.plain;
                if( a < 0 || b < 0 ) continue;
                int ga = std::lround( A.spinisospin() ), gb = std::lround( B.spinisospin() );
                if( waves.functions[a].q > waves.functions[b].q ) { // the integrals are symmetric
                    std::swap( a, b );
                    std::swap( ga, gb );
                }
                const auto found = known.insert( {{{ a, b, u }}, (int)radial.size() } );
                if( found.second ) radial.push_back( { a, b, u } );
                const int r = found.first->second;
                const double w = c*( with? A.tensor : 1. )*( in? B.tensor : 1. );
                if( with && in ) {
                    uses.push_back( { r, 0, 1, entry, {}, w } );
                } else if( with || in ) {
                    uses.insert( uses.end(), { { r, 0, 1, entry, {}, w }, { r, 1, 3, entry, {}, w }, { r, 2, 5, entry, {}, w*ga } } );
                } else {
                    uses.insert( uses.end(), { { r, 0, 0, entry, {}, w }, { r, 1, 2, entry, {{ ga, gb }}, w }, { r, 2, 4, entry, {{ ga, gb }}, w } } );
                }
            }
        }
    }

    size_t group( int S, int Sp, int mj ) const { return size_t( 2*S+Sp )*(2*jmax+1)+mj+jmax; }

    int rank, jmax;
    size_t nreduced = 0;
    std::array<std::vector<std::vector<Place>>, 3> places; ///< [q+1][group( S, Sp, mj )]
    std::vector<double> threej; ///< the coefficients of Place
    std::vector<Weight> weights; ///< sorted by column
    std::vector<size_t> first_weight; ///< [column], one more at the end
    std::vector<Radial> radial;
    size_t nintegrals = 0;
    size_t nvalues = 0; ///< number of different values for one x
    std::vector<XVector> table; ///< [group of x][Column::position]
};

/**
 * sum += sum_n c[n] sum_e V[e*stride + n] R_e over some radial integrals R, for XVALUES values of x together.
 * @tparam N number of n
 * @param columns the radial integrals
 * @param count number of e
 * @param V the numbers for every integral and oscillator function
 * @param stride distance between the numbers of two integrals
 * @param c oscillator functions at the values of x
 * @param R values of the radial integrals
 * @param[in,out] sum the result is added
 */
template <int N> void sum_products( const RelativeIntegrals::Column* columns, size_t count, const double* V, int stride, const XVector* c, const XVector* R, XVector& sum )
{
    XVector s[N] = {};
    for( size_t e= 0; e < count; e++, V+= stride ) {
        const XVector& r = R[columns[e].position];
        for( int n= 0; n < N; n++ ) s[n]+= V[n]*r;
    }
    for( int n= 0; n < N; n++ ) sum+= s[n]*c[n];
}

/// The same for any number of n, stride = used
void sum_products( const RelativeIntegrals::Column* columns, size_t count, int used, const double* V, const XVector* c, const XVector* R, XVector& sum )
{
    typedef void ( *Kernel )( const RelativeIntegrals::Column*, size_t, const double*, int, const XVector*, const XVector*, XVector& );
    static const Kernel kernels[8] = { sum_products<1>, sum_products<2>, sum_products<3>, sum_products<4>, sum_products<5>, sum_products<6>, sum_products<7>, sum_products<8> };
    for( int n= 0; n < used; n+= 8 ) kernels[std::min( used-n, 8 )-1]( columns, count, V+n, used, c+n, R, sum );
}

/**
 * F(x) = sum over the relative integrals of D(x) V(x). V has the sums over all pair states. It is a polynomial times exp(-nu x^2/8), i.e. a finite sum of oscillator
 * functions with l = 0 (even in x) or 1 (odd) and the parameter nu/4, so the sums over the pair states are needed at a few values of x only. The degree of the polynomial
 * is at most the energy of the two pair states minus the one of their relative states. The nodes are nested (Interpolation): the first N of them give the polynomials with
 * N terms, so the node with number i is needed for the relative states of low energy only, see limit().
 */
struct Expansion {
    /// @param count number of the few values @param nu oscillator parameter of the nucleons @param x all values of x
    Expansion( int count, double nu, const std::vector<double>& x ) : few( gauss_legendre( 40*count, 0., std::sqrt( ( 16.*count+24. )/nu ) ).x, count, 0.5*nu ), nfew( count ), nx( x.size() ), groups( ( nx+XVALUES-1 )/XVALUES )
    {
        const Nodes rule = oscillator_rule( count, 0.25*nu ); // for the products of two of the functions
        std::vector<double> functions( nfew );
        for( std::vector<std::vector<double>>& all : from_nodes ) {
            for( int N= 1; N <= nfew; N++ ) all.push_back( std::vector<double>( size_t( N )*N, 0. ) );
        }
        for( size_t r= 0; r < rule.x.size(); r++ ) {
            const Interpolation::Weights weights = few.weights( rule.x[r] );
            for( int odd= 0; odd < 2; odd++ ) {
                oscillator( nfew-1, odd, rule.x[r], 0.25*nu, functions.data() );
                for( int N= 1; N <= nfew; N++ ) {
                    for( int i= 0; i < N; i++ ) {
                        for( int n= 0; n < N; n++ ) from_nodes[odd][N-1][i*N+n]+= rule.w[r]*functions[n]*weights[odd][N-1][i];
                    }
                }
            }
        }
        for( int odd= 0; odd < 2; odd++ ) {
            at_x[odd].assign( groups*nfew, XVector{} );
            for( size_t i= 0; i < nx; i++ ) {
                oscillator( nfew-1, odd, x[i], 0.25*nu, functions.data() );
                for( int n= 0; n < nfew; n++ ) at_x[odd][i/XVALUES*nfew+n][i%XVALUES]= functions[n];
            }
        }
    }
    /// @param Etot largest energy of the two pair states together @param node number of a node @return largest energy of the two relative states that need this node
    static int limit( int Etot, int node ) { return Etot-2*node; }

    Interpolation few;
    int nfew;
    size_t nx, groups; ///< number of values of x, and of groups of XVALUES of them
    std::array<std::vector<std::vector<double>>, 2> from_nodes; ///< [odd][N-1][node*N + n]: from the values at the first N nodes to the coefficients of the oscillator functions n < N
    std::array<std::vector<XVector>, 2> at_x; ///< [odd][group of x*nfew + n]
};

/// The sums F(x) for several rows (sets of reduced elements), see Expansion. One object per thread
class FourierSums
{
public:
    typedef std::array<double, RelativeIntegrals::CLASSES> Classes;

    /// @param split the terms of the correlated part apart
    FourierSums( const RelativeIntegrals& integrals, const Expansion& expansion, bool split ) : integrals( integrals ), ex( expansion ), parts( split? CORRELATION_TERMS : 1 ) {}

    /// Starts new sums. @param largest largest energy of bra and ket together @param number number of rows
    void start( int largest, size_t number )
    {
        Etot= largest;
        rows= number;
        size= 0;
        // the integrals of one class and energy have the same number of oscillator functions
        levels.clear();
        offset.assign( integrals.runs.size(), 0 );
        for( size_t i= 0; i < integrals.runs.size(); i++ ) {
            const RelativeIntegrals::Run& run = integrals.runs[i];
            const int N = terms( run.kind, run.energy );
            if( N <= 0 ) continue;
            if( levels.empty() || levels.back().kind != run.kind || levels.back().energy != run.energy ) levels.push_back( { run.kind, run.energy, N, run.begin, run.end, size } );
            levels.back().end= run.end;
            offset[i]= size;
            size+= ( run.end-run.begin )*N;
        }
        V.assign( rows*size, 0. );
    }
    /**
     * Adds to a row.
     * @param row the row
     * @param q projection of the spin operator
     * @param reduced the reduced elements at the few values of x
     * @param stride distance between those of two values of x
     */
    void add( size_t row, int q, const double* reduced, size_t stride )
    {
        for( const Level& level : levels ) {
            const std::vector<size_t>& ends = integrals.reduced_end[level.kind];
            const size_t begin = level.energy == 0? integrals.first_reduced[level.kind] : ends[level.energy-1], elements = ends[level.energy]-begin;
            const int N = level.N;
            const double* matrix = ex.from_nodes[odd( level.kind )][N-1].data();
            expanded.assign( elements*N, 0. ); // [element][oscillator function]
            for( int i= 0; i < N; i++ ) {
                const double *in = reduced+i*stride+begin, *m = matrix+i*N;
                for( size_t e= 0; e < elements; e++ ) {
                    double* out = expanded.data()+e*N;
                    const double value = in[e];
                    #pragma omp simd
                    for( int n= 0; n < N; n++ ) out[n]+= value*m[n];
                }
            }
            integrals.add_integrals( q, level.begin, level.end, N, expanded.data(), begin, V.data()+row*size+level.offset );
        }
    }
    /// Does the sums over the integrals, in runs of integrals and groups of x that stay in the cache
    void sum()
    {
        const size_t number = ex.groups*XVALUES;
        result.assign( rows*parts*number, Classes{} );
        for( size_t r= 0; r < integrals.runs.size(); r++ ) {
            const RelativeIntegrals::Run& run = integrals.runs[r];
            const int N = terms( run.kind, run.energy ), part = parts > 1? run.part : 0;
            if( N <= 0 ) continue;
            for( size_t group= 0; group < ex.groups; group++ ) {
                for( size_t row= 0; row < rows; row++ ) {
                    XVector sum = {};
                    sum_products( &integrals.columns[run.begin], run.end-run.begin, N, V.data()+row*size+offset[r], &ex.at_x[odd( run.kind )][group*ex.nfew], integrals.values( group ), sum );
                    for( int i= 0; i < XVALUES; i++ ) result[( row*parts+part )*number+group*XVALUES+i][run.kind]+= sum[i];
                }
            }
        }
    }
    /// @return after sum(): the values for every x and class
    const Classes* values( size_t row, int part ) const { return result.data()+( row*parts+part )*ex.groups*XVALUES; }

private:
    const RelativeIntegrals& integrals;
    const Expansion& ex;
    /// Radial integrals with the same class and energy
    struct Level {
        int kind, energy, N; ///< N: number of oscillator functions of x
        size_t begin, end; ///< columns
        size_t offset; ///< position in a row of V
    };
    /// @param kind class @return parity of the functions of x
    int odd( int kind ) const { return ( Etot+( kind >> 2 ) ) & 1; }
    /// @param kind class @param energy energy of the relative states @return number of oscillator functions of x that they can have
    int terms( int kind, int energy ) const { return energy > Etot-odd( kind )? 0 : std::min( ex.nfew, ( Etot-odd( kind )-energy )/2+1 ); }

    int parts, Etot = 0;
    size_t rows = 0, size = 0;
    std::vector<Level> levels;
    std::vector<size_t> offset; ///< [run]: position in a row of V
    std::vector<double> V, expanded; ///< V: [row], then for every run [column][oscillator function]
    std::vector<Classes> result;
};

const int CHANNELS = SpectatorChannel::COUNT;

/// Largest number of oscillator quanta of the occupied shells
int highest_quanta( const Occupation& filled )
{
    int highest= 0;
    for( size_t i= 0; i < std::max( filled[0].size(), filled[1].size() ); i++ ) highest= std::max( highest, quanta( i ) );
    return highest;
}

/// Largest number of oscillator quanta in the functions of the occupied shells
int highest_quanta( const Occupation& filled, const MeanField& field )
{
    if( field.oscillator() ) return highest_quanta( filled );
    int highest= 0;
    for( int t= 0; t < 2; t++ ) {
        for( size_t i= 0; i < filled[t].size(); i++ ) highest= std::max( highest, 2*(int)field.expansion( Species( t ), i ).size()-2+Shell::shells[i].getL() );
    }
    return highest;
}

/// [fm^-1] the functions of the spectator vanish above this momentum
/**
 * @brief Expansion of a product of two radial functions in momentum space in oscillator functions with nu/2 and angular momentum lambda: a polynomial times exp(-p^2/nu), so it is finite.
 * @param c the first function @param l its angular momentum @param d the second one @param lp its angular momentum @param nu oscillator parameter of both
 * @param lambda angular momentum of the oscillator functions: l+lp-lambda is even and not negative
 * @param p rule from 0 to the end of the functions
 * @return the coefficients of oscillator( n, lambda, p, 2/nu ), empty if one of the functions is
 */
std::vector<double> product_expansion( const MeanField::Expansion& c, int l, const MeanField::Expansion& d, int lp, double nu, int lambda, const Nodes& p )
{
    if( c.empty() || d.empty() ) return {};
    const int nmax = c.size()+d.size()-2+( l+lp-lambda )/2;
    std::vector<double> result( nmax+1, 0. ), value( nmax+1 );
    for( size_t i= 0; i < p.x.size(); i++ ) {
        const double f = p.w[i]*p.x[i]*p.x[i]*momentum_function( c, l, nu, p.x[i] )*momentum_function( d, lp, nu, p.x[i] );
        oscillator( nmax, lambda, p.x[i], 2./nu, value.data() );
        for( int n= 0; n <= nmax; n++ ) result[n]+= f*value[n];
    }
    return result;
}

double spectator_range( double nu, int highest ) { return std::sqrt( nu )*(std::sqrt( 2.*highest+3. )+6.); }

/// Add the channels of a pair type (index 0 pp, 1 nn, 2 np)
std::array<double, 3> by_type( const SpectatorDensity::Channels& values )
{
    std::array<double, 3> sum = {{ 0., 0., 0. }};
    for( int c= 0; c < CHANNELS; c++ ) sum[SpectatorChannel::at( c ).type()]+= values[c];
    return sum;
}

} // namespace

SpectatorDensity::SpectatorDensity( double nu, double pmax, double step, bool split ) : split( split ), nu( nu ), pmax( pmax ), step( step ), range3( 0. ) {}

SpectatorDensity::SpectatorDensity( const NucleusIso& nucleus, const options::Settings& s, double pmax, const Accuracy& accuracy, const StateSelection& selection, bool split, const MeasuredPair& measured )
    : SpectatorDensity( std::move( calculate( nucleus, s, pmax, { measured }, accuracy, selection, split ).front() ) ) {}

std::vector<SpectatorDensity> SpectatorDensity::calculate( const NucleusIso& nucleus, const options::Settings& s, double pmax, const std::vector<MeasuredPair>& measured, const Accuracy& accuracy,
                                                           const StateSelection& selection, bool split )
{
    nucleus.check( s );
    const MeanField& field = nucleus.mean_field();
    const bool several = !field.oscillator(); // the pair states have several oscillator energies, and their functions depend on the charge
    std::vector<SpectatorDensity> results;
    for( size_t i= 0; i < measured.size(); i++ ) results.push_back( SpectatorDensity( s.nu( nucleus.getA() ), pmax, accuracy.relative_only? 0. : accuracy.step, split ) );
    if( results.empty() ) return results;
    const double nu = results[0].nu;
    std::vector<Term> terms;
    struct Function { // radial function of a spectator
        int l;
        MeanField::Expansion c; // empty for a shell without nucleons
    };
    std::vector<Function> functions; // the different ones
    const Occupation filled = {{ occupation( nucleus.getZ() ), occupation( nucleus.getA()-nucleus.getZ() ) }};
    const int shells = std::max( filled[0].size(), filled[1].size() );
    const int highest = highest_quanta( filled );
    std::array<std::vector<int>, 2> function; // [charge][shell]: index in functions
    for( int t= 0; t < 2; t++ ) {
        for( int i= 0; i < shells; i++ ) {
            const Function f = { Shell::shells[i].getL(), !several? field.expansion( Species( t ), i ) : i < (int)filled[t].size()? field.expansion( Species( t ), i ) : MeanField::Expansion() };
            const auto known = std::find_if( functions.begin(), functions.end(), [&]( const Function& g ) { return g.l == f.l && g.c == f.c; } );
            function[t].push_back( known-functions.begin() );
            if( known == functions.end() ) functions.push_back( f );
        }
    }
    const int Emax = 2*highest+( several? ( accuracy.quanta < 0? default_quanta( nucleus.getA() ) : accuracy.quanta ) : 0 ); // of a pair state
    const double root = std::sqrt( nu ), edge = std::sqrt( 2.*Emax+3. ); // edge: classical limit of the largest momentum of a pair state / root
    const double range3 = spectator_range( nu, highest_quanta( filled, field ) );
    for( SpectatorDensity& result : results ) result.range3= range3;
    if( nucleus.getA() < 3 || !( s.corr.central || s.corr.tensor || s.corr.spinisospin ) ) {
        return results;
    }

    const Basis basis( Emax, several );
    // the projectors on the spin and isospin of the measured pair: (3+sigma2.sigma3)/4 for S = 1, (1-sigma2.sigma3)/4 for S = 0, the same for T; for an np pair
    // the isospin operator is 1/2 plus or minus 1/2 times the exchange of the charges, for like nucleons T = 1. So all selections are sums of (at most) four parts,
    // which are calculated once: the operator of rank 0 or 1, without and with the exchange of the charges
    const bool spins = std::any_of( measured.begin(), measured.end(), []( const MeasuredPair& m ) { return m.S >= 0; } );
    const bool charge_exchange = std::any_of( measured.begin(), measured.end(), []( const MeasuredPair& m ) { return m.T >= 0; } );
    const int ranks = spins? 2 : 1;
    const PairVectors pairs( basis, filled, field, nucleus.getInputdir() );
    // rules for x and for the relative and c.m. momentum; the c.m. function limits x, the momentum p2 the relative one
    double xmax = accuracy.range*(16.+0.5*Emax)/root;
    if( accuracy.relative_only ) xmax*= RELATIVE_RANGE; // the spectator functions limit x too
    const double kappamax = std::max( 22., std::sqrt( 2. )*pmax+root*(edge+6.) ), Kmax = root*(edge+7.);
    const auto count = [&]( double phase, int more ) { return int( accuracy.nodes*(0.55*phase+more) ); }; // a Gauss-Legendre rule needs half the phase and some
    Nodes x = gauss_legendre( count( xmax*(pmax+8.), 40 ), 0., xmax );
    x.x.push_back( 0. ); // the value at x = 0 is the integral over p2
    x.w.push_back( 0. );
    const size_t nx = x.x.size();
    const Waves waves( basis, s, nu, gauss_legendre( count( kappamax*xmax/std::sqrt( 2. ), 60 ), 0., kappamax ), gauss_legendre( count( Kmax*xmax/std::sqrt( 2. ), 40 ), 0., Kmax ) );

    // The products of two spectator functions, expanded in oscillator functions: the terms (lambda, n) of the result
    const Nodes p3 = gauss_legendre( 80+4*highest_quanta( filled, field ), 0., range3 );
    std::vector<size_t> first_term; // [lambda]
    for( int lambda= 0; lambda <= 2*highest; lambda++ ) {
        first_term.push_back( terms.size() );
        for( int n= 0; 2*n+lambda <= 2*highest_quanta( filled, field ); n++ ) terms.push_back( { lambda, n } );
    }
    struct Product {
        size_t first; // index of n = 0 in terms
        std::vector<double> c; // [n]
    };
    std::vector<Product> products3;

    // The combinations (lambda, alpha <= gamma): their products, and the factor <alpha||C_lambda||gamma> of the exchange term, with the spin operator
    // <alpha||[C_lambda sigma]_kappa||gamma> for every kappa. The spectator functions do not depend on j,
    // shells with the same n and l are added in one term
    struct Shells {
        std::array<size_t, 4> product; // [ta + 2 tc], the charges of alpha and gamma: index in products3
        double factor;
    };
    std::map<std::array<int, 5>, Shells> position; // rank, lambda, kappa, alpha, gamma
    std::map<std::array<int, 3>, size_t> known_products;
    for( int al= 0; al < shells; al++ ) {
        for( int ga= al; ga < shells; ga++ ) {
            const int ja = Shell::shells[al].getTwo_j(), jc = Shell::shells[ga].getTwo_j(), la = Shell::shells[al].getL(), lc = Shell::shells[ga].getL();
            for( int rank= 0; rank < ranks; rank++ ) {
                for( int lambda= std::abs( la-lc ); lambda <= la+lc; lambda+= 2 ) {
                    for( int kappa= std::max( std::abs( lambda-rank ), std::abs( ja-jc )/2 ); kappa <= std::min( lambda+rank, (ja+jc)/2 ); kappa++ ) {
                        // -2 (2 lambda+1) i^(lc-la-lambda) <||C||> * 8 pi^2/(4 pi)^2, and the two orders of alpha and gamma
                        const double angle = rank == 0? reduced_spin( la, 1, ja, lambda, lc, jc ) : reduced_spin_vector( la, 1, ja, lambda, kappa, lc, 1, jc, std::sqrt( 6. ) );
                        const double factor = -(2.*lambda+1.)*sign( (lc-la-lambda)/2 )*angle*(al == ga? 1. : 2.);
                        Shells& entry = position[{{ rank, lambda, kappa, al, ga }}];
                        entry.factor= factor;
                        for( int charges= 0; charges < 4; charges++ ) {
                            const int f = function[charges & 1][al], g = function[charges >> 1][ga];
                            const auto known = known_products.insert( {{{ lambda, std::min( f, g ), std::max( f, g ) }}, products3.size() } );
                            if( known.second ) products3.push_back( { first_term[lambda], product_expansion( functions[f].c, functions[f].l, functions[g].c, functions[g].l, nu, lambda, p3 ) } );
                            entry.product[charges]= known.first->second;
                        }
                    }
                }
            }
        }
    }
    const int parts = split? TERMS : 1, width = parts*CHANNELS;
    typedef std::vector<std::vector<double>> Rows; // [(term, part, channel)][x], empty if zero
    std::array<std::array<Rows, 2>, 2> F; // [rank][exchange of the charges]
    for( int rank= 0; rank < ranks; rank++ ) {
        for( int exchanged= 0; exchanged <= ( charge_exchange? 1 : 0 ); exchanged++ ) F[rank][exchanged].resize( terms.size()*width );
    }

    const Expansion expansion( basis.Emax+1, nu, x.x );
    const int nfew = expansion.nfew;
    std::vector<CentreMotion> centre;
    for( const double q : expansion.few.nodes ) centre.emplace_back( basis, waves, q );
    // alpha <= gamma, the large ones first; for functions that depend on the charge also those of alpha, beta and gamma, ta + 2 tb + 4 tc (-1: all)
    std::vector<std::array<int, 3>> tasks;
    for( int ga= shells-1; ga >= 0; ga-- ) {
        for( int al= ga; al >= 0; al-- ) {
            for( int species= several? 0 : -1; species < ( several? 8 : 0 ); species++ ) {
                const int ta = species & 1, tc = species >> 2;
                if( several && ( ( ta != tc && !charge_exchange ) || al >= (int)filled[ta].size() || ga >= (int)filled[tc].size() ) ) continue;
                tasks.push_back( {{ al, ga, species }} );
            }
        }
    }
    for( int rank= 0; rank < ranks; rank++ ) {
        const SpinOperator spin = { rank, rank > 0 || charge_exchange };
        const std::vector<WavePair> wave_list = wave_pairs( waves, selection, spin );
        int umax= 0;
        for( const WavePair& pair : wave_list ) {
            for( const WavePair::Multipole& m : pair.multipoles ) umax= std::max( umax, m.u );
        }
        RelativeIntegrals integrals( basis, waves, wave_list, spin );
        integrals.calculate( waves, x.x, umax );
        logger::debug() << "[SpectatorDensity] " << ( rank? "spin operator, " : "" ) << terms.size() << " terms, " << nx << " nodes x (" << nfew << " for the pair states), " << waves.kappa.x.size() << " relative momenta, "
                        << waves.waves[0].size()+waves.waves[1].size() << " relative waves, " << integrals.integrals() << " relative integrals (" << integrals.size() << " radial ones), pair states up to " << basis.Emax << " quanta" << std::endl;

        #pragma omp parallel
        {
            RelativeProducts products( basis );
            std::vector<RelativeProducts::Item> items;
            std::vector<double> reduced, projected;
            FourierSums sums( integrals, expansion, split );
            std::vector<std::vector<double>> bras, kets;
            #pragma omp for schedule( dynamic, 1 )
            for( size_t task= 0; task < tasks.size(); task++ ) {
                const int al = tasks[task][0], ga = tasks[task][1], only = tasks[task][2], ja = Shell::shells[al].getTwo_j(), jc = Shell::shells[ga].getTwo_j();
                // the exchange terms: lambda, summed over kappa (the spectator has kappa only in the factor), and the species of alpha, beta and gamma, as far
                // as their weights for the shells beta differ
                struct Coupling {
                    int lambda, kappa;
                    double factor;
                    size_t l; // index in lambdas
                };
                std::vector<const Shells*> lambdas; // the terms
                std::vector<Coupling> couplings;
                for( auto p= position.lower_bound( {{ rank, 0, 0, 0, 0 }} ); p != position.end() && p->first[0] == rank; ++p ) {
                    if( p->first[3] != al || p->first[4] != ga ) continue;
                    if( couplings.empty() || couplings.back().lambda != p->first[1] ) lambdas.push_back( &p->second );
                    couplings.push_back( { p->first[1], p->first[2], p->second.factor, lambdas.size()-1 } );
                }
                std::vector<std::vector<double>> weights;
                std::array<int, 8> weights_of = {}; // [ta + 2 tb + 4 tc]; tc != ta is the exchange of the charges
                for( int species= 0; species < 8; species++ ) {
                    const int ta = species & 1, tb = species >> 1 & 1, tc = species >> 2;
                    if( ( tc != ta && !charge_exchange ) || ( several && species != only ) ) continue;
                    std::vector<double> w( shells, 0. );
                    for( int be= 0; be < shells; be++ ) {
                        if( al < (int)filled[ta].size() && ga < (int)filled[tc].size() && be < (int)filled[tb].size() ) w[be]= weight( filled, {{ {{ ta, al }}, {{ tb, be }}, {{ tc, ga }} }} );
                    }
                    weights_of[species]= std::find( weights.begin(), weights.end(), w )-weights.begin();
                    if( weights_of[species] == (int)weights.size() ) weights.push_back( w );
                }
                // shells beta with the same weights everywhere (all closed ones of both species, mostly) are added before anything else is done with them
                std::vector<std::vector<int>> groups;
                std::map<std::vector<double>, size_t> known_groups;
                const bool direct = al == ga && rank == 0 && ( !several || ( only & 1 ) == only >> 2 );
                const auto direct_weight = [&]( int ta, int tb, int be, int t3, int sp ) { return weight( filled, {{ {{ ta, al }}, {{ tb, be }}, {{ t3, sp }} }} ); };
                int Etot= 0; // largest energy of bra and ket together
                for( int be= 0; be < shells; be++ ) {
                    std::vector<double> all;
                    for( const std::vector<double>& w : weights ) all.push_back( w[be] );
                    for( int species= 0; direct && species < 8; species++ ) {
                        const int ta = species & 1, tb = species >> 1 & 1, t3 = species >> 2;
                        if( several && ta+2*tb != ( only & 3 ) ) continue;
                        const bool occupied = al < (int)filled[ta].size() && be < (int)filled[tb].size();
                        for( size_t sp= 0; sp < filled[t3].size(); sp++ ) all.push_back( occupied? direct_weight( ta, tb, be, t3, sp ) : 0. );
                    }
                    if( std::all_of( all.begin(), all.end(), []( double w ) { return w == 0.; } ) ) continue;
                    const auto group = known_groups.insert( { all, groups.size() } );
                    if( group.second ) groups.push_back( {} );
                    groups[group.first->second].push_back( be );
                    Etot= std::max( Etot, basis.highest( pairs.lowest( al, be ) )+basis.highest( pairs.lowest( ga, be ) ) );
                }
                const size_t ngroups = groups.size(), exchange = lambdas.size()*ngroups, rows = exchange+( direct? ngroups : 0 ); // [lambda][group], then the traces for the direct term
                if( rows == 0 ) continue;

                sums.start( Etot, rows );
                std::vector<double> factors( lambdas.size()+( direct? 1 : 0 ) );
                const size_t n = integrals.reduced_size();
                for( size_t g= 0; g < ngroups; g++ ) {
                    size_t number= 0;
                    for( const int be : groups[g] ) number+= Shell::shells[be].getTwo_j()+1;
                    if( bras.size() < number ) {
                        bras.resize( number );
                        kets.resize( number );
                    }
                    for( int q= -rank; q <= rank; q++ ) { // the spin operator changes m to m-q
                        projected.assign( nfew*factors.size()*n, 0. ); // [few x][factor][reduced element]
                        for( int two_m= 1; two_m <= ja; two_m+= 2 ) {
                            if( std::abs( two_m-2*q ) > jc ) continue;
                            std::fill( factors.begin(), factors.end(), 0. );
                            for( const Coupling& c : couplings ) { // 2: (m, q) and (-m, -q)
                                const double coupled = rank == 0? 1. : clebsch( c.lambda, 0, 1, q, c.kappa, q );
                                factors[c.l]+= 2.*c.factor*coupled*sign( (ja-two_m)/2 )*threej::local().get( ja, 2*c.kappa, jc, -two_m, 2*q, two_m-2*q );
                            }
                            if( direct ) factors.back()= 2.;
                            const int two_mc = two_m-2*q, ta = several? only & 1 : 0, tb = several? only >> 1 & 1 : 0, tc = several? only >> 2 : 0;
                            items.clear();
                            for( const int be : groups[g] ) {
                                for( int b= pairs.first[be]; b < pairs.first[be+1]; b++ ) {
                                    const size_t next = items.size();
                                    const Basis::Layout* bra = pairs.get( ta, tb, al, be, two_m, pairs.two_m[b], bras[next] );
                                    items.push_back( { &bras[next], &kets[next], bra, pairs.get( tc, tb, ga, be, two_mc, pairs.two_m[b], kets[next] ) } );
                                }
                            }
                            for( int i= 0; i < nfew; i++ ) {
                                const int limit = Expansion::limit( Etot, i );
                                if( limit < 0 ) break;
                                integrals.project( products, q, items, centre[i], limit, reduced );
                                for( int c= 0; c < RelativeIntegrals::CLASSES; c++ ) {
                                    const size_t begin = integrals.first_reduced[c], end = integrals.reduced_end[c][std::min<size_t>( limit, integrals.reduced_end[c].size()-1 )];
                                    for( size_t l= 0; l < factors.size() && end > begin; l++ ) RelativeProducts::axpy( end-begin, factors[l], reduced.data()+begin, projected.data()+( i*factors.size()+l )*n+begin );
                                }
                            }
                        }
                        for( size_t l= 0; l < factors.size(); l++ ) sums.add( l*ngroups+g, q, projected.data()+l*n, factors.size()*n );
                    }
                }

                sums.sum();

                // adds a row times the factors for the isospins of the two pair states, [T + 2 T']
                std::vector<double> value( nx );
                const auto add = [&]( bool exchanged, size_t row, const Product& product, const SpectatorChannel& channel, const std::array<double, 4>& isospin, double w ) {
                    for( int part= 0; part < parts; part++ ) {
                        const FourierSums::Classes* e = sums.values( row, part );
                        for( size_t ix= 0; ix < nx; ix++ ) {
                            double sum= 0.;
                            for( int c= 0; c < 4; c++ ) sum+= isospin[c]*(e[ix][c]+e[ix][c+4]);
                            value[ix]= w*sum;
                        }
                        for( size_t n= 0; n < product.c.size(); n++ ) {
                            std::vector<double>& target = F[rank][exchanged][( product.first+n )*width+part*CHANNELS+channel.index()];
                            if( target.empty() ) target.assign( nx, 0. );
                            RelativeProducts::axpy( nx, product.c[n], value.data(), target.data() );
                        }
                    }
                };
                const auto add_exchange = [&]( bool exchanged, int species, const SpectatorChannel& channel, const std::array<double, 4>& isospin ) {
                    for( size_t g= 0; g < ngroups; g++ ) {
                        const double w = weights[weights_of[species]][groups[g][0]];
                        if( w == 0. ) continue;
                        for( size_t l= 0; l < lambdas.size(); l++ ) add( exchanged, l*ngroups+g, products3[lambdas[l]->product[( species & 1 )+2*( species >> 2 )]], channel, isospin, w );
                    }
                };
                #pragma omp critical( spectator_density )
                {
                    for( int species= 0; species < 8; species++ ) { // ta (alpha and gamma), tb (beta), t2 (measured nucleon of the correlated pair)
                        const int ta = species & 1, tb = species >> 1 & 1, t2 = species >> 2, t1 = ta+tb-t2;
                        if( ga >= (int)filled[ta].size() || ( ta == tb && t2 != ta ) || ( several && ta+2*tb+4*ta != only ) ) continue;
                        // isospin of the two states and the projector on the charge of nucleon 2
                        const double mixed = t2 == ta? -0.25 : 0.25;
                        const std::array<double, 4> isospin = ta == tb? std::array<double, 4>{{ 0., 0., 0., 1. }} : std::array<double, 4>{{ 0.25, mixed, mixed, 0.25 }};
                        add_exchange( false, ta+2*tb+4*ta, { t1, t2, ta }, isospin );
                        for( size_t g= 0; direct && g < ngroups; g++ ) { // direct term: the spectator is in a shell sp
                            if( groups[g][0] >= (int)filled[tb].size() ) continue;
                            for( int t3= 0; t3 < 2; t3++ ) {
                                Product all = { first_term[0], {} };
                                for( int sp= 0; sp < (int)filled[t3].size(); sp++ ) {
                                    const double w = 0.5*( Shell::shells[sp].getTwo_j()+1. )*direct_weight( ta, tb, groups[g][0], t3, sp );
                                    const std::vector<double>& c = products3[position.at( {{ 0, 0, 0, sp, sp }} ).product[3*t3]].c;
                                    if( w == 0. ) continue;
                                    if( all.c.size() < c.size() ) all.c.resize( c.size(), 0. );
                                    for( size_t n= 0; n < c.size(); n++ ) all.c[n]+= w*c[n];
                                }
                                if( !all.c.empty() ) add( false, exchange+g, all, { t1, t2, t3 }, isospin, 1. );
                            }
                        }
                    }
                    // the exchange of the charges: nucleon 2 changes from tc to ta and nucleon 3 from ta to tc. Bra and ket belong to two different channels
                    for( int species= 0; species < 4 && charge_exchange; species++ ) {
                        const int ta = species & 1, tb = species >> 1, tc = 1-ta;
                        if( al >= (int)filled[ta].size() || ga >= (int)filled[tc].size() || ( several && ta+2*tb+4*tc != only ) ) continue;
                        const std::array<double, 4> isospin = ta == tb? std::array<double, 4>{{ 0., -0.5, 0., 0.5 }} : std::array<double, 4>{{ 0., 0., -0.5, 0.5 }};
                        for( const SpectatorChannel& channel : { SpectatorChannel{ tb, ta, tc }, SpectatorChannel{ tb, tc, ta } } ) add_exchange( true, ta+2*tb+4*tc, channel, isospin );
                    }
                }
            }
        }
    }

    for( size_t m= 0; m < measured.size(); m++ ) {
        const int S = measured[m].S, T = measured[m].T;
        const std::array<double, 2> spin_weight = {{ S < 0? 1. : S? 0.75 : 0.25, S < 0? 0. : S? 0.25 : -0.25 }}; // of rank 0 and 1
        const double exchange_weight = T < 0? 0. : T? 0.25 : -0.25; // 1/2 of the projector, and half of the term for each of the two channels
        Rows sum( terms.size()*width );
        for( int rank= 0; rank < ranks; rank++ ) {
            for( size_t i= 0; i < sum.size(); i++ ) {
                const SpectatorChannel channel = SpectatorChannel::at( i%width%CHANNELS );
                const double diagonal = T < 0? 1. : channel.type() == 2? 0.5 : T;
                for( int exchanged= 0; exchanged < 2; exchanged++ ) {
                    const double w = spin_weight[rank]*( exchanged? exchange_weight : diagonal );
                    if( w == 0. || F[rank][exchanged][i].empty() ) continue;
                    if( sum[i].empty() ) sum[i].assign( nx, 0. );
                    RelativeProducts::axpy( nx, w, F[rank][exchanged][i].data(), sum[i].data() );
                }
            }
        }
        results[m].make_table( terms, sum, x );
    }
    return results;
}

int SpectatorDensity::default_quanta( int A ) { return A <= 60? 8 : 4; }

ShellPairDensity::ShellPairDensity( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& p, double cut, int quanta )
{
    nucleus.check( s );
    const int A = nucleus.getA(), Z = nucleus.getZ();
    const MeanField& field = nucleus.mean_field();
    const bool several = !field.oscillator();
    const double nu = s.nu( A ), root = std::sqrt( nu );
    const Occupation filled = {{ occupation( Z ), occupation( A-Z ) }};

    // the parts, with the mean field: the momentum distribution of one nucleon in each of the two shells
    const double limit = std::max( spectator_range( nu, highest_quanta( filled, field ) ), cut );
    const Nodes above = gauss_legendre( 120, cut, limit+1e-9 );
    struct Single {
        std::vector<double> n; // at the momenta
        double high;
    };
    std::map<std::array<int, 2>, Single> singles; // species, shell
    const auto single = [&]( int t, int shell ) -> const Single& {
        const auto found = singles.insert( {{{ t, shell }}, Single() } );
        Single& x = found.first->second;
        if( found.second ) {
            const MeanField::Expansion c = field.expansion( Species( t ), shell );
            const auto density = [&]( double q ) { return std::pow( momentum_function( c, Shell::shells[shell].getL(), nu, q ), 2 ); };
            for( const double q : p ) x.n.push_back( density( q ) );
            x.high= 0.;
            for( size_t i= 0; i < above.x.size(); i++ ) x.high+= above.w[i]*above.x[i]*above.x[i]*density( above.x[i] );
        }
        return x;
    };
    struct Task {
        ShellPair pair;
        int ta, tb; // charges of the nucleons in the first and in the second shell
        double weight;
        std::array<int, 2> parts; // np: proton, neutron
    };
    std::vector<Task> tasks;
    for( int type= 0; type < 3; type++ ) {
        for( const ShellPair& pair : shell_pairs( A, Z ) ) {
            const double w = type == 0? pair.pp : type == 1? pair.nn : pair.np;
            if( !( w > 0. ) ) continue;
            const double q1 = Shell::shells[pair.i1].getTwo_j()+1., q2 = Shell::shells[pair.i2].getTwo_j()+1.;
            const double number = w*q1*( type < 2 && pair.i1 == pair.i2? q2-1. : q2 );
            Task task = { pair, type == 0? 0 : 1, type == 1? 1 : 0, w, {{ (int)list.size(), type == 2? (int)list.size()+1 : -1 }} };
            for( int channel= type; channel < ( type == 2? 4 : type+1 ); channel++ ) {
                ShellPart part = { channel, pair.i1, pair.i2, number, std::vector<ShellPart::Terms>( p.size(), ShellPart::Terms{} ), {}, {} };
                for( const int first : { 1, 0 } ) { // the nucleon in the first, in the second shell
                    if( ( channel == 2 && first ) || ( channel == 3 && !first ) ) continue;
                    const Single& x = first? single( task.ta, pair.i1 ) : single( task.tb, pair.i2 );
                    for( size_t i= 0; i < p.size(); i++ ) part.n[i].mf+= number*x.n[i];
                    part.norm.mf+= number;
                    part.high.mf+= number*x.high;
                }
                list.push_back( part );
            }
            tasks.push_back( task );
        }
    }
    if( tasks.empty() || !( s.corr.central || s.corr.tensor || s.corr.spinisospin ) ) return;

    // the correlated part: F(x) of every pair of shells, the same steps as in SpectatorDensity::calculate()
    const int Emax = 2*highest_quanta( filled )+( several? ( quanta < 0? SpectatorDensity::default_quanta( A ) : quanta ) : 0 );
    const double edge = std::sqrt( 2.*Emax+3. ), xmax = (16.+0.5*Emax)/root, pmax = std::max( cut, p.empty()? 0. : *std::max_element( p.begin(), p.end() ) );
    const double kappamax = std::max( 22., std::sqrt( 2. )*pmax+root*(edge+6.) ), Kmax = root*(edge+7.);
    const Basis basis( Emax, several );
    const PairVectors pairs( basis, filled, field, nucleus.getInputdir() );
    Nodes x = gauss_legendre( int( 0.55*xmax*(pmax+8.) )+40, 0., xmax );
    x.x.push_back( 0. ); // the norm
    x.w.push_back( 0. );
    const size_t nx = x.x.size();
    const Waves waves( basis, s, nu, gauss_legendre( int( 0.55*kappamax*xmax/std::sqrt( 2. ) )+60, 0., kappamax ), gauss_legendre( int( 0.55*Kmax*xmax/std::sqrt( 2. ) )+40, 0., Kmax ) );
    const Expansion expansion( Emax+1, nu, x.x );
    std::vector<CentreMotion> centre;
    for( const double q : expansion.few.nodes ) centre.emplace_back( basis, waves, q );
    const SpinOperator spin = { 0, false };
    const std::vector<WavePair> wave_list = wave_pairs( waves, StateSelection(), spin );
    int umax= 0;
    for( const WavePair& pair : wave_list ) {
        for( const WavePair::Multipole& m : pair.multipoles ) umax= std::max( umax, m.u );
    }
    RelativeIntegrals integrals( basis, waves, wave_list, spin );
    integrals.calculate( waves, x.x, umax );
    logger::debug() << "[ShellPairDensity] " << tasks.size() << " pairs of shells, " << nx << " nodes x, " << integrals.size() << " radial integrals, pair states up to " << Emax << " quanta" << std::endl;

    std::vector<std::vector<double>> j0;
    std::vector<double> transform( p.size()*nx ), above_cut( nx ); // n(p) = 2/pi int x^2 dx j0(px) F(x), and its integral with p^2 dp up to the cut
    for( size_t ip= 0; ip < p.size(); ip++ ) {
        bessel_table( 0, p[ip], x.x, j0 );
        for( size_t ix= 0; ix < nx; ix++ ) transform[ip*nx+ix]= 2./M_PI*x.w[ix]*x.x[ix]*x.x[ix]*j0[0][ix];
    }
    for( size_t ix= 0; ix < nx; ix++ ) above_cut[ix]= ix+1 == nx? 1. : -2./M_PI*x.w[ix]*x.x[ix]*cut*cut*sph_bessel_jl( 1, cut*x.x[ix] );
    #pragma omp parallel
    {
        RelativeProducts products( basis );
        FourierSums sums( integrals, expansion, true );
        std::vector<double> reduced, projected, F( nx );
        std::vector<std::vector<double>> states;
        std::vector<RelativeProducts::Item> items;
        #pragma omp for schedule( dynamic, 1 )
        for( size_t t= 0; t < tasks.size(); t++ ) {
            const Task& task = tasks[t];
            const int i1 = task.pair.i1, i2 = task.pair.i2, ta = several? task.ta : 0, tb = several? task.tb : 0;
            items.clear();
            states.resize( size_t( pairs.first[i1+1]-pairs.first[i1] )*( pairs.first[i2+1]-pairs.first[i2] ) );
            for( int a= pairs.first[i1]; a < pairs.first[i1+1]; a++ ) {
                if( pairs.two_m[a] < 0 ) continue; // (-m, -m') gives the same as (m, m')
                for( int b= pairs.first[i2]; b < pairs.first[i2+1]; b++ ) {
                    std::vector<double>& v = states[items.size()];
                    const Basis::Layout* layout = pairs.get( ta, tb, i1, i2, pairs.two_m[a], pairs.two_m[b], v );
                    items.push_back( { &v, &v, layout, layout } );
                }
            }
            const size_t n = integrals.reduced_size();
            const int Etot = 2*basis.highest( pairs.lowest( i1, i2 ) );
            projected.clear();
            for( size_t i= 0; i < centre.size(); i++ ) {
                integrals.project( products, 0, items, centre[i], Expansion::limit( Etot, i ), reduced );
                projected.insert( projected.end(), reduced.begin(), reduced.end() );
            }
            sums.start( Etot, 1 );
            sums.add( 0, 0, projected.data(), n );
            sums.sum();
            for( int k= 0; k < 2; k++ ) {
                if( task.parts[k] < 0 ) continue;
                // the projector on the charge of nucleon 2 (np: first the proton, then the neutron, which is in the first shell); 2 for the projections, 2 for the two nucleons
                const double mixed = k == 0? 0.25 : -0.25;
                const std::array<double, 4> isospin = ta == tb && task.parts[1] < 0? std::array<double, 4>{{ 0., 0., 0., 1. }} : std::array<double, 4>{{ 0.25, mixed, mixed, 0.25 }};
                ShellPart& part = list[task.parts[k]];
                for( int term= 0; term < ShellPart::TERMS; term++ ) {
                    const FourierSums::Classes* e = sums.values( 0, term );
                    for( size_t ix= 0; ix < nx; ix++ ) {
                        F[ix]= 0.;
                        for( int c= 0; c < 4; c++ ) F[ix]+= 4.*task.weight*isospin[c]*( e[ix][c]+e[ix][c+4] );
                    }
                    for( size_t ip= 0; ip < p.size(); ip++ ) part.n[ip].terms[term]= std::inner_product( F.begin(), F.end(), transform.begin()+ip*nx, 0. );
                    part.norm.terms[term]= F[nx-1];
                    part.high.terms[term]= std::inner_product( F.begin(), F.end(), above_cut.begin(), 0. );
                }
            }
        }
    }
}

void SpectatorDensity::make_table( const std::vector<Term>& all, const std::vector<std::vector<double>>& F, const Nodes& x )
{
    const size_t nx = x.x.size(), width = ( split? TERMS : 1 )*CHANNELS;
    // only what does not vanish
    const auto used = [&]( size_t i ) { return !F[i].empty() && std::any_of( F[i].begin(), F[i].end(), []( double value ) { return std::fabs( value ) > 1e-15; } ); };
    std::vector<bool> used_part( width, false );
    std::vector<size_t> index; // of terms in all
    for( size_t t= 0; t < all.size(); t++ ) {
        bool any = false;
        for( size_t part= 0; part < width; part++ ) {
            if( used( t*width+part ) ) used_part[part]= any= true;
        }
        if( !any ) continue;
        terms.push_back( all[t] );
        index.push_back( t );
    }
    for( size_t part= 0; part < width; part++ ) if( used_part[part] ) parts.push_back( part );
    if( terms.empty() ) return;
    nodes= x.x;
    fourier.assign( width*nx, 0. );
    lambda_max= terms.back().lambda;
    std::vector<int> nmax( lambda_max+1, 0 );
    for( const Term& t : terms ) nmax[t.lambda]= std::max( nmax[t.lambda], t.n );

    // n2(k): the Fourier transform of the function of p3 is again an oscillator function, O(x) = sqrt(pi/2) (-1)^n R_n,lambda(x) with nu/2; at x = 0 it is the integral over p3
    #pragma omp parallel
    {
        std::vector<std::vector<double>> R( lambda_max+1 );
        #pragma omp for schedule( static )
        for( size_t ix= 0; ix < nx; ix++ ) {
            const double weight = 32./M_PI*x.w[ix]*x.x[ix]*x.x[ix];
            for( int lambda= 0; lambda <= lambda_max; lambda++ ) {
                R[lambda].resize( nmax[lambda]+1 );
                oscillator( nmax[lambda], lambda, x.x[ix], 0.5*nu, R[lambda].data() );
            }
            for( size_t t= 0; t < terms.size(); t++ ) {
                const double O = std::sqrt( 0.5*M_PI )*sign( terms[t].n )*R[terms[t].lambda][terms[t].n];
                for( const int part : parts ) {
                    const std::vector<double>& f = F[index[t]*width+part];
                    if( f.empty() ) continue;
                    fourier[part*nx+ix]+= weight*O*f[ix];
                    if( ix == nx-1 && terms[t].lambda == 0 ) norms[part%CHANNELS]+= 2.*O*f[ix];
                }
            }
        }
    }
    if( step <= 0. ) return;

    // F(p2) = 2/pi int x^2 dx j_lambda(p2 x) F(x)
    const size_t points = size_t( std::ceil( pmax/step ) )+STENCIL, columns = terms.size()*parts.size();
    table.assign( points*columns, 0. );
    #pragma omp parallel
    {
        std::vector<std::vector<double>> j;
        #pragma omp for schedule( dynamic, 4 )
        for( size_t ip= 0; ip < points; ip++ ) {
            bessel_table( lambda_max, ip*step, x.x, j );
            for( std::vector<double>& values : j ) {
                for( size_t ix= 0; ix < nx; ix++ ) values[ix]*= 2./M_PI*x.w[ix]*x.x[ix]*x.x[ix];
            }
            double* value = table.data()+ip*columns;
            for( size_t t= 0; t < terms.size(); t++ ) {
                for( const int part : parts ) {
                    const std::vector<double>& f = F[index[t]*width+part];
                    if( !f.empty() ) *value= dot3( j[terms[t].lambda], f.data() );
                    value++;
                }
            }
        }
    }
}

SpectatorDensity::Channels SpectatorDensity::density( double p2, double p3, double cos23, TermChannels* separate ) const
{
    Channels sum = {};
    if( separate ) *separate= TermChannels{};
    if( step <= 0. ) {
        throw Error( "SpectatorDensity: calculated for relative() only (Accuracy::relative_only)" );
    }
    if( p2 > pmax*(1.+1e-12) || p3 > pmax*(1.+1e-12) ) {
        throw Error( "SpectatorDensity: nucleon momentum "+std::to_string( std::max( p2, p3 ) )+" fm^-1 is larger than pmax = "+std::to_string( pmax ) );
    }
    if( terms.empty() || p3 > range3 ) {
        return sum;
    }
    // the functions of p3 and of the angle
    std::vector<double> legendre( lambda_max+1 ), R( terms.back().n+terms.size()+1 ), factor( terms.size() );
    gsl_sf_legendre_Pl_array( lambda_max, std::max( -1., std::min( 1., cos23 ) ), legendre.data() );
    for( size_t t= 0; t < terms.size(); ) {
        size_t end= t; // of the terms with this lambda, n ascending
        while( end < terms.size() && terms[end].lambda == terms[t].lambda ) end++;
        const int nmax = terms[end-1].n;
        if( (int)R.size() <= nmax ) R.resize( nmax+1 );
        oscillator( nmax, terms[t].lambda, p3, 2./nu, R.data() );
        for( ; t < end; t++ ) factor[t]= legendre[terms[t].lambda]*R[terms[t].n];
    }

    // Lagrange interpolation in the table, exact at its points
    const double t = p2/step;
    const int first = std::max( 0, int( t )-STENCIL/2+1 );
    const size_t width = parts.size();
    std::array<double, TERMS*CHANNELS> values = {};
    for( int i= 0; i < STENCIL; i++ ) {
        double c= 1.;
        for( int j= 0; j < STENCIL; j++ ) if( j != i ) c*= (t-first-j)/(i-j);
        const double* row = table.data()+( first+i )*terms.size()*width;
        for( size_t n= 0; n < terms.size(); n++ ) RelativeProducts::axpy( width, c*factor[n], row+n*width, values.data() );
    }
    for( size_t i= 0; i < width; i++ ) {
        sum[parts[i]%CHANNELS]+= values[i];
        if( separate ) (*separate)[parts[i]/CHANNELS][parts[i]%CHANNELS]= values[i];
    }
    return sum;
}

double SpectatorDensity::at_angle( PairDensity::Type type, double k, double P, double costheta ) const
{
    const std::array<double, 3> n = by_type( channels_at_angle( k, P, costheta ) );
    return type == PairDensity::ALL? n[0]+n[1]+n[2] : n[type-PairDensity::PP];
}

/// Direction of (p2-p3)/2 for a channel: 1 neutron minus proton, -1 proton minus neutron, 0 like nucleons
static int orientation( int channel )
{
    const SpectatorChannel c = SpectatorChannel::at( channel );
    return c.measured-c.spectator;
}

SpectatorDensity::Channels SpectatorDensity::channels_at_angle( double k, double P, double costheta, bool odd ) const
{
    Channels sum = {};
    for( const int sign : { 1, -1 } ) {
        const double u = sign*costheta; // of (p2-p3)/2 and P
        const double p2 = std::sqrt( std::max( 0., P*P/4+k*k+k*P*u ) ), p3 = std::sqrt( std::max( 0., P*P/4+k*k-k*P*u ) );
        const Channels n = density( p2, p3, p2*p3 > 0.? (P*P/4-k*k)/(p2*p3) : 0. );
        for( int c= 0; c < CHANNELS; c++ ) sum[c]+= ( odd && orientation( c ) != 0? orientation( c ) == sign? 1. : 0. : 0.5 )*n[c];
    }
    return sum;
}

std::vector<std::array<double, 3>> SpectatorDensity::multipoles( double k, double P, int Kmax ) const
{
    std::vector<std::array<double, 3>> result;
    for( const Channels& values : channel_multipoles( k, P, Kmax ) ) result.push_back( by_type( values ) );
    return result;
}

std::vector<SpectatorDensity::Channels> SpectatorDensity::channel_multipoles( double k, double P, int Kmax, TermChannels* separate, bool odd ) const
{
    if( separate && !split ) {
        throw Error( "SpectatorDensity: the terms per correlation function were not calculated" );
    }
    if( separate ) *separate= TermChannels{};
    TermChannels at_point;
    const auto add = []( double w, const Channels& from, Channels& to ) { for( int c= 0; c < CHANNELS; c++ ) to[c]+= w*from[c]; };
    const int step = odd? 1 : 2;
    if( Kmax < 0 || Kmax%step ) {
        throw Error( "SpectatorDensity: Kmax must not be negative, and even without the odd multipoles" );
    }
    std::vector<Channels> result( Kmax/step+1, Channels{} );
    const double low = std::fabs( P/2-k ), high = std::min( P/2+k, range3 );
    if( k*P < 1e-12 ) { // no dependence on the angle
        add( 2., density( low, low, P/2 > k? 1. : -1., separate? &at_point : nullptr ), result[0] );
        for( int t= 0; t < TERMS && separate; t++ ) add( 2., at_point[t], (*separate)[t] );
        return result;
    }
    if( low >= high ) {
        return result;
    }
    // integral over p3 instead of the angle, k P dcos(theta) = -2 p3 dp3: the spectator functions limit p3, so narrow peaks in the angle are no problem
    static const Nodes unit = gauss_legendre( 40, 0., 1. );
    std::vector<double> legendre( Kmax+1 );
    for( size_t i= 0; i < unit.x.size(); i++ ) {
        const double p3 = low+(high-low)*unit.x[i], u = std::max( -1., std::min( 1., (P*P/4+k*k-p3*p3)/(k*P) ) ), p2 = std::sqrt( std::max( 0., P*P/4+k*k+k*P*u ) );
        const Channels n = density( p2, p3, p2*p3 > 0.? (P*P/4-k*k)/(p2*p3) : 0., separate? &at_point : nullptr );
        gsl_sf_legendre_Pl_array( Kmax, u, legendre.data() );
        for( int K= 0; K <= Kmax; K+= step ) {
            const double w = (2.*K+1.)*legendre[K]*(high-low)*unit.w[i]*2.*p3/(k*P);
            for( int c= 0; c < CHANNELS; c++ ) result[K/step][c]+= w*( K & 1? orientation( c ) : 1 )*n[c];
            for( int t= 0; t < TERMS && separate && K == 0; t++ ) add( w, at_point[t], (*separate)[t] );
        }
    }
    return result;
}

SpectatorDensity::Channels SpectatorDensity::relative( double k, TermChannels* separate ) const
{
    if( separate && !split ) {
        throw Error( "SpectatorDensity: the terms per correlation function were not calculated" );
    }
    if( 2.*k > pmax*(1.+1e-12) ) {
        throw Error( "SpectatorDensity: relative momentum "+std::to_string( k )+" fm^-1 is larger than pmax/2 = "+std::to_string( pmax/2. ) );
    }
    Channels sum = {};
    if( separate ) *separate= TermChannels{};
    if( fourier.empty() ) {
        return sum;
    }
    // for fixed k the integral over P is one over p3, with p2 = p3+2k; it is in fourier, only the direction of x is left
    const size_t nx = nodes.size();
    std::vector<double> j( nx );
    for( size_t ix= 0; ix < nx; ix++ ) j[ix]= sph_bessel_jl( 0, 2.*k*nodes[ix] );
    for( size_t part= 0; part < fourier.size()/nx; part++ ) {
        const double value = dot3( j, fourier.data()+part*nx );
        sum[part%CHANNELS]+= value;
        if( separate ) (*separate)[part/CHANNELS][part%CHANNELS]= value;
    }
    return sum;
}

double SpectatorDensity::norm( PairDensity::Type type ) const
{
    const std::array<double, 3> n = by_type( channel_norms() );
    return type == PairDensity::ALL? n[0]+n[1]+n[2] : n[type-PairDensity::PP];
}

SpectatorGrid::SpectatorGrid( const SpectatorDensity& density, const std::vector<double>& k, const std::vector<double>& P, int Kmax, const std::vector<double>& angles, bool terms, bool odd )
    : step( odd? 1 : 2 ), momenta( k.size() ), multipoles( Kmax/step+1 ), quantities( multipoles+angles.size() ), values( P.size()*k.size()*quantities )
{
    if( terms ) separate.resize( P.size()*k.size() );
    if( values.empty() ) return;
    // errors are thrown here, not in the parallel region
    density.channels_at_angle( k.back(), P.back(), 1. );
    density.channel_multipoles( k.back(), P.back(), Kmax, terms? &separate[0] : nullptr, odd );
    #pragma omp parallel for schedule( dynamic, 16 )
    for( size_t i= 0; i < P.size()*k.size(); i++ ) {
        const double p = P[i/momenta], q = k[i%momenta];
        const std::vector<SpectatorDensity::Channels> all = density.channel_multipoles( q, p, Kmax, terms? &separate[i] : nullptr, odd );
        SpectatorDensity::Channels* value = std::copy( all.begin(), all.end(), &values[i*quantities] );
        for( const double angle : angles ) *value++= density.channels_at_angle( q, p, std::cos( angle*M_PI/180. ), odd );
    }
}

}
