#include "spectator_density.h"
#include "lca_error.h"
#include "correlation_functions.h"
#include "log.h"
#include "projected_links.h"
#include "shell.h"
#include "sphbessel.h"
#include "tensor_me.h"
#include "threej.h"
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_sf_legendre.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <string>

namespace lca {

namespace {

const int CORRELATION_TERMS = SpectatorDensity::TERMS;
const int STENCIL = 8; ///< points of the Lagrange interpolation in the table of F(p2)

struct Nodes {
    std::vector<double> x, w;
};

Nodes gauss_legendre( int n, double a, double b )
{
    Nodes r = { std::vector<double>( n ), std::vector<double>( n ) };
    gsl_integration_glfixed_table* table = gsl_integration_glfixed_table_alloc( n );
    for( int i= 0; i < n; i++ ) {
        gsl_integration_glfixed_point( a, b, i, &r.x[i], &r.w[i], table );
    }
    gsl_integration_glfixed_table_free( table );
    return r;
}

double sign( int power ) { return power & 1? -1. : 1.; }

double dot3( const std::vector<double>& a, const double* b )
{
    double sum= 0.;
    #pragma omp simd reduction( + : sum )
    for( size_t i= 0; i < a.size(); i++ ) sum+= a[i]*b[i];
    return sum;
}

/// table[l][i] = j_l(q x_i) for l = 0 ... lmax
void bessel_table( int lmax, double q, const std::vector<double>& x, std::vector<std::vector<double>>& table )
{
    table.resize( lmax+1 );
    for( std::vector<double>& t : table ) t.resize( x.size() );
    std::vector<double> all( lmax+1 );
    for( size_t i= 0; i < x.size(); i++ ) {
        if( lmax <= 12 ) {
            for( int l= 0; l <= lmax; l++ ) table[l][i]= sph_bessel_jl( l, q*x[i] );
        } else {
            gsl_sf_bessel_jl_steed_array( lmax, q*x[i], all.data() );
            for( int l= 0; l <= lmax; l++ ) table[l][i]= all[l];
        }
    }
}

/// <l||C_K||lp>
double reduced( int l, int K, int lp )
{
    return sign( l )*std::sqrt( (2.*l+1.)*(2.*lp+1.) )*threej::local().get( 2*l, 2*K, 2*lp, 0, 0, 0 );
}

/// <(l s)j||C_K||(lp s)jp>
double reduced_spin( int l, int two_s, int two_j, int K, int lp, int two_jp )
{
    return sign( (2*l+two_s+two_jp)/2+K )*std::sqrt( (two_j+1.)*(two_jp+1.) )*gsl_sf_coupling_6j( 2*l, two_j, two_s, two_jp, 2*lp, 2*K )*reduced( l, K, lp );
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
 * The basis |n (l S)j mj; N L ML> of the correlated pair. The relative states are sorted by the energy e = 2n+l, separately for every (S, mj) (states with j >= |mj|),
 * the c.m. states by N, L for every energy and |ML|. T follows from S and e: l+S+T is odd.
 */
struct Basis {
    struct Relative {
        int n, l, S, j, T, e;
    };
    struct Centre {
        int N, L;
    };
    /// All states with one (S, mj) and relative energy e in a pair state of energy E: a matrix [c.m.][relative] that starts at offset
    struct Block {
        int S, mj, e, ML, rows, columns;
        size_t offset;
    };
    struct Layout {
        std::vector<Block> blocks;
        size_t size = 0;
    };

    explicit Basis( int Emax ) : Emax( Emax ), jmax( Emax+1 )
    {
        for( int S= 0; S <= 1; S++ ) {
            relative[S].resize( 2*jmax+1 );
            start[S].resize( 2*jmax+1 );
            for( int mj= -jmax; mj <= jmax; mj++ ) {
                std::vector<Relative>& list = relative[S][mj+jmax];
                for( int e= 0; e <= Emax; e++ ) {
                    start[S][mj+jmax].push_back( list.size() );
                    for( int l= e & 1; l <= e; l+= 2 ) {
                        for( int j= std::max( std::abs( l-S ), std::abs( mj ) ); j <= l+S; j++ ) {
                            list.push_back( { (e-l)/2, l, S, j, (l+S+1)%2, e } );
                        }
                    }
                }
                start[S][mj+jmax].push_back( list.size() );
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
                for( int S= 0; S <= 1; S++ ) {
                    for( int mj= -jmax; mj <= jmax; mj++ ) {
                        for( int e= 0; e <= E; e++ ) {
                            const int rows = start[S][mj+jmax][e+1]-start[S][mj+jmax][e], ML = M-mj;
                            const int columns = std::abs( ML ) <= E-e? centre[E-e][std::abs( ML )].size() : 0;
                            if( rows*columns == 0 ) continue;
                            layout.blocks.push_back( { S, mj, e, ML, rows, columns, layout.size } );
                            layout.size+= rows*columns;
                        }
                    }
                }
            }
        }
    }
    const Layout& layout( int E, int M ) const { return layouts[size_t( E )*(2*jmax+1)+M+jmax]; }

    int Emax, jmax;
    std::array<std::vector<std::vector<Relative>>, 2> relative; ///< [S][mj+jmax]
    std::array<std::vector<std::vector<int>>, 2> start; ///< [S][mj+jmax][e]: first state with energy e
    std::vector<std::vector<std::vector<Centre>>> centre; ///< [e][|ML|]
    std::vector<Layout> layouts;
};

/**
 * The pair states (|alpha m, beta m_beta> - |beta m_beta, alpha m>)/sqrt(2) in the basis, without isospin, for m > 0 (the matrix elements for -m follow by reflection).
 */
struct PairVectors {
    PairVectors( const Basis& basis, int shells, const std::string& mosh ) : first( shells+1, 0 )
    {
        for( int i= 0; i < shells; i++ ) {
            const int two_j = Shell::shells[i].getTwo_j();
            for( int m= -two_j; m <= two_j; m+= 2 ) two_m.push_back( m );
            first[i+1]= two_m.size();
        }
        vectors.resize( two_m.size()*two_m.size() );
        std::vector<EnergyShell> energies;
        std::vector<std::map<std::array<int, 6>, size_t>> position; // [E]: offset of J = |j-L| in the overlaps
        for( int E= 0; E <= basis.Emax; E++ ) {
            energies.push_back( EnergyShell( E ) );
            position.push_back( {} );
            for( size_t i= 0; i < energies[E].states.size(); i++ ) {
                const ProjectedLinks::State& s = energies[E].states[i];
                position[E][{{ s.n, s.l, s.S, s.j, s.N, s.L }}]= energies[E].offset[i];
            }
        }
        #pragma omp parallel for collapse( 2 ) schedule( dynamic, 1 )
        for( int al= 0; al < shells; al++ ) {
            for( int be= 0; be < shells; be++ ) {
                const int E = quanta( al )+quanta( be ), ja = Shell::shells[al].getTwo_j(), jb = Shell::shells[be].getTwo_j();
                const std::vector<double> R = pair_overlaps( energies[E], Shell::shells[al], Shell::shells[be], mosh );
                for( int a= first[al]; a < first[al+1]; a++ ) {
                    if( two_m[a] < 0 ) continue;
                    for( int b= first[be]; b < first[be+1]; b++ ) {
                        const int M = (two_m[a]+two_m[b])/2;
                        const Basis::Layout& layout = basis.layout( E, M );
                        std::vector<double>& v = vectors[index( a, b )];
                        v.resize( layout.size );
                        for( const Basis::Block& B : layout.blocks ) {
                            const Basis::Relative* rows = basis.relative[B.S][B.mj+basis.jmax].data()+basis.start[B.S][B.mj+basis.jmax][B.e];
                            const std::vector<Basis::Centre>& columns = basis.centre[E-B.e][std::abs( B.ML )];
                            for( int r= 0; r < B.rows; r++ ) {
                                for( int c= 0; c < B.columns; c++ ) {
                                    const int j = rows[r].j, L = columns[c].L, Jlow = std::abs( j-L );
                                    const size_t offset = position[E].at( {{ rows[r].n, rows[r].l, B.S, j, columns[c].N, L }} );
                                    double sum= 0.;
                                    for( int J= std::max( std::max( Jlow, std::abs( ja-jb )/2 ), std::abs( M ) ); J <= std::min( j+L, (ja+jb)/2 ); J++ ) {
                                        sum+= clebsch_doubled( ja, two_m[a], jb, two_m[b], 2*J, 2*M )*clebsch( j, B.mj, L, B.ML, J, M )*R[offset+J-Jlow];
                                    }
                                    v[B.offset+c*B.rows+r]= sum;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    size_t index( int a, int b ) const { return size_t( a )*two_m.size()+b; }

    std::vector<int> two_m; ///< 2m of every single-particle state
    std::vector<int> first; ///< first state of every shell
    std::vector<std::vector<double>> vectors; ///< [index(alpha m, beta m_beta)]
};

/// The relative wave functions in every partial wave after the correlation operator, and the c.m. ones, at the nodes of the momentum integrals
class Waves
{
public:
    Waves( const Basis& basis, const options::Settings& s, double nu, const StateSelection& selection, const Nodes& kappa, const Nodes& K ) : kappa( kappa ), K( K ), umax( 0 )
    {
        const WavefunctionP wf( s.central, nu );
        for( int S= 0; S <= 1; S++ ) {
            const std::vector<Basis::Relative>& states = basis.relative[S][basis.jmax]; // mj = 0: all of them
            for( size_t i= 0; i < states.size(); i++ ) {
                const int l = states[i].l;
                for( int lp= l < 2? l : l-2; lp <= l+2; lp+= 2 ) {
                    double tensor= 0.;
                    if( !s.corr.tensor || !tensor_me( lp, l, S, states[i].j, states[i].T, tensor ) ) tensor= 0.;
                    if( lp == l || tensor != 0. ) waves[S].push_back( { states[i], lp, tensor, {}, {}, {} } );
                }
            }
            #pragma omp parallel for schedule( dynamic, 4 )
            for( size_t w= 0; w < waves[S].size(); w++ ) {
                Wave& W = waves[S][w];
                const Basis::Relative& a = W.state;
                const bool same = W.lp == a.l;
                for( size_t i= 0; i < kappa.x.size(); i++ ) {
                    const double p = kappa.x[i], root = p*std::sqrt( kappa.w[i] );
                    const double bare = same? wf.bare.get( a.n, a.l, W.lp, p ) : 0.;
                    W.bare.push_back( bare*root );
                    for( std::vector<double>& c : W.correlated ) c.push_back( 0. );
                    if( same && s.corr.central ) W.correlated[0].back()= root*wf.central.get( a.n, a.l, W.lp, p );
                    if( W.tensor != 0. ) W.correlated[1].back()= root*W.tensor*wf.tensor.get( a.n, a.l, W.lp, p );
                    if( same && s.corr.spinisospin ) W.correlated[2].back()= root*(4*S-3)*(4*a.T-3)*wf.spinisospin.get( a.n, a.l, W.lp, p );
                    W.full.push_back( W.bare.back()+W.correlated[0].back()+W.correlated[1].back()+W.correlated[2].back() );
                }
                for( std::vector<double>& c : W.correlated ) {
                    if( std::all_of( c.begin(), c.end(), []( double x ) { return x == 0.; } ) ) c.clear();
                }
            }
            for( size_t a= 0; a < waves[S].size(); a++ ) {
                for( size_t b= a; b < waves[S].size(); b++ ) {
                    const Wave &A = waves[S][a], &B = waves[S][b];
                    const double selected = selection.weight( A.state, B.state );
                    if( selected == 0. ) continue;
                    Pair pair = { a, b, {} };
                    for( int u= std::abs( A.lp-B.lp ); u <= std::min( A.lp+B.lp, A.state.j+B.state.j ); u+= 2 ) {
                        const double c = selected*reduced_spin( A.lp, 2*S, 2*A.state.j, u, B.lp, 2*B.state.j )*(2.*u+1.)*sign( (A.lp-B.lp-u)/2 );
                        if( c != 0. ) {
                            pair.u.push_back( { u, c } );
                            umax= std::max( umax, u );
                        }
                    }
                    if( !pair.u.empty() ) pairs[S].push_back( std::move( pair ) );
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

    struct Wave {
        Basis::Relative state;
        int lp; ///< orbital angular momentum after the correlation operator
        double tensor; ///< matrix element of the tensor operator
        std::vector<double> bare, full; ///< without and with correlation operator, times p sqrt(weight)
        std::array<std::vector<double>, 3> correlated; ///< the parts of the central, tensor and spin-isospin function in full; empty if zero
    };
    struct Pair {
        size_t a, b; ///< a <= b
        std::vector<std::pair<int, double>> u; ///< multipole and (2u+1) i^(la-lb-u) <a||C_u||b>, times the weight in the selection
    };
    Nodes kappa, K;
    int umax;
    std::array<std::vector<Wave>, 2> waves; ///< [S]
    std::array<std::vector<Pair>, 2> pairs; ///< [S]
    std::vector<std::map<int, std::vector<double>>> centre; ///< [e][L]
};

/**
 * The operator exp(i x p2_z) between pair states, p2 = (K - kappa)/sqrt(2): correlated minus uncorrelated. It is a product of a relative and a c.m. matrix, for
 * every S, mj and ML (conserved, because x is along z). The factors i^l of the wave functions in momentum space are included, everything is real.
 *
 * The relative matrix is either the whole one or, with split, those of the CORRELATION_TERMS. For a sum over matrix elements <bra|operator|ket> the products of the states
 * and the c.m. matrix are added first (transform, add), the relative matrices come last (contract): the terms cost little extra.
 */
class PlaneWave
{
public:
    PlaneWave( const Basis& basis, const Waves& waves, bool split )
        : basis( basis ), waves( waves ), three( threej::local() ), relative( split? CORRELATION_TERMS : 1 ), split( split )
    {
        for( int S= 0; S <= 1; S++ ) {
            for( int mj= -basis.jmax; mj <= basis.jmax; mj++ ) {
                const std::vector<Basis::Relative>& list = basis.relative[S][mj+basis.jmax];
                for( auto& part : relative ) part[S].push_back( std::vector<double>( list.size()*list.size() ) );
                first[S].push_back( pairs );
                pairs+= list.size()*list.size();
                std::map<std::array<int, 3>, int> position;
                for( size_t i= 0; i < list.size(); i++ ) position[{{ list[i].n, list[i].l, list[i].j }}]= i;
                index[S].push_back( {} );
                for( const Waves::Wave& w : waves.waves[S] ) {
                    const auto found = position.find( {{ w.state.n, w.state.l, w.state.j }} );
                    index[S].back().push_back( found == position.end()? -1 : found->second );
                }
            }
        }
        centre.resize( size_t( basis.Emax+1 )*(basis.Emax+1)*(basis.Emax+1) );
    }

    /// Calculates the matrices for one x
    void set( double x )
    {
        const double q = x/std::sqrt( 2. );
        bessel_table( waves.umax, q, waves.kappa.x, j_relative );
        bessel_table( 2*basis.Emax, q, waves.K.x, j_centre );
        std::vector<double> product( waves.kappa.x.size() );
        for( int S= 0; S <= 1; S++ ) {
            for( auto& part : relative ) {
                for( std::vector<double>& m : part[S] ) std::fill( m.begin(), m.end(), 0. );
            }
            for( const Waves::Pair& pair : waves.pairs[S] ) {
                const Waves::Wave &A = waves.waves[S][pair.a], &B = waves.waves[S][pair.b];
                const int ja = A.state.j, jb = B.state.j, jlow = std::min( ja, jb );
                for( size_t part= 0; part < relative.size(); part++ ) {
                    if( split? !term( A, B, part, product ) : !whole( A, B, product ) ) continue;
                    for( const std::pair<int, double>& u : pair.u ) {
                        const double integral = u.second*dot3( product, j_relative[u.first].data() );
                        for( int mj= -jlow; mj <= jlow; mj++ ) {
                            const double value = integral*sign( ja-mj )*three.get( 2*ja, 2*u.first, 2*jb, -2*mj, 0, 2*mj );
                            std::vector<double>& m = relative[part][S][mj+basis.jmax];
                            const size_t n = basis.relative[S][mj+basis.jmax].size(), ia = index[S][mj+basis.jmax][pair.a], ib = index[S][mj+basis.jmax][pair.b];
                            m[ia*n+ib]+= value;
                            if( pair.a != pair.b ) m[ib*n+ia]+= value*sign( A.lp+B.lp ); // transposed: x -> -x
                        }
                    }
                }
            }
        }
        for( int e= 0; e <= basis.Emax; e++ ) {
            for( int f= 0; f <= basis.Emax; f++ ) {
                for( int ML= 0; ML <= std::min( e, f ); ML++ ) {
                    const std::vector<Basis::Centre> &rows = basis.centre[e][ML], &columns = basis.centre[f][ML];
                    std::vector<double>& m = centre[position( e, f, ML )];
                    m.assign( rows.size()*columns.size(), 0. );
                    for( size_t r= 0; r < rows.size(); r++ ) {
                        for( size_t c= 0; c < columns.size(); c++ ) {
                            const int L = rows[r].L, Lp = columns[c].L;
                            const std::vector<double> &a = waves.centre[e].at( L ), &b = waves.centre[f].at( Lp );
                            for( int v= std::abs( L-Lp ); v <= L+Lp; v+= 2 ) {
                                const std::vector<double>& j = j_centre[v];
                                double sum= 0.;
                                #pragma omp simd reduction( + : sum )
                                for( size_t i= 0; i < a.size(); i++ ) sum+= a[i]*b[i]*j[i];
                                m[r*columns.size()+c]+= sum*(2.*v+1.)*sign( (L-Lp+v)/2 )*sign( L-ML )*three.get( 2*L, 2*v, 2*Lp, -2*ML, 0, 2*ML )*reduced( L, v, Lp );
                            }
                        }
                    }
                }
            }
        }
    }

    /// Number of relative matrices
    size_t parts() const { return relative.size(); }
    /// Number of products of a relative bra and a relative ket state with the same S and mj
    size_t size() const { return pairs; }

    /**
     * The c.m. matrix on a pair state, for add().
     * @param ket the state, energy E, projection M
     * @param Ebra energy of the bra
     */
    void transform( const std::vector<double>& ket, int E, int M, int Ebra )
    {
        const Basis::Layout &in = basis.layout( E, M ), &out = basis.layout( Ebra, M );
        transformed.assign( out.blocks.size(), {} );
        half.clear();
        size_t begin= 0;
        for( size_t b= 0; b < out.blocks.size(); b++ ) {
            const Basis::Block& B = out.blocks[b];
            while( begin < in.blocks.size() && ( in.blocks[begin].S < B.S || ( in.blocks[begin].S == B.S && in.blocks[begin].mj < B.mj ) ) ) begin++;
            const std::vector<int>& start = basis.start[B.S][B.mj+basis.jmax];
            size_t end= begin;
            while( end < in.blocks.size() && in.blocks[end].S == B.S && in.blocks[end].mj == B.mj ) end++;
            if( begin == end ) continue;
            Transformed& T = transformed[b];
            T.begin= start[in.blocks[begin].e];
            T.length= start[in.blocks[end-1].e+1]-T.begin;
            T.offset= half.size();
            half.resize( half.size()+size_t( B.columns )*T.length, 0. );
            for( size_t k= begin; k < end; k++ ) {
                const Basis::Block& K = in.blocks[k];
                const std::vector<double>& eps = centre[position( Ebra-B.e, E-K.e, std::abs( B.ML ) )];
                for( int t= 0; t < B.columns; t++ ) {
                    double* target = half.data()+T.offset+size_t( t )*T.length+start[K.e]-T.begin;
                    for( int z= 0; z < K.columns; z++ ) axpy( K.rows, eps[t*K.columns+z], ket.data()+K.offset+size_t( z )*K.rows, target );
                }
            }
        }
    }

    /**
     * Adds bra*(state of transform()), summed over the c.m. states of the bra.
     * @param bra the state, energy Ebra, projection M as in transform()
     * @param sum [in, out] size() numbers
     */
    void add( const std::vector<double>& bra, int Ebra, int M, std::vector<double>& sum ) const
    {
        const Basis::Layout& out = basis.layout( Ebra, M );
        for( size_t b= 0; b < out.blocks.size(); b++ ) {
            const Basis::Block& B = out.blocks[b];
            const Transformed& T = transformed[b];
            if( T.length == 0 ) continue;
            const size_t n = basis.relative[B.S][B.mj+basis.jmax].size();
            double* target = sum.data()+first[B.S][B.mj+basis.jmax]+basis.start[B.S][B.mj+basis.jmax][B.e]*n+T.begin;
            for( int t= 0; t < B.columns; t++ ) {
                const double *from = half.data()+T.offset+size_t( t )*T.length, *factor = bra.data()+B.offset+size_t( t )*B.rows;
                for( int i= 0; i < B.rows; i++ ) axpy( T.length, factor[i], from, target+i*n );
            }
        }
    }

    /**
     * The sum of the matrix elements.
     * @param part relative matrix
     * @param sum the products collected by add()
     * @param Ebra energy of the bras
     * @param E energy of the kets
     * @return the parts with T = T' = 0, T = T' = 1 and T != T'
     */
    std::array<double, 3> contract( size_t part, const std::vector<double>& sum, int Ebra, int E ) const
    {
        std::array<double, 3> result = {{ 0., 0., 0. }};
        for( int S= 0; S <= 1; S++ ) {
            for( size_t mj= 0; mj < relative[part][S].size(); mj++ ) {
                const std::vector<int>& start = basis.start[S][mj];
                const size_t n = basis.relative[S][mj].size();
                for( int e= 0; e <= Ebra; e++ ) {
                    for( int f= 0; f <= E; f++ ) {
                        double value= 0.;
                        for( int i= start[e]; i < start[e+1]; i++ ) {
                            const double *a = sum.data()+first[S][mj]+i*n, *b = relative[part][S][mj].data()+i*n;
                            #pragma omp simd reduction( + : value )
                            for( int h= start[f]; h < start[f+1]; h++ ) value+= a[h]*b[h];
                        }
                        result[(e+f) & 1? 2 : (e+S+1)%2]+= value; // S is the same, so T changes with the parity of l
                    }
                }
            }
        }
        return result;
    }

private:
    size_t position( int e, int f, int ML ) const { return ( size_t( e )*(basis.Emax+1)+f )*(basis.Emax+1)+ML; }
    static void axpy( int n, double a, const double* x, double* y )
    {
        #pragma omp simd
        for( int i= 0; i < n; i++ ) y[i]+= a*x[i];
    }
    /// The product of two waves, correlated minus uncorrelated @return false if it is zero
    static bool whole( const Waves::Wave& A, const Waves::Wave& B, std::vector<double>& product )
    {
        #pragma omp simd
        for( size_t i= 0; i < product.size(); i++ ) product[i]= A.full[i]*B.full[i]-A.bare[i]*B.bare[i];
        return true;
    }
    /// The part of whole() with one correlation function (0-2) or the interference of two (3-5) @return false if it is zero
    static bool term( const Waves::Wave& A, const Waves::Wave& B, size_t part, std::vector<double>& product )
    {
        static const int functions[CORRELATION_TERMS][2] = { { 0, 0 }, { 1, 1 }, { 2, 2 }, { 0, 1 }, { 0, 2 }, { 1, 2 } };
        const std::vector<double> &Af = A.correlated[functions[part][0]], &Ag = A.correlated[functions[part][1]], &Bf = B.correlated[functions[part][0]], &Bg = B.correlated[functions[part][1]];
        std::fill( product.begin(), product.end(), 0. );
        bool found= false;
        const auto add = [&]( const std::vector<double>& a, const std::vector<double>& b ) {
            if( a.empty() || b.empty() ) return;
            found= true;
            #pragma omp simd
            for( size_t i= 0; i < product.size(); i++ ) product[i]+= a[i]*b[i];
        };
        add( Af, Bg );
        if( part < 3 ) {
            add( A.bare, Bf );
            add( Af, B.bare );
        } else {
            add( Ag, Bf );
        }
        return found;
    }

    /// The states of transform() for one block of the bra: relative kets begin ... begin+length-1, [c.m. state of the block][ket] from offset
    struct Transformed {
        int begin = 0, length = 0;
        size_t offset = 0;
    };
    const Basis& basis;
    const Waves& waves;
    threej::Table& three;
    std::vector<std::array<std::vector<std::vector<double>>, 2>> relative; ///< [part][S][mj+jmax]
    bool split;
    std::array<std::vector<size_t>, 2> first; ///< [S][mj+jmax]: position in the sums of add()
    size_t pairs = 0;
    std::vector<Transformed> transformed;
    std::array<std::vector<std::vector<int>>, 2> index; ///< [S][mj+jmax][wave]: position in the matrix, -1 for j < |mj|
    std::vector<std::vector<double>> centre; ///< [position(e, e', |ML|)]
    std::vector<std::vector<double>> j_relative, j_centre;
    std::vector<double> half;
};

const int CHANNELS = SpectatorChannel::COUNT;

/// Largest number of oscillator quanta of the occupied shells
int highest_quanta( const Occupation& filled )
{
    int highest= 0;
    for( size_t i= 0; i < std::max( filled[0].size(), filled[1].size() ); i++ ) highest= std::max( highest, quanta( i ) );
    return highest;
}

/// [fm^-1] the oscillator functions of the spectator vanish above this momentum
double spectator_range( double nu, int highest ) { return std::sqrt( nu )*(std::sqrt( 2.*highest+3. )+6.); }

/// Add the channels of a pair type (index 0 pp, 1 nn, 2 np)
std::array<double, 3> by_type( const SpectatorDensity::Channels& values )
{
    std::array<double, 3> sum = {{ 0., 0., 0. }};
    for( int c= 0; c < CHANNELS; c++ ) sum[SpectatorChannel::at( c ).type()]+= values[c];
    return sum;
}

} // namespace

SpectatorDensity::SpectatorDensity( const NucleusIso& nucleus, const options::Settings& s, double pmax, const Accuracy& accuracy, const StateSelection& selection, bool split )
    : split( split ), nu( s.nu( nucleus.getA() ) ), pmax( pmax ), step( accuracy.step ), range3( 0. ), bare( no_correlation, nu )
{
    const Occupation filled = {{ occupation( nucleus.getZ() ), occupation( nucleus.getA()-nucleus.getZ() ) }};
    const int shells = std::max( filled[0].size(), filled[1].size() );
    const int highest = highest_quanta( filled );
    for( int i= 0; i < shells; i++ ) {
        const std::array<int, 2> nl = {{ Shell::shells[i].getN(), Shell::shells[i].getL() }};
        const auto known = std::find( functions.begin(), functions.end(), nl );
        function.push_back( known-functions.begin() );
        if( known == functions.end() ) functions.push_back( nl );
    }
    const double root = std::sqrt( nu ), edge = std::sqrt( 4.*highest+3. ); // edge: classical limit of the largest momentum of a pair state / root
    range3= spectator_range( nu, highest );
    if( nucleus.getA() < 3 || !( s.corr.central || s.corr.tensor || s.corr.spinisospin ) ) {
        return;
    }

    const Basis basis( 2*highest );
    const PairVectors pairs( basis, shells, nucleus.getInputdir() );
    // rules for x and for the relative and c.m. momentum; the c.m. function limits x, the momentum p2 the relative one
    const double xmax = accuracy.range*(16.+highest)/root;
    const double kappamax = std::max( 22., std::sqrt( 2. )*pmax+root*(edge+6.) ), Kmax = root*(edge+7.);
    const auto count = [&]( double phase, int more ) { return int( accuracy.nodes*(0.55*phase+more) ); }; // a Gauss-Legendre rule needs half the phase and some
    Nodes x = gauss_legendre( count( xmax*(pmax+8.), 40 ), 0., xmax );
    x.x.push_back( 0. ); // the value at x = 0 is the integral over p2
    x.w.push_back( 0. );
    const size_t nx = x.x.size();
    const Waves waves( basis, s, nu, selection, gauss_legendre( count( kappamax*xmax/std::sqrt( 2. ), 60 ), 0., kappamax ), gauss_legendre( count( Kmax*xmax/std::sqrt( 2. ), 40 ), 0., Kmax ) );

    // the terms (lambda, alpha <= gamma), with their positions; the exchange term has the factor <alpha||C_lambda||gamma>
    std::map<std::array<int, 3>, size_t> position;
    std::vector<double> factor;
    for( int al= 0; al < shells; al++ ) {
        for( int ga= al; ga < shells; ga++ ) {
            const int ja = Shell::shells[al].getTwo_j(), jc = Shell::shells[ga].getTwo_j(), la = Shell::shells[al].getL(), lc = Shell::shells[ga].getL();
            for( int lambda= std::abs( ja-jc )/2; lambda <= (ja+jc)/2; lambda++ ) {
                if( (la+lc+lambda) & 1 ) continue;
                // -2 (2 lambda+1) i^(lc-la-lambda) <||C||> * 8 pi^2/(4 pi)^2, and the two orders of alpha and gamma
                factor.push_back( -(2.*lambda+1.)*sign( (lc-la-lambda)/2 )*reduced_spin( la, 1, ja, lambda, lc, jc )*(al == ga? 1. : 2.) );
                position[{{ lambda, al, ga }}]= terms.size();
                terms.push_back( { lambda, al, ga, {}, {} } );
            }
        }
    }
    const int parts = split? TERMS : 1, width = parts*CHANNELS;
    std::vector<double> F( terms.size()*width*nx, 0. ); // [term][part][channel][x]
    logger::debug() << "[SpectatorDensity] " << terms.size() << " terms, " << nx << " nodes x, " << waves.kappa.x.size() << " relative momenta, " << waves.waves[0].size()+waves.waves[1].size()
                    << " relative waves, pair states up to " << basis.Emax << " quanta" << std::endl;

    #pragma omp parallel
    {
        PlaneWave wave( basis, waves, split );
        std::vector<std::vector<double>> products( shells, std::vector<double>( wave.size() ) ); // [alpha]
        #pragma omp for schedule( dynamic, 1 )
        for( size_t ix= 0; ix < nx; ix++ ) {
            wave.set( x.x[ix] );
            for( int be= 0; be < shells; be++ ) {
                for( int ga= 0; ga < shells; ga++ ) {
                    // <alpha m, beta|operator|gamma m, beta>, summed over m_beta: [part][alpha][m > 0][T = T' = 0, T = T' = 1, T != T']
                    const int jc = Shell::shells[ga].getTwo_j(), half = (jc+1)/2, E = quanta( ga )+quanta( be );
                    std::vector<std::array<double, 3>> element( size_t( parts )*(ga+1)*half, {{ 0., 0., 0. }} );
                    for( int c= pairs.first[ga]+half; c < pairs.first[ga+1]; c++ ) { // m > 0
                        const int two_m = pairs.two_m[c];
                        for( int al= 0; al <= ga; al++ ) std::fill( products[al].begin(), products[al].end(), 0. );
                        for( int b= pairs.first[be]; b < pairs.first[be+1]; b++ ) {
                            const int M = (two_m+pairs.two_m[b])/2;
                            int Ebra= -1;
                            for( int al= 0; al <= ga; al++ ) {
                                const int ja = Shell::shells[al].getTwo_j();
                                if( ja < two_m ) continue;
                                if( quanta( al )+quanta( be ) != Ebra ) {
                                    Ebra= quanta( al )+quanta( be );
                                    wave.transform( pairs.vectors[pairs.index( c, b )], E, M, Ebra );
                                }
                                wave.add( pairs.vectors[pairs.index( pairs.first[al]+(ja+two_m)/2, b )], Ebra, M, products[al] );
                            }
                        }
                        for( int al= 0; al <= ga; al++ ) {
                            if( Shell::shells[al].getTwo_j() < two_m ) continue;
                            for( int part= 0; part < parts; part++ ) element[( size_t( part )*(ga+1)+al )*half+(two_m-1)/2]= wave.contract( part, products[al], quanta( al )+quanta( be ), E );
                        }
                    }
                    for( int part= 0; part < parts; part++ )
                    for( int al= 0; al <= ga; al++ ) {
                        const int ja = Shell::shells[al].getTwo_j();
                        for( int species= 0; species < 8; species++ ) { // ta (alpha and gamma), tb (beta), t2 (measured nucleon of the correlated pair)
                            const int ta = species & 1, tb = species >> 1 & 1, t2 = species >> 2, t1 = ta+tb-t2;
                            if( ga >= (int)filled[ta].size() || be >= (int)filled[tb].size() || ( ta == tb && t2 != ta ) ) continue;
                            // isospin of the two states and the projector on the charge of nucleon 2
                            const std::array<double, 3> isospin = ta == tb? std::array<double, 3>{{ 0., 1., 0. }} : std::array<double, 3>{{ 0.25, 0.25, t2 == ta? -0.25 : 0.25 }};
                            std::vector<double> m( std::min( half, (ja+1)/2 ) );
                            double trace= 0.;
                            for( size_t i= 0; i < m.size(); i++ ) {
                                const std::array<double, 3>& e = element[( size_t( part )*(ga+1)+al )*half+i];
                                m[i]= 2.*( isospin[0]*e[0]+isospin[1]*e[1]+isospin[2]*e[2] ); // 2: m and -m
                                trace+= m[i];
                            }
                            const double w = weight( filled, {{ {{ ta, al }}, {{ tb, be }}, {{ ta, ga }} }} );
                            for( int lambda= std::abs( ja-jc )/2; w != 0. && lambda <= (ja+jc)/2; lambda++ ) {
                                const auto found = position.find( {{ lambda, al, ga }} );
                                if( found == position.end() ) continue;
                                double sum= 0.;
                                for( size_t i= 0; i < m.size(); i++ ) {
                                    const int two_m = 2*(int)i+1;
                                    sum+= m[i]*sign( (ja-two_m)/2 )*threej::local().get( ja, 2*lambda, jc, -two_m, 0, two_m );
                                }
                                F[(found->second*width+part*CHANNELS+SpectatorChannel{ t1, t2, ta }.index())*nx+ix]+= w*factor[found->second]*sum;
                            }
                            if( al != ga ) continue;
                            for( int t3= 0; t3 < 2; t3++ ) { // direct term: the spectator is in a shell sp
                                for( int sp= 0; sp < (int)filled[t3].size(); sp++ ) {
                                    const double states = Shell::shells[sp].getTwo_j()+1.;
                                    F[(position.at( {{ 0, sp, sp }} )*width+part*CHANNELS+SpectatorChannel{ t1, t2, t3 }.index())*nx+ix]+= 0.5*states*trace*weight( filled, {{ {{ ta, al }}, {{ tb, be }}, {{ t3, sp }} }} );
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // F(p2) = 2/pi int x^2 dx j_lambda(p2 x) F(x)
    const size_t points = size_t( std::ceil( pmax/step ) )+STENCIL;
    int lambda_max= 0;
    for( const Term& t : terms ) lambda_max= std::max( lambda_max, t.lambda );
    std::vector<char> present( terms.size()*width );
    for( size_t i= 0; i < present.size(); i++ ) {
        Term& t = terms[i/width];
        for( size_t ix= 0; ix < nx; ix++ ) present[i]= present[i] || std::fabs( F[i*nx+ix] ) > 1e-15;
        t.table.resize( width );
        if( t.lambda == 0 && t.alpha == t.gamma ) t.norm[i%width%CHANNELS]+= 2.*F[i*nx+nx-1];
        if( present[i] ) t.table[i%width].resize( points );
    }
    #pragma omp parallel
    {
        std::vector<std::vector<double>> j;
        #pragma omp for schedule( dynamic, 4 )
        for( size_t ip= 0; ip < points; ip++ ) {
            bessel_table( lambda_max, ip*step, x.x, j );
            for( std::vector<double>& values : j ) {
                for( size_t ix= 0; ix < nx; ix++ ) values[ix]*= 2./M_PI*x.w[ix]*x.x[ix]*x.x[ix];
            }
            for( size_t i= 0; i < present.size(); i++ ) {
                if( present[i] ) terms[i/width].table[i%width][ip]= dot3( j[terms[i/width].lambda], F.data()+i*nx );
            }
        }
    }
    terms.erase( std::remove_if( terms.begin(), terms.end(), []( const Term& t ) {
        return std::all_of( t.table.begin(), t.table.end(), []( const std::vector<double>& values ) { return values.empty(); } );
    } ), terms.end() );
}

SpectatorDensity::Channels SpectatorDensity::density( double p2, double p3, double cos23, TermChannels* separate ) const
{
    Channels sum = {};
    if( separate ) *separate= TermChannels{};
    if( p2 > pmax*(1.+1e-12) || p3 > pmax*(1.+1e-12) ) {
        throw Error( "SpectatorDensity: nucleon momentum "+std::to_string( std::max( p2, p3 ) )+" fm^-1 is larger than pmax = "+std::to_string( pmax ) );
    }
    if( terms.empty() || p3 > range3 ) {
        return sum;
    }
    std::vector<double> spectator, legendre( terms.back().lambda+1 );
    int lambda_max= 0;
    for( const Term& t : terms ) lambda_max= std::max( lambda_max, t.lambda );
    legendre.resize( lambda_max+1 );
    gsl_sf_legendre_Pl_array( lambda_max, std::max( -1., std::min( 1., cos23 ) ), legendre.data() );
    for( const std::array<int, 2>& nl : functions ) spectator.push_back( bare.calculate( nl[0], nl[1], nl[1], p3 ) );

    // Lagrange interpolation in the table, exact at its points
    const double t = p2/step;
    const int first = std::max( 0, int( t )-STENCIL/2+1 );
    double c[STENCIL];
    for( int i= 0; i < STENCIL; i++ ) {
        c[i]= 1.;
        for( int j= 0; j < STENCIL; j++ ) if( j != i ) c[i]*= (t-first-j)/(i-j);
    }
    for( const Term& term : terms ) {
        const double angle = legendre[term.lambda]*spectator[function[term.alpha]]*spectator[function[term.gamma]];
        for( size_t i= 0; i < term.table.size(); i++ ) {
            const std::vector<double>& table = term.table[i];
            if( table.empty() ) continue;
            double F= 0.;
            for( int k= 0; k < STENCIL; k++ ) F+= c[k]*table[first+k];
            sum[i%CHANNELS]+= angle*F;
            if( separate ) (*separate)[i/CHANNELS][i%CHANNELS]+= angle*F;
        }
    }
    return sum;
}

double SpectatorDensity::at_angle( PairDensity::Type type, double k, double P, double costheta ) const
{
    const std::array<double, 3> n = by_type( channels_at_angle( k, P, costheta ) );
    return type == PairDensity::ALL? n[0]+n[1]+n[2] : n[type-PairDensity::PP];
}

SpectatorDensity::Channels SpectatorDensity::channels_at_angle( double k, double P, double costheta ) const
{
    Channels sum = {};
    for( const double u : { costheta, -costheta } ) {
        const double p2 = std::sqrt( std::max( 0., P*P/4+k*k+k*P*u ) ), p3 = std::sqrt( std::max( 0., P*P/4+k*k-k*P*u ) );
        const Channels n = density( p2, p3, p2*p3 > 0.? (P*P/4-k*k)/(p2*p3) : 0. );
        for( int c= 0; c < CHANNELS; c++ ) sum[c]+= 0.5*n[c];
    }
    return sum;
}

std::vector<std::array<double, 3>> SpectatorDensity::multipoles( double k, double P, int Kmax ) const
{
    std::vector<std::array<double, 3>> result;
    for( const Channels& values : channel_multipoles( k, P, Kmax ) ) result.push_back( by_type( values ) );
    return result;
}

std::vector<SpectatorDensity::Channels> SpectatorDensity::channel_multipoles( double k, double P, int Kmax ) const
{
    if( Kmax < 0 || (Kmax & 1) ) {
        throw Error( "SpectatorDensity: Kmax must be even and not negative" );
    }
    std::vector<Channels> result( Kmax/2+1, Channels{} );
    const double low = std::fabs( P/2-k ), high = std::min( P/2+k, range3 );
    if( k*P < 1e-12 ) { // no dependence on the angle
        const Channels n = density( low, low, P/2 > k? 1. : -1. );
        for( int c= 0; c < CHANNELS; c++ ) result[0][c]= 2.*n[c];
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
        const Channels n = density( p2, p3, p2*p3 > 0.? (P*P/4-k*k)/(p2*p3) : 0. );
        gsl_sf_legendre_Pl_array( Kmax, u, legendre.data() );
        for( int K= 0; K <= Kmax; K+= 2 ) {
            const double w = (2.*K+1.)*legendre[K]*(high-low)*unit.w[i]*2.*p3/(k*P);
            for( int c= 0; c < CHANNELS; c++ ) result[K/2][c]+= w*n[c];
        }
    }
    return result;
}

double SpectatorDensity::largest_momentum( const NucleusIso& nucleus, const options::Settings& s, double k )
{
    const Occupation filled = {{ occupation( nucleus.getZ() ), occupation( nucleus.getA()-nucleus.getZ() ) }};
    return 2.*k+spectator_range( s.nu( nucleus.getA() ), highest_quanta( filled ) );
}

SpectatorDensity::Channels SpectatorDensity::relative( double k, TermChannels* separate ) const
{
    if( separate && !split ) {
        throw Error( "SpectatorDensity: the terms per correlation function were not calculated" );
    }
    if( separate ) *separate= TermChannels{};
    TermChannels at_point;
    // p2 = p3+2k, so for fixed k the integral over P is 8 times the one over p3, which the spectator functions limit
    static const Nodes unit = gauss_legendre( 48, 0., 1. );
    Channels sum = {};
    for( size_t i= 0; i < unit.x.size(); i++ ) {
        const double p3 = range3*unit.x[i];
        for( size_t j= 0; j < unit.x.size(); j++ ) {
            const double u = 2.*unit.x[j]-1., p2 = std::sqrt( std::max( 0., p3*p3+4.*k*k+4.*k*p3*u ) );
            const Channels n = density( p2, p3, p2 > 0.? (p3+2.*k*u)/p2 : 0., separate? &at_point : nullptr );
            const double w = 8.*p3*p3*range3*unit.w[i]*2.*unit.w[j];
            for( int c= 0; c < CHANNELS; c++ ) sum[c]+= w*n[c];
            for( int t= 0; t < TERMS && separate; t++ ) {
                for( int c= 0; c < CHANNELS; c++ ) (*separate)[t][c]+= w*at_point[t][c];
            }
        }
    }
    return sum;
}

double SpectatorDensity::norm( PairDensity::Type type ) const
{
    const std::array<double, 3> n = by_type( channel_norms() );
    return type == PairDensity::ALL? n[0]+n[1]+n[2] : n[type-PairDensity::PP];
}

SpectatorDensity::Channels SpectatorDensity::channel_norms() const
{
    Channels sum = {};
    for( const Term& t : terms ) {
        for( int c= 0; c < CHANNELS; c++ ) sum[c]+= t.norm[c];
    }
    return sum;
}

}
