#include "spectator_density.h"
#include "lca_error.h"
#include "correlation_functions.h"
#include "log.h"
#include "pair_waves.h"
#include "projected_links.h"
#include "shell.h"
#include "tensor_me.h"
#include "threej.h"
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_sf_legendre.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>

namespace lca {

namespace {

const int CORRELATION_TERMS = SpectatorDensity::TERMS;
const int XVALUES = 8; ///< number of values of the Fourier variable x that are calculated together
typedef double XVector __attribute__( ( vector_size( XVALUES*sizeof( double ) ) ) ); ///< numbers for XVALUES values of x (GCC and Clang)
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
        std::vector<size_t> first; ///< first block of (S, mj), index group(); one more at the end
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
                        layout.first.push_back( layout.blocks.size() );
                        for( int e= 0; e <= E; e++ ) {
                            const int rows = start[S][mj+jmax][e+1]-start[S][mj+jmax][e], ML = M-mj;
                            const int columns = std::abs( ML ) <= E-e? centre[E-e][std::abs( ML )].size() : 0;
                            if( rows*columns == 0 ) continue;
                            layout.blocks.push_back( { S, mj, e, ML, rows, columns, layout.size } );
                            layout.size+= rows*columns;
                        }
                    }
                }
                layout.first.push_back( layout.blocks.size() );
            }
        }
    }
    size_t group( int S, int mj ) const { return size_t( S )*(2*jmax+1)+mj+jmax; }
    const Layout& layout( int E, int M ) const { return layouts[size_t( E )*(2*jmax+1)+M+jmax]; }

    int Emax, jmax;
    std::array<std::vector<std::vector<Relative>>, 2> relative; ///< [S][mj+jmax]
    std::array<std::vector<std::vector<int>>, 2> start; ///< [S][mj+jmax][e]: first state with energy e
    std::vector<std::vector<std::vector<Centre>>> centre; ///< [e][|ML|]
    std::vector<Layout> layouts;
};

/**
 * The pair states (|alpha m, beta m_beta> - |beta m_beta, alpha m>)/sqrt(2) in the basis, without isospin, for m > 0 (the matrix elements for -m follow by reflection),
 * with minus also for m = -1/2.
 */
struct PairVectors {
    PairVectors( const Basis& basis, int shells, const std::string& mosh, bool minus ) : first( shells+1, 0 )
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
                    if( two_m[a] < ( minus? -1 : 0 ) ) continue;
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
    /// Two pair states
    struct Item {
        const std::vector<double> *bra, *ket;
        int Ebra, Eket; ///< energies
        int M; ///< projection of the bra, the ket has M-q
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
     * @return the matrix [bra][ket] of the states basis.relative[S][mj+jmax] and basis.relative[Sp][mj-q+jmax], null if it is zero
     */
    const double* matrix( int S, int Sp, int mj, int q, const std::vector<Item>& items, const CentreMotion& centre )
    {
        const size_t n = basis.relative[Sp][mj-q+basis.jmax].size(), bra_group = basis.group( S, mj ), ket_group = basis.group( Sp, mj-q );
        const std::vector<int> &row = basis.start[S][mj+basis.jmax], &start = basis.start[Sp][mj-q+basis.jmax];
        bool any= false;
        for( const Item& item : items ) {
            const Basis::Layout &in = basis.layout( item.Eket, item.M-q ), &out = basis.layout( item.Ebra, item.M );
            const size_t begin = in.first[ket_group], end = in.first[ket_group+1];
            if( begin == end || out.first[bra_group] == out.first[bra_group+1] ) continue;
            if( !any ) sum.assign( basis.relative[S][mj+basis.jmax].size()*n, 0. );
            any= true;
            const int low = start[in.blocks[begin].e], length = start[in.blocks[end-1].e+1]-low;
            for( size_t block= out.first[bra_group]; block < out.first[bra_group+1]; block++ ) {
                const Basis::Block& B = out.blocks[block];
                half.assign( size_t( B.columns )*length, 0. );
                for( size_t k= begin; k < end; k++ ) {
                    const Basis::Block& K = in.blocks[k];
                    const std::vector<double>& eps = centre.get( item.Ebra-B.e, item.Eket-K.e, std::abs( B.ML ) );
                    for( int t= 0; t < B.columns; t++ ) {
                        for( int z= 0; z < K.columns; z++ ) axpy( K.rows, eps[t*K.columns+z], item.ket->data()+K.offset+size_t( z )*K.rows, half.data()+size_t( t )*length+start[K.e]-low );
                    }
                }
                double* target = sum.data()+row[B.e]*n+low;
                for( int t= 0; t < B.columns; t++ ) {
                    for( int i= 0; i < B.rows; i++ ) axpy( length, (*item.bra)[B.offset+size_t( t )*B.rows+i], half.data()+size_t( t )*length, target+i*n );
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
    struct Entry {
        int u, energy; ///< multipole; quanta of a and b together
    };
    /**
     * The element <a|b> of a matrix of RelativeProducts: it is multiplied with (-1)^(ja-mj) (ja k jb; -mj q mj-q) and added to the reduced elements (a, b, k). These
     * coefficients are the same for all states with ja and jb.
     */
    struct Place {
        std::uint32_t at, transposed; ///< positions of <a|b> and <b|a> in the matrix (both the same if <b|a> is not needed)
        std::uint32_t reduced; ///< position of the first k
        std::uint32_t threej : 26, count : 5, negative : 1; ///< first coefficient, number of k, sign of <b|a> relative to <a|b>
    };
    static constexpr int CLASSES = 8;
    static constexpr size_t BLOCK = 128; ///< number of integrals that are summed together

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
        std::map<std::array<int, 4>, size_t> known;
        std::map<std::array<int, 6>, size_t> known_threej; // q, ja, jb, mj, first k, number
        first.fill( 0 );
        std::map<std::array<int, 3>, int> known_radial;
        for( const auto& o : order ) {
            const int S = o.second[0], ia = o.second[1], Sp = o.second[2], ib = o.second[3], u = o.second[4], k = o.second[5], entry = entries.size();
            entries.push_back( { u, o.first[1] } );
            for( int c= o.first[0]+1; c <= CLASSES; c++ ) first[c]= entries.size();
            for( const std::array<int, 2>& use : found[o.second] ) {
                const WavePair& pair = pairs[use[0]];
                const double orders = !spin.ordered && ia == ib && pair.a != pair.b? 2. : 1.; // two partial waves of the same state: both orders belong to the same element
                add_uses( waves, waves.waves[S][pair.a], waves.waves[Sp][pair.b], u, entry, orders*pair.multipoles[use[1]].factor, known_radial );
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
                        places[q+1][group( S, Sp, mj )].push_back( { std::uint32_t( at ), std::uint32_t( transposed != 0.? column*n+row : at ), std::uint32_t( nreduced ), std::uint32_t( coefficients.first->second ),
                                                                     std::uint32_t( count ), transposed < 0. } );
                    }
                }
                nreduced+= count;
            }
            reduced_of.push_back( position.first->second+( k-kmin )/kstep );
            for( int q= -rank; q <= rank; q++ ) coupling[q+1].push_back( rank == 0? 1. : clebsch( u, 0, 1, q, k, q ) );
        }
        if( threej.size() >> 26 || 2*jmax+1 > 31 ) throw Error( "SpectatorDensity: too many relative states" );
    }

    size_t size() const { return entries.size(); }

    /// Number of reduced elements (a, b, k)
    size_t reduced_size() const { return nreduced; }
    /**
     * The sums over mj of products of pair states.
     * @param products workspace
     * @param q projection of the spin operator
     * @param items the pair states
     * @param centre the c.m. matrices
     * @param[out] reduced the elements (a, b, k)
     */
    void project( RelativeProducts& products, int q, const std::vector<RelativeProducts::Item>& items, const CentreMotion& centre, std::vector<double>& reduced ) const
    {
        reduced.assign( nreduced, 0. );
        for( int S= 0; S <= 1; S++ ) {
            for( int Sp= 0; Sp <= 1; Sp++ ) {
                for( int mj= -jmax; mj <= jmax; mj++ ) {
                    const std::vector<Place>& list = places[q+1][group( S, Sp, mj )];
                    const double* m = list.empty()? nullptr : products.matrix( S, Sp, mj, q, items, centre );
                    if( !m ) continue;
                    for( const Place& p : list ) {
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
     * From the reduced elements to the integrals, for one q.
     * @param q projection of the spin operator
     * @param reduced the reduced elements
     * @param[in,out] out the factor of every integral is added
     */
    void add_integrals( int q, const double* reduced, double* out ) const
    {
        const double* c = coupling[q+1].data();
        const size_t n = size();
        if( rank == 0 ) {
            for( size_t i= 0; i < n; i++ ) out[i]+= reduced[reduced_of[i]];
        } else {
            for( size_t i= 0; i < n; i++ ) out[i]+= c[i]*reduced[reduced_of[i]];
        }
    }

    /**
     * Calculates the radial integrals, for all x. The integrals D are sums of them, much larger in number, see values().
     * @param waves the wave functions
     * @param x the values of x
     * @param umax largest multipole
     */
    void calculate( const Waves& waves, const std::vector<double>& x, int umax )
    {
        size_t slots= 0;
        std::vector<size_t> start( radial.size() ); // first slot of a radial integral
        for( size_t i= 0; i < radial.size(); i++ ) {
            start[i]= slots;
            slots+= products_of( waves, {{ radial[i].a, radial[i].b }} );
        }
        for( Use& use : uses ) use.slot+= start[use.radial];
        first_use.assign( size()+1, 0 );
        for( const Use& use : uses ) first_use[use.entry+1]++; // the uses are sorted by entry
        for( size_t i= 0; i < size(); i++ ) first_use[i+1]+= first_use[i];
        nslots= slots;
        const size_t groups = ( x.size()+XVALUES-1 )/XVALUES;
        table.assign( groups*nslots, XVector{} );
        #pragma omp parallel
        {
            std::vector<std::vector<double>> j;
            #pragma omp for schedule( dynamic, 1 )
            for( size_t group= 0; group < groups; group++ ) {
                for( size_t ix= group*XVALUES; ix < std::min( x.size(), (group+1)*XVALUES ); ix++ ) {
                    bessel_table( umax, x[ix]/std::sqrt( 2. ), waves.kappa.x, j );
                    for( size_t i= 0; i < radial.size(); i++ ) {
                        const std::array<double, SLOTS> value = integrate( waves.functions[radial[i].a], waves.functions[radial[i].b], j[radial[i].u] );
                        for( int k= 0; k < products_of( waves, {{ radial[i].a, radial[i].b }} ); k++ ) table[group*nslots+start[i]+k][ix-group*XVALUES]= value[k];
                    }
                }
            }
        }
    }
    /**
     * The integrals D for XVALUES values of x.
     * @param group the group of x: XVALUES*group, ...
     * @param begin first integral
     * @param count number of integrals, at most BLOCK
     * @param split the terms of the correlated part apart
     * @param[out] D [part*BLOCK + integral]
     */
    void values( size_t group, size_t begin, size_t count, bool split, XVector* D ) const
    {
        const XVector* t = table.data()+group*nslots;
        for( int part= 0; part < ( split? CORRELATION_TERMS : 1 ); part++ ) std::fill_n( D+part*BLOCK, count, XVector{} );
        for( size_t i= first_use[begin]; i < first_use[begin+count]; i++ ) {
            const Use& use = uses[i];
            D[( split? use.part*BLOCK : 0 )+use.entry-begin]+= use.factor*t[use.slot];
        }
    }

    std::vector<Entry> entries;
    std::array<size_t, CLASSES+1> first; ///< first entry of every class

private:
    static constexpr int SLOTS = 6; ///< products of the functions of a and b
    /// Number of the products that there are: with no, one or two tensor functions
    static int products_of( const Waves& waves, const std::array<int, 2>& ab ) { return waves.functions[ab[0]].q[0]? 1 : waves.functions[ab[1]].q[0]? 3 : SLOTS; }
    /// The integral of two radial functions and j_u; a tensor function comes last
    struct Radial {
        int a, b, u;
    };
    /// Term of an entry: factor times the product slot of a radial integral; after calculate() slot is the position in table
    struct Use {
        int radial, slot, part, entry;
        double factor;
    };

    /// The integrals without tensor function: correlated minus uncorrelated with the central function, then b s, s b, s s, c s, s c (b bare, c central, s spin-isospin); with one: b t, c t, s t; with two: t t
    static std::array<double, SLOTS> integrate( const Waves::Function& A, const Waves::Function& B, const std::vector<double>& j )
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
    void add_uses( const Waves& waves, const Waves::Wave& A, const Waves::Wave& B, int u, int entry, double c, std::map<std::array<int, 3>, int>& known )
    {
        for( const int with : { 0, 1 } ) { // tensor function in the first, in the second
            for( const int in : { 0, 1 } ) {
                int a = with? A.with_tensor : A.plain, b = in? B.with_tensor : B.plain;
                if( a < 0 || b < 0 ) continue;
                double ga = A.spinisospin(), gb = B.spinisospin();
                if( waves.functions[a].q > waves.functions[b].q ) { // the integrals are symmetric
                    std::swap( a, b );
                    std::swap( ga, gb );
                }
                const auto found = known.insert( {{{ a, b, u }}, (int)radial.size() } );
                if( found.second ) radial.push_back( { a, b, u } );
                const int r = found.first->second;
                const double w = c*( with? A.tensor : 1. )*( in? B.tensor : 1. );
                if( with && in ) {
                    uses.push_back( { r, 0, 1, entry, w } );
                } else if( with || in ) {
                    uses.insert( uses.end(), { { r, 0, 1, entry, w }, { r, 1, 3, entry, w }, { r, 2, 5, entry, w*ga } } );
                } else {
                    uses.insert( uses.end(), { { r, 0, 0, entry, w }, { r, 1, 2, entry, w*gb }, { r, 2, 2, entry, w*ga }, { r, 3, 2, entry, w*ga*gb }, { r, 4, 4, entry, w*gb }, { r, 5, 4, entry, w*ga } } );
                }
            }
        }
    }

    size_t group( int S, int Sp, int mj ) const { return size_t( 2*S+Sp )*(2*jmax+1)+mj+jmax; }

    int rank, jmax;
    size_t nreduced = 0;
    std::array<std::vector<std::vector<Place>>, 3> places; ///< [q+1][group( S, Sp, mj )]
    std::vector<double> threej; ///< the coefficients of Place
    std::vector<std::uint32_t> reduced_of; ///< [integral] position of its reduced element
    std::array<std::vector<double>, 3> coupling; ///< [q+1][integral] <u 0 1 q|k q>
    std::vector<Radial> radial;
    std::vector<Use> uses; ///< sorted by entry
    std::vector<size_t> first_use; ///< [entry], one more at the end
    size_t nslots = 0; ///< number of radial integrals
    std::vector<XVector> table; ///< [group of x][slot]
};

/**
 * sum[part] = sum_e D[part*BLOCK + e] sum_n c[n] V[e*used + n], for XVALUES values of x together.
 * @tparam PARTS number of parts
 * @param count number of e
 * @param used number of n
 * @param V the numbers for every integral and oscillator function
 * @param c oscillator functions at the values of x
 * @param D the integrals
 * @param[out] sum the results
 */
template <int PARTS> void sum_products( size_t count, int used, const double* V, const XVector* c, const XVector* D, XVector* sum )
{
    XVector s[PARTS] = {};
    for( size_t e= 0; e < count; e++, V+= used ) {
        XVector v = V[0]*c[0];
        for( int n= 1; n < used; n++ ) v+= V[n]*c[n];
        for( int part= 0; part < PARTS; part++ ) s[part]+= v*D[part*RelativeIntegrals::BLOCK+e];
    }
    std::copy_n( s, PARTS, sum );
}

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

SpectatorDensity::SpectatorDensity( double nu, double pmax, double step, bool split ) : split( split ), nu( nu ), pmax( pmax ), step( step ), range3( 0. ), bare( no_correlation, nu ) {}

SpectatorDensity::SpectatorDensity( const NucleusIso& nucleus, const options::Settings& s, double pmax, const Accuracy& accuracy, const StateSelection& selection, bool split, const MeasuredPair& measured )
    : SpectatorDensity( std::move( calculate( nucleus, s, pmax, { measured }, accuracy, selection, split ).front() ) ) {}

std::vector<SpectatorDensity> SpectatorDensity::calculate( const NucleusIso& nucleus, const options::Settings& s, double pmax, const std::vector<MeasuredPair>& measured, const Accuracy& accuracy,
                                                           const StateSelection& selection, bool split )
{
    nucleus.check( s );
    if( !nucleus.mean_field().oscillator() ) throw Error( "the three-body part of the two-body distributions is only there for the oscillator mean field" );
    std::vector<SpectatorDensity> results;
    for( size_t i= 0; i < measured.size(); i++ ) results.push_back( SpectatorDensity( s.nu( nucleus.getA() ), pmax, accuracy.step, split ) );
    if( results.empty() ) return results;
    const double nu = results[0].nu;
    std::vector<Term> terms;
    std::vector<std::array<int, 2>> functions;
    const Occupation filled = {{ occupation( nucleus.getZ() ), occupation( nucleus.getA()-nucleus.getZ() ) }};
    const int shells = std::max( filled[0].size(), filled[1].size() );
    const int highest = highest_quanta( filled );
    std::vector<int> function; // [shell]: index in functions
    for( int i= 0; i < shells; i++ ) {
        const std::array<int, 2> nl = {{ Shell::shells[i].getN(), Shell::shells[i].getL() }};
        const auto known = std::find( functions.begin(), functions.end(), nl );
        function.push_back( known-functions.begin() );
        if( known == functions.end() ) functions.push_back( nl );
    }
    const double root = std::sqrt( nu ), edge = std::sqrt( 4.*highest+3. ); // edge: classical limit of the largest momentum of a pair state / root
    for( SpectatorDensity& result : results ) {
        result.functions= functions;
        result.range3= spectator_range( nu, highest );
    }
    if( nucleus.getA() < 3 || !( s.corr.central || s.corr.tensor || s.corr.spinisospin ) ) {
        return results;
    }

    const Basis basis( 2*highest );
    // the projectors on the spin and isospin of the measured pair: (3+sigma2.sigma3)/4 for S = 1, (1-sigma2.sigma3)/4 for S = 0, the same for T; for an np pair
    // the isospin operator is 1/2 plus or minus 1/2 times the exchange of the charges, for like nucleons T = 1. So all selections are sums of (at most) four parts,
    // which are calculated once: the operator of rank 0 or 1, without and with the exchange of the charges
    const bool spins = std::any_of( measured.begin(), measured.end(), []( const MeasuredPair& m ) { return m.S >= 0; } );
    const bool charge_exchange = std::any_of( measured.begin(), measured.end(), []( const MeasuredPair& m ) { return m.T >= 0; } );
    const int ranks = spins? 2 : 1;
    const PairVectors pairs( basis, shells, nucleus.getInputdir(), spins );
    // rules for x and for the relative and c.m. momentum; the c.m. function limits x, the momentum p2 the relative one
    const double xmax = accuracy.range*(16.+highest)/root;
    const double kappamax = std::max( 22., std::sqrt( 2. )*pmax+root*(edge+6.) ), Kmax = root*(edge+7.);
    const auto count = [&]( double phase, int more ) { return int( accuracy.nodes*(0.55*phase+more) ); }; // a Gauss-Legendre rule needs half the phase and some
    Nodes x = gauss_legendre( count( xmax*(pmax+8.), 40 ), 0., xmax );
    x.x.push_back( 0. ); // the value at x = 0 is the integral over p2
    x.w.push_back( 0. );
    const size_t nx = x.x.size();
    const Waves waves( basis, s, nu, gauss_legendre( count( kappamax*xmax/std::sqrt( 2. ), 60 ), 0., kappamax ), gauss_legendre( count( Kmax*xmax/std::sqrt( 2. ), 40 ), 0., Kmax ) );

    // The terms (lambda, alpha <= gamma): their positions, and the factor <alpha||C_lambda||gamma> of the exchange term, with the spin operator
    // <alpha||[C_lambda sigma]_kappa||gamma> for every kappa. The spectator functions do not depend on j,
    // shells with the same n and l are added in one term
    struct Shells {
        size_t term;
        double factor;
    };
    std::map<std::array<int, 5>, Shells> position; // rank, lambda, kappa, alpha, gamma
    std::map<std::array<int, 3>, size_t> known_terms;
    for( int al= 0; al < shells; al++ ) {
        for( int ga= al; ga < shells; ga++ ) {
            const int ja = Shell::shells[al].getTwo_j(), jc = Shell::shells[ga].getTwo_j(), la = Shell::shells[al].getL(), lc = Shell::shells[ga].getL();
            for( int rank= 0; rank < ranks; rank++ ) {
                for( int lambda= std::abs( la-lc ); lambda <= la+lc; lambda+= 2 ) {
                    for( int kappa= std::max( std::abs( lambda-rank ), std::abs( ja-jc )/2 ); kappa <= std::min( lambda+rank, (ja+jc)/2 ); kappa++ ) {
                        // -2 (2 lambda+1) i^(lc-la-lambda) <||C||> * 8 pi^2/(4 pi)^2, and the two orders of alpha and gamma
                        const double angle = rank == 0? reduced_spin( la, 1, ja, lambda, lc, jc ) : reduced_spin_vector( la, 1, ja, lambda, kappa, lc, 1, jc, std::sqrt( 6. ) );
                        const double factor = -(2.*lambda+1.)*sign( (lc-la-lambda)/2 )*angle*(al == ga? 1. : 2.);
                        const int low = std::min( function[al], function[ga] ), high = std::max( function[al], function[ga] );
                        const auto known = known_terms.insert( {{{ lambda, low, high }}, terms.size() } );
                        if( known.second ) terms.push_back( { lambda, low, high } );
                        position[{{ rank, lambda, kappa, al, ga }}]= { known.first->second, factor };
                    }
                }
            }
        }
    }
    const int parts = split? TERMS : 1, width = parts*CHANNELS;
    std::array<std::array<std::vector<double>, 2>, 2> F; // [rank][exchange of the charges][term][part][channel][x]
    for( int rank= 0; rank < ranks; rank++ ) {
        for( int exchanged= 0; exchanged <= ( charge_exchange? 1 : 0 ); exchanged++ ) F[rank][exchanged].assign( terms.size()*width*nx, 0. );
    }

    /*
     * F(x) = sum over the relative integrals of D(x) V(x). V has the sums over all pair states. It is a polynomial times exp(-nu x^2/8), i.e. a finite sum of oscillator
     * functions with l = 0 (even in x) or 1 (odd) and the parameter nu/4, so the sums over the pair states are needed at a few values of x only.
     */
    const Nodes few = oscillator_rule( int( accuracy.nodes*(basis.Emax+2) ), 0.25*nu );
    const int nfew = few.x.size();
    std::vector<CentreMotion> centre;
    for( const double q : few.x ) centre.emplace_back( basis, waves, q );
    const size_t groups_of_x = ( nx+XVALUES-1 )/XVALUES;
    std::array<std::vector<double>, 2> at_few; // oscillator functions [node][n] at the few nodes, with their weights
    std::array<std::vector<XVector>, 2> at_x; // [group of x][n] at all x
    std::vector<double> functions_at( nfew );
    for( int odd= 0; odd < 2; odd++ ) {
        at_few[odd].resize( size_t( nfew )*nfew );
        at_x[odd].assign( groups_of_x*nfew, XVector{} );
        for( int i= 0; i < nfew; i++ ) {
            oscillator( nfew-1, odd, few.x[i], 0.25*nu, &at_few[odd][size_t( i )*nfew] );
            for( int n= 0; n < nfew; n++ ) at_few[odd][size_t( i )*nfew+n]*= few.w[i];
        }
        for( size_t i= 0; i < nx; i++ ) {
            oscillator( nfew-1, odd, x.x[i], 0.25*nu, functions_at.data() );
            for( int n= 0; n < nfew; n++ ) at_x[odd][i/XVALUES*nfew+n][i%XVALUES]= functions_at[n];
        }
    }
    std::vector<std::array<int, 2>> tasks; // alpha <= gamma, the large ones first
    for( int ga= shells-1; ga >= 0; ga-- ) {
        for( int al= ga; al >= 0; al-- ) tasks.push_back( {{ al, ga }} );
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
                        << waves.waves[0].size()+waves.waves[1].size() << " relative waves, " << integrals.size() << " relative integrals, pair states up to " << basis.Emax << " quanta" << std::endl;

        #pragma omp parallel
        {
            RelativeProducts products( basis );
            std::vector<RelativeProducts::Item> items;
            std::vector<double> reduced, projected, local;
            std::vector<XVector> D( parts*RelativeIntegrals::BLOCK );
            #pragma omp for schedule( dynamic, 1 )
            for( size_t task= 0; task < tasks.size(); task++ ) {
                const int al = tasks[task][0], ga = tasks[task][1], ja = Shell::shells[al].getTwo_j(), jc = Shell::shells[ga].getTwo_j();
                // the exchange terms: lambda, summed over kappa (the spectator has kappa only in the factor), and the species of alpha, beta and gamma, as far
                // as their weights for the shells beta differ
                struct Coupling {
                    int lambda, kappa;
                    double factor;
                    size_t l; // index in lambdas
                };
                std::vector<size_t> lambdas; // the terms
                std::vector<Coupling> couplings;
                for( auto p= position.lower_bound( {{ rank, 0, 0, 0, 0 }} ); p != position.end() && p->first[0] == rank; ++p ) {
                    if( p->first[3] != al || p->first[4] != ga ) continue;
                    if( lambdas.empty() || lambdas.back() != p->second.term ) lambdas.push_back( p->second.term );
                    couplings.push_back( { p->first[1], p->first[2], p->second.factor, lambdas.size()-1 } );
                }
                std::vector<std::vector<double>> weights;
                std::array<int, 8> weights_of = {}; // [ta + 2 tb + 4 tc]; tc != ta is the exchange of the charges
                for( int species= 0; species < 8; species++ ) {
                    const int ta = species & 1, tb = species >> 1 & 1, tc = species >> 2;
                    if( tc != ta && !charge_exchange ) continue;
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
                const bool direct = al == ga && rank == 0;
                const auto direct_weight = [&]( int ta, int tb, int be, int t3, int sp ) { return weight( filled, {{ {{ ta, al }}, {{ tb, be }}, {{ t3, sp }} }} ); };
                int highest_beta= 0;
                for( int be= 0; be < shells; be++ ) {
                    std::vector<double> all;
                    for( const std::vector<double>& w : weights ) all.push_back( w[be] );
                    for( int species= 0; direct && species < 8; species++ ) {
                        const int ta = species & 1, tb = species >> 1 & 1, t3 = species >> 2;
                        const bool occupied = al < (int)filled[ta].size() && be < (int)filled[tb].size();
                        for( size_t sp= 0; sp < filled[t3].size(); sp++ ) all.push_back( occupied? direct_weight( ta, tb, be, t3, sp ) : 0. );
                    }
                    if( std::all_of( all.begin(), all.end(), []( double w ) { return w == 0.; } ) ) continue;
                    const auto group = known_groups.insert( { all, groups.size() } );
                    if( group.second ) groups.push_back( {} );
                    groups[group.first->second].push_back( be );
                    highest_beta= std::max( highest_beta, quanta( be ) );
                }
                const size_t ngroups = groups.size(), exchange = lambdas.size()*ngroups, rows = exchange+( direct? ngroups : 0 ); // [lambda][group], then the traces for the direct term
                if( rows == 0 ) continue;
                const int Etot = quanta( al )+quanta( ga )+2*highest_beta; // energy of bra and ket together

                // coefficients of the oscillator functions n, for those integrals that can have them (their energies come in ascending order)
                std::array<std::vector<size_t>, RelativeIntegrals::CLASSES> length; // [n]
                std::array<int, RelativeIntegrals::CLASSES> odd;
                std::array<std::vector<size_t>, RelativeIntegrals::CLASSES> offset;
                size_t size= 0;
                for( int c= 0; c < RelativeIntegrals::CLASSES; c++ ) {
                    odd[c]= ( Etot+( c >> 2 ) ) & 1;
                    for( int n= 0; 2*n+odd[c] <= Etot; n++ ) {
                        size_t count= 0;
                        while( integrals.first[c]+count < integrals.first[c+1] && integrals.entries[integrals.first[c]+count].energy <= Etot-2*n-odd[c] ) count++;
                        length[c].push_back( count );
                        offset[c].push_back( size );
                        size+= count;
                    }
                }
                std::vector<double> V( rows*size, 0. ), values( rows*integrals.size() ), factors( lambdas.size()+( direct? 1 : 0 ) );
                for( int i= 0; i < nfew; i++ ) {
                    std::fill( values.begin(), values.end(), 0. );
                    for( size_t g= 0; g < ngroups; g++ ) {
                        const size_t n = integrals.reduced_size();
                        for( int q= -rank; q <= rank; q++ ) { // the spin operator changes m to m-q
                            projected.assign( factors.size()*n, 0. );
                            for( int two_m= 1; two_m <= ja; two_m+= 2 ) {
                                if( std::abs( two_m-2*q ) > jc ) continue;
                                std::fill( factors.begin(), factors.end(), 0. );
                                for( const Coupling& c : couplings ) { // 2: (m, q) and (-m, -q)
                                    const double coupled = rank == 0? 1. : clebsch( c.lambda, 0, 1, q, c.kappa, q );
                                    factors[c.l]+= 2.*c.factor*coupled*sign( (ja-two_m)/2 )*threej::local().get( ja, 2*c.kappa, jc, -two_m, 2*q, two_m-2*q );
                                }
                                if( direct ) factors.back()= 2.;
                                const int a = pairs.first[al]+(ja+two_m)/2, c = pairs.first[ga]+(jc+two_m-2*q)/2;
                                items.clear();
                                for( const int be : groups[g] ) {
                                    for( int b= pairs.first[be]; b < pairs.first[be+1]; b++ ) {
                                        items.push_back( { &pairs.vectors[pairs.index( a, b )], &pairs.vectors[pairs.index( c, b )], quanta( al )+quanta( be ), quanta( ga )+quanta( be ), (two_m+pairs.two_m[b])/2 } );
                                    }
                                }
                                integrals.project( products, q, items, centre[i], reduced );
                                for( size_t l= 0; l < factors.size(); l++ ) RelativeProducts::axpy( n, factors[l], reduced.data(), projected.data()+l*n );
                            }
                            for( size_t l= 0; l < factors.size(); l++ ) integrals.add_integrals( q, projected.data()+l*n, values.data()+( l*ngroups+g )*integrals.size() );
                        }
                    }
                    for( size_t row= 0; row < rows; row++ ) {
                        for( int c= 0; c < RelativeIntegrals::CLASSES; c++ ) {
                            for( size_t n= 0; n < length[c].size() && (int)n < nfew; n++ ) {
                                RelativeProducts::axpy( length[c][n], at_few[odd[c]][size_t( i )*nfew+n], values.data()+row*integrals.size()+integrals.first[c], V.data()+row*size+offset[c][n] );
                            }
                        }
                    }
                }

                // the sums over the integrals, in blocks of integrals and x that stay in the cache
                const size_t number = groups_of_x*XVALUES, block = RelativeIntegrals::BLOCK;
                std::vector<std::array<double, RelativeIntegrals::CLASSES>> result( rows*parts*number, std::array<double, RelativeIntegrals::CLASSES>{} );
                for( int c= 0; c < RelativeIntegrals::CLASSES; c++ ) {
                    if( length[c].empty() ) continue;
                    for( size_t start= 0; start < length[c][0]; start+= block ) {
                        const size_t count = std::min( block, length[c][0]-start );
                        int used= 0; // oscillator functions
                        while( used < std::min( nfew, (int)length[c].size() ) && length[c][used] > start ) used++;
                        local.assign( rows*count*used, 0. );
                        for( size_t row= 0; row < rows; row++ ) {
                            for( int n= 0; n < used; n++ ) {
                                const double* v = V.data()+row*size+offset[c][n]+start;
                                for( size_t e= 0; e < std::min( count, length[c][n]-start ); e++ ) local[( row*count+e )*used+n]= v[e];
                            }
                        }
                        for( size_t group= 0; group < groups_of_x; group++ ) {
                            integrals.values( group, integrals.first[c]+start, count, split, D.data() );
                            for( size_t row= 0; row < rows; row++ ) {
                                const double* v = local.data()+row*count*used;
                                const XVector* f = &at_x[odd[c]][group*nfew];
                                XVector sum[CORRELATION_TERMS];
                                if( split ) sum_products<CORRELATION_TERMS>( count, used, v, f, D.data(), sum );
                                else sum_products<1>( count, used, v, f, D.data(), sum );
                                for( int part= 0; part < parts; part++ ) {
                                    for( int i= 0; i < XVALUES; i++ ) result[( row*parts+part )*number+group*XVALUES+i][c]+= sum[part][i];
                                }
                            }
                        }
                    }
                }

                // adds a row times the factors for the isospins of the two pair states, [T + 2 T']
                const auto add = [&]( bool exchanged, size_t row, size_t term, const SpectatorChannel& channel, const std::array<double, 4>& isospin, double w ) {
                    for( int part= 0; part < parts; part++ ) {
                        double* target = F[rank][exchanged].data()+( term*width+part*CHANNELS+channel.index() )*nx;
                        const std::array<double, RelativeIntegrals::CLASSES>* e = result.data()+( row*parts+part )*number;
                        for( size_t ix= 0; ix < nx; ix++ ) {
                            double sum= 0.;
                            for( int c= 0; c < 4; c++ ) sum+= isospin[c]*(e[ix][c]+e[ix][c+4]);
                            target[ix]+= w*sum;
                        }
                    }
                };
                const auto add_exchange = [&]( bool exchanged, int species, const SpectatorChannel& channel, const std::array<double, 4>& isospin ) {
                    for( size_t g= 0; g < ngroups; g++ ) {
                        const double w = weights[weights_of[species]][groups[g][0]];
                        if( w == 0. ) continue;
                        for( size_t l= 0; l < lambdas.size(); l++ ) add( exchanged, l*ngroups+g, lambdas[l], channel, isospin, w );
                    }
                };
                #pragma omp critical( spectator_density )
                {
                    for( int species= 0; species < 8; species++ ) { // ta (alpha and gamma), tb (beta), t2 (measured nucleon of the correlated pair)
                        const int ta = species & 1, tb = species >> 1 & 1, t2 = species >> 2, t1 = ta+tb-t2;
                        if( ga >= (int)filled[ta].size() || ( ta == tb && t2 != ta ) ) continue;
                        // isospin of the two states and the projector on the charge of nucleon 2
                        const double mixed = t2 == ta? -0.25 : 0.25;
                        const std::array<double, 4> isospin = ta == tb? std::array<double, 4>{{ 0., 0., 0., 1. }} : std::array<double, 4>{{ 0.25, mixed, mixed, 0.25 }};
                        add_exchange( false, ta+2*tb+4*ta, { t1, t2, ta }, isospin );
                        for( size_t g= 0; direct && g < ngroups; g++ ) { // direct term: the spectator is in a shell sp
                            if( groups[g][0] >= (int)filled[tb].size() ) continue;
                            for( int t3= 0; t3 < 2; t3++ ) {
                                for( int sp= 0; sp < (int)filled[t3].size(); sp++ ) {
                                    const double w = 0.5*( Shell::shells[sp].getTwo_j()+1. )*direct_weight( ta, tb, groups[g][0], t3, sp );
                                    if( w != 0. ) add( false, exchange+g, position.at( {{ 0, 0, 0, sp, sp }} ).term, { t1, t2, t3 }, isospin, w );
                                }
                            }
                        }
                    }
                    // the exchange of the charges: nucleon 2 changes from tc to ta and nucleon 3 from ta to tc. Bra and ket belong to two different channels
                    for( int species= 0; species < 4 && charge_exchange; species++ ) {
                        const int ta = species & 1, tb = species >> 1, tc = 1-ta;
                        if( al >= (int)filled[ta].size() || ga >= (int)filled[tc].size() ) continue;
                        const std::array<double, 4> isospin = ta == tb? std::array<double, 4>{{ 0., -0.5, 0., 0.5 }} : std::array<double, 4>{{ 0., 0., -0.5, 0.5 }};
                        for( const SpectatorChannel& channel : { SpectatorChannel{ tb, ta, tc }, SpectatorChannel{ tb, tc, ta } } ) add_exchange( true, ta+2*tb+4*tc, channel, isospin );
                    }
                }
            }
        }
    }

    std::vector<double> sum( terms.size()*width*nx );
    for( size_t m= 0; m < measured.size(); m++ ) {
        const int S = measured[m].S, T = measured[m].T;
        const std::array<double, 2> spin_weight = {{ S < 0? 1. : S? 0.75 : 0.25, S < 0? 0. : S? 0.25 : -0.25 }}; // of rank 0 and 1
        const double exchange_weight = T < 0? 0. : T? 0.25 : -0.25; // 1/2 of the projector, and half of the term for each of the two channels
        std::fill( sum.begin(), sum.end(), 0. );
        for( int rank= 0; rank < ranks; rank++ ) {
            if( spin_weight[rank] == 0. ) continue;
            for( size_t i= 0; i < terms.size()*width; i++ ) {
                const SpectatorChannel channel = SpectatorChannel::at( i%width%CHANNELS );
                const double diagonal = T < 0? 1. : channel.type() == 2? 0.5 : T;
                RelativeProducts::axpy( nx, spin_weight[rank]*diagonal, F[rank][0].data()+i*nx, sum.data()+i*nx );
                if( exchange_weight != 0. ) RelativeProducts::axpy( nx, spin_weight[rank]*exchange_weight, F[rank][1].data()+i*nx, sum.data()+i*nx );
            }
        }
        results[m].terms= terms;
        results[m].make_table( sum, x );
    }
    return results;
}

void SpectatorDensity::make_table( const std::vector<double>& F, const Nodes& x )
{
    const size_t nx = x.x.size(), width = ( split? TERMS : 1 )*CHANNELS;
    // F(p2) = 2/pi int x^2 dx j_lambda(p2 x) F(x)
    const size_t points = size_t( std::ceil( pmax/step ) )+STENCIL;
    for( size_t i= 0; i < terms.size()*width; i++ ) {
        const Term& t = terms[i/width];
        const double* f = F.data()+i*nx;
        if( t.lambda == 0 && t.alpha == t.gamma ) norms[i%width%CHANNELS]+= 2.*f[nx-1];
        if( std::any_of( f, f+nx, []( double value ) { return std::fabs( value ) > 1e-15; } ) ) columns.push_back( { i/width, int( i%width ) } );
        lambda_max= std::max( lambda_max, t.lambda );
    }
    table.resize( points*columns.size() );
    #pragma omp parallel
    {
        std::vector<std::vector<double>> j;
        #pragma omp for schedule( dynamic, 4 )
        for( size_t ip= 0; ip < points; ip++ ) {
            bessel_table( lambda_max, ip*step, x.x, j );
            for( std::vector<double>& values : j ) {
                for( size_t ix= 0; ix < nx; ix++ ) values[ix]*= 2./M_PI*x.w[ix]*x.x[ix]*x.x[ix];
            }
            for( size_t c= 0; c < columns.size(); c++ ) {
                table[ip*columns.size()+c]= dot3( j[terms[columns[c].term].lambda], F.data()+( columns[c].term*width+columns[c].part )*nx );
            }
        }
    }
}

SpectatorDensity::Channels SpectatorDensity::density( double p2, double p3, double cos23, TermChannels* separate ) const
{
    Channels sum = {};
    if( separate ) *separate= TermChannels{};
    if( p2 > pmax*(1.+1e-12) || p3 > pmax*(1.+1e-12) ) {
        throw Error( "SpectatorDensity: nucleon momentum "+std::to_string( std::max( p2, p3 ) )+" fm^-1 is larger than pmax = "+std::to_string( pmax ) );
    }
    if( columns.empty() || p3 > range3 ) {
        return sum;
    }
    std::vector<double> spectator, legendre( lambda_max+1 ), F( columns.size(), 0. ), angle;
    gsl_sf_legendre_Pl_array( lambda_max, std::max( -1., std::min( 1., cos23 ) ), legendre.data() );
    for( const std::array<int, 2>& nl : functions ) spectator.push_back( bare.calculate( nl[0], nl[1], nl[1], p3 ) );

    // Lagrange interpolation in the table, exact at its points
    const double t = p2/step;
    const int first = std::max( 0, int( t )-STENCIL/2+1 );
    for( int i= 0; i < STENCIL; i++ ) {
        double c= 1.;
        for( int j= 0; j < STENCIL; j++ ) if( j != i ) c*= (t-first-j)/(i-j);
        RelativeProducts::axpy( columns.size(), c, table.data()+( first+i )*columns.size(), F.data() );
    }
    for( const Term& term : terms ) angle.push_back( legendre[term.lambda]*spectator[term.alpha]*spectator[term.gamma] );
    for( size_t i= 0; i < columns.size(); i++ ) {
        const int part = columns[i].part;
        const double value = angle[columns[i].term]*F[i];
        sum[part%CHANNELS]+= value;
        if( separate ) (*separate)[part/CHANNELS][part%CHANNELS]+= value;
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
