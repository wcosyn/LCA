#include "spectator_density.h"
#include "lca_error.h"
#include "correlation_functions.h"
#include "log.h"
#include "one_body_density.h"
#include "pair_waves.h"
#include "projected_links.h"
#include "shell.h"
#include "shifted_products.h"
#include "sphbessel.h"
#include "tensor_me.h"
#include "threej.h"
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_sf_legendre.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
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

/**
 * Which pair states of two known nucleons are needed: like nucleons have T = 1 only. The classes of RelativeIntegrals are T(a) + 2 T(b) + 4 (parity). By default all of them
 * (for the oscillator one calculation is used for all charges).
 */
struct Isospins {
    bool bra = false, ket = false; ///< only T = 1
    /// @param ta, tb charges of the nucleons of the bra @param tc charge of the first one of the ket
    static Isospins of( int ta, int tb, int tc ) { return { ta == tb, tc == tb }; }
    /// @param kind class @return true if it is needed
    bool has( int kind ) const { return ( !bra || ( kind & 1 ) ) && ( !ket || ( kind & 2 ) ); }
    /// @param one only T = 1 @param S total spin @param odd parity of the relative energy @return true if the states are needed: l+S+T is odd
    static bool has( bool one, int S, int odd ) { return !one || odd == S; }
    bool operator==( const Isospins& other ) const { return bra == other.bra && ket == other.ket; }
};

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
        int stride; ///< distance between two rows
    };
    /**
     * With all energies up to Emax: the blocks with one (S, mj) and parity of the relative energy as one matrix [c.m.][relative]. The rows are the c.m. states with all
     * energies of one parity, the lowest first, and the columns the relative states, so the elements that are not zero are those with e+f <= highest energy.
     */
    struct Matrix {
        int rows = 0, columns = 0, stride = 0;
        int first = 0; ///< first relative state
        int odd = 0; ///< parity of the c.m. energies
        size_t offset = 0;
    };
    struct Layout {
        int M = 0; ///< projection of the angular momentum of the pair
        std::vector<Block> blocks;
        std::vector<size_t> first; ///< first block of (S, mj), index group(); one more at the end
        std::vector<size_t> offset; ///< position of the first component of (S, mj), index group(); one more at the end
        std::vector<std::array<Matrix, 2>> matrices; ///< [group()][parity of the relative energy], only with all energies up to Emax
        int highest = 0; ///< largest energy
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
        for( int ML= 0; ML <= Emax; ML++ ) {
            lower.push_back( {} );
            for( int f= 0; f <= Emax; f++ ) lower[ML].push_back( centre[f][ML].size()+( f < 2? 0 : lower[ML][f-2] ) );
        }
        layouts.resize( size_t( Emax+1 )*(2*jmax+1) );
        for( int E= 0; E <= Emax; E++ ) {
            for( int M= -jmax; M <= jmax; M++ ) {
                Layout& layout = layouts[size_t( E )*(2*jmax+1)+M+jmax];
                layout.M= M;
                const int highest = this->highest( E );
                layout.highest= highest;
                for( int S= 0; S <= 1; S++ ) {
                    for( int mj= -jmax; mj <= jmax; mj++ ) {
                        layout.first.push_back( layout.blocks.size() );
                        layout.offset.push_back( layout.size );
                        const int ML = M-mj;
                        std::array<Matrix, 2> all;
                        for( int odd= 0; odd <= 1 && several; odd++ ) {
                            Matrix& m = all[odd];
                            m.odd= ( highest-odd ) & 1;
                            const int f = std::abs( ML )+( ( std::abs( ML )+m.odd ) & 1 ); // lowest c.m. energy
                            m.first= start[S][mj+jmax][odd][0];
                            m.columns= std::max( 0, end( S, mj, odd, highest-f )-m.first );
                            if( m.columns == 0 ) continue;
                            m.rows= centre_states( std::abs( ML ), m.odd, highest-relative[S][mj+jmax][m.first].e );
                            m.stride= ( m.columns+3 )/4*4; // multiply() reads four columns at a time
                            m.offset= layout.size;
                            layout.size+= size_t( m.rows )*m.stride;
                        }
                        if( several ) layout.matrices.push_back( all );
                        for( int f= std::abs( ML ); f <= highest; f++ ) {
                            const int e = E >= f? E-f : ( highest-f ) & 1; // smallest relative energy
                            const int first = start[S][mj+jmax][e][0], columns = start[S][mj+jmax][highest-f][1]-first, rows = centre[f][std::abs( ML )].size();
                            if( rows*columns == 0 ) continue;
                            if( several ) {
                                const Matrix& m = all[e & 1];
                                layout.blocks.push_back( { S, mj, f, ML, rows, columns, first, e & 1, m.offset+size_t( centre_states( std::abs( ML ), m.odd, f-2 ) )*m.stride+first-m.first, m.stride } );
                                continue;
                            }
                            layout.blocks.push_back( { S, mj, f, ML, rows, columns, first, e & 1, layout.size, columns } );
                            layout.size+= rows*columns;
                        }
                    }
                }
                layout.first.push_back( layout.blocks.size() );
                layout.offset.push_back( layout.size );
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

    /// @param ML projection (not negative) @param odd parity of the energy @param f an energy @return number of c.m. states with this parity and at most this energy
    int centre_states( int ML, int odd, int f ) const
    {
        f= std::min( f, Emax );
        if( ( f-odd ) & 1 ) f--;
        return f < odd? 0 : lower[ML][f];
    }

    int Emax, jmax;
    bool several;
    std::array<std::vector<std::vector<Relative>>, 2> relative; ///< [S][mj+jmax]
    std::array<std::vector<std::vector<std::array<int, 2>>>, 2> start; ///< [S][mj+jmax][e]: first state with energy e and the one after the last
    std::vector<std::vector<std::vector<Centre>>> centre; ///< [e][|ML|]
    std::vector<std::vector<int>> lower; ///< [|ML|][e]: see centre_states()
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
        first_component.resize( basis.layouts.size() );
        for( size_t l= 0; l < basis.layouts.size(); l++ ) {
            const Basis::Layout& layout = basis.layouts[l];
            for( const Basis::Block& B : layout.blocks ) {
                first_component[l].push_back( components[l].size() );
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
    /// Two nucleons
    struct State {
        int ta, tb; ///< charges (without meaning for the oscillator)
        int al, be; ///< shells
        int ma, mb; ///< twice the projections
    };
    /// @return the positions of the components
    const Basis::Layout& layout( const State& s ) const { return basis.layout( lowest( s.al, s.be ), ( s.ma+s.mb )/2 ); }
    /**
     * The components of a pair state, at the positions of the layout.
     * @param s the state
     * @param[out] v the values
     * @return the layout
     */
    const Basis::Layout* get( const State& s, std::vector<double>& v ) const
    {
        const Basis::Layout& layout = this->layout( s );
        v.assign( layout.size, 0. );
        add( s, layout, 0, layout.blocks.size(), 0, v.data() );
        return &layout;
    }
    /**
     * Those with one total spin and projection of the relative state.
     * @param s the state
     * @param group Basis::group()
     * @param[out] v the values, from the position Layout::offset[group] on
     */
    void get( const State& s, size_t group, std::vector<double>& v ) const
    {
        const Basis::Layout& layout = this->layout( s );
        v.assign( layout.offset[group+1]-layout.offset[group], 0. );
        add( s, layout, layout.first[group], layout.first[group+1], layout.offset[group], v.data() );
    }

private:
    struct Component {
        std::uint32_t overlaps, coefficients; ///< positions of the values for J = low
        std::int16_t low, high; ///< range of J of the state
    };
    /// The components of some blocks; v starts with the component number `start` of the layout
    void add( const State& s, const Basis::Layout& layout, size_t begin, size_t end, size_t start, double* v ) const
    {
        if( begin == end ) return;
        const int M = layout.M, ja = Shell::shells[s.al].getTwo_j(), jb = Shell::shells[s.be].getTwo_j(), Jlow = std::max( std::abs( ja-jb )/2, std::abs( M ) ), Jhigh = (ja+jb)/2;
        const std::vector<double>& R = overlaps[index( s.ta, s.tb, s.al, s.be )];
        std::array<double, 64> coupled;
        for( int J= Jlow; J <= Jhigh; J++ ) coupled[J]= clebsch_doubled( ja, s.ma, jb, s.mb, 2*J, 2*M );
        const size_t l = &layout-basis.layouts.data();
        const Component* next = components[l].data()+first_component[l][begin];
        for( size_t block= begin; block < end; block++ ) {
            const Basis::Block& B = layout.blocks[block];
            for( int t= 0; t < B.rows; t++ ) {
                for( int i= 0; i < B.columns; i++, next++ ) {
                    const Component& c = *next;
                    const double *f = coefficients.data()+c.coefficients-c.low, *r = R.data()+c.overlaps-c.low;
                    double sum= 0.;
                    for( int J= std::max<int>( Jlow, c.low ); J <= std::min<int>( Jhigh, c.high ); J++ ) sum+= coupled[J]*f[J]*r[J];
                    v[B.offset-start+size_t( t )*B.stride+i]= sum;
                }
            }
        }
    }
    int kinds() const { return basis.several? 4 : 1; }
    size_t index( int ta, int tb, int al, int be ) const { return ( size_t( basis.several? ta+2*tb : 0 )*shells+al )*shells+be; }

    const Basis& basis;
    int shells;
    std::vector<double> coefficients;
    std::vector<std::vector<Component>> components; ///< [layout]
    std::vector<std::vector<size_t>> first_component; ///< [layout][block]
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
        const auto position = [&]( const std::array<int, 3>& q ) {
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
                    Wave wave = { states[i], lp, tensor, {}, {} };
                    if( lp == l ) wave.plain.push_back( { position( {{ 0, states[i].n, lp }} ), 1. } );
                    if( tensor != 0. ) {
                        const std::vector<double> c = shifted::tensor_expansion( { states[i].n, l, lp, 1 }, nu );
                        for( size_t n= 0; n < c.size(); n++ ) {
                            if( std::fabs( c[n] )*nu > 1e-13 ) wave.with_tensor.push_back( { position( {{ 1, (int)n, lp }} ), c[n] } );
                        }
                    }
                    waves[S].push_back( wave );
                }
            }
        }
        // f_c R_nl, f_s R_nl and f_t/r^2 R_nl in momentum space: the correlation functions end before CORRELATION_RANGE
        const Nodes r = gauss_legendre( int( 0.55*CORRELATION_RANGE*kappa.x.back() )+60, 0., CORRELATION_RANGE );
        int lmax= 0, nmax= 0;
        for( const Function& f : functions ) {
            nmax= std::max( nmax, f.q[1] );
            lmax= std::max( lmax, f.q[2] );
        }
        for( Function& f : functions ) {
            for( int c= 0; c < ( f.q[0]? 1 : 3 ); c++ ) f.f[c].assign( kappa.x.size(), 0. );
        }
        std::vector<std::array<std::vector<double>, 3>> products( functions.size() ); // [function][as in Function::f][r], empty without correlation function
        for( size_t w= 0; w < functions.size(); w++ ) {
            std::vector<double> R( nmax+1 );
            const std::array<int, 3>& q = functions[w].q;
            for( size_t i= 0; i < r.x.size(); i++ ) {
                const double x = r.x[i];
                oscillator( q[1], q[2], x, nu, R.data() );
                const double c = std::sqrt( 2./M_PI )*r.w[i]*R[q[1]];
                if( q[0] ) products[w][0].push_back( c*tensor_fit( x ) );
                if( !q[0] && s.corr.central ) products[w][1].push_back( c*x*x*( s.central == options::Central::HardCore? min_central_fit_Hard( x ) : min_central_fit_VMC( x ) ) );
                if( !q[0] && s.corr.spinisospin ) products[w][2].push_back( c*x*x*spinisospin_fit( x ) );
            }
        }
        #pragma omp parallel
        {
            std::vector<std::vector<double>> j;
            #pragma omp for schedule( dynamic, 4 )
            for( size_t i= 0; i < kappa.x.size(); i++ ) {
                const double p = kappa.x[i], root = p*std::sqrt( kappa.w[i] );
                bessel_table( lmax, p, r.x, j );
                for( size_t w= 0; w < functions.size(); w++ ) {
                    const std::array<int, 3>& q = functions[w].q;
                    if( !q[0] ) functions[w].f[0][i]= root*wf.bare.get( q[1], q[2], q[2], p );
                    for( int c= 0; c < 3; c++ ) {
                        if( !products[w][c].empty() ) functions[w].f[c][i]= root*dot3( products[w][c], j[q[2]].data() );
                    }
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
     * (4S-3)(4T-3) of the spin-isospin operator. After the tensor operator f_t(r) R_nl(r) = f_t(r)/r^2 sum_n' c_n' R_n'l'(r) with few n', so the functions are
     * f_t/r^2 R_n'l' and all l share those with the same l'.
     */
    struct Function {
        std::array<int, 3> q; ///< tensor (0 or 1), n (n'), orbital angular momentum after the correlation operator
        std::array<std::vector<double>, 3> f; ///< without, with the central, with the spin-isospin function; or only the tensor function [0]
    };
    struct Wave {
        Basis::Relative state;
        int lp; ///< orbital angular momentum after the correlation operator
        double tensor; ///< matrix element of the tensor operator
        std::vector<std::pair<int, double>> plain, with_tensor; ///< index in functions and coefficient
        double spinisospin() const { return (4*state.S-3)*(4*state.T-3); } ///< factor of the spin-isospin function
    };
    static constexpr double CORRELATION_RANGE = 8.; ///< [fm] of the relative coordinate; the correlation functions are negligible beyond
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
        if( !basis.several ) return;
        for( int ML= 0; ML <= basis.Emax; ML++ ) {
            for( int odd= 0; odd < 4; odd++ ) { // parity of e + 2 parity of f
                const int columns = basis.centre_states( ML, odd >> 1, basis.Emax );
                std::vector<double> all( size_t( basis.centre_states( ML, odd & 1, basis.Emax ) )*columns, 0. );
                for( int e= odd & 1; e <= basis.Emax; e+= 2 ) {
                    for( int f= odd >> 1; f <= basis.Emax; f+= 2 ) {
                        const std::vector<double>& m = get( e, f, ML );
                        const size_t rows = basis.centre[e][ML].size(), n = basis.centre[f][ML].size(), row = basis.centre_states( ML, odd & 1, e-2 ), column = basis.centre_states( ML, odd >> 1, f-2 );
                        for( size_t i= 0; i < m.size() && i < rows*n; i++ ) all[( row+i/n )*columns+column+i%n]= m[i];
                    }
                }
                complete.push_back( all );
            }
        }
    }
    /// The matrix [c.m. states of energy e][c.m. states of energy f] for |ML|
    const std::vector<double>& get( int e, int f, int ML ) const { return matrices[position( e, f, ML )]; }
    /// The same for all energies with the parities odd_e and odd_f, in the order of Basis::Matrix. Only with all energies up to Emax
    const std::vector<double>& all( int odd_e, int odd_f, int ML ) const { return complete[ML*4+odd_e+2*odd_f]; }

private:
    size_t position( int e, int f, int ML ) const { return ( size_t( e )*(basis.Emax+1)+f )*(basis.Emax+1)+ML; }
    const Basis& basis;
    std::vector<std::vector<double>> matrices, complete;
};

typedef double Vector __attribute__( ( vector_size( 32 ), aligned( 8 ), may_alias ) ); ///< four numbers, only used by pointer or as a local variable
typedef double Half __attribute__( ( vector_size( 16 ), aligned( 8 ), may_alias ) ); ///< two numbers

/**
 * Several sums with different factors that are made at the same time are stored next to each other, in "lanes": one, or an even number. (A multiple
 * of four would be complete vectors only, but the elements for all lanes are the largest part of the memory.)
 * @param number number of sums @return number of lanes
 */
int number_of_lanes( size_t number ) { return number == 1? 1 : ( number+1 )/2*2; }

/// y[i*lanes + l] += a[i] x[l] for n numbers i. @param n numbers @param lanes see number_of_lanes() @param a, x the factors @param[in,out] y the sums
inline void add_lanes( int n, int lanes, const double* a, const double* x, double* y )
{
    if( lanes == 1 ) {
        #pragma omp simd
        for( int i= 0; i < n; i++ ) y[i]+= a[i]*x[0];
        return;
    }
    if( lanes == 4 ) {
        const Vector v = *reinterpret_cast<const Vector*>( x );
        for( int i= 0; i < n; i++ ) reinterpret_cast<Vector*>( y )[i]+= a[i]*v;
        return;
    }
    const int vectors = lanes/4;
    const bool half = lanes%4 != 0;
    for( int i= 0; i < n; i++, y+= lanes ) {
        for( int l= 0; l < vectors; l++ ) reinterpret_cast<Vector*>( y )[l]+= a[i]*reinterpret_cast<const Vector*>( x )[l];
        if( half ) *reinterpret_cast<Half*>( y+4*vectors )+= a[i]**reinterpret_cast<const Half*>( x+4*vectors );
    }
}

/// y[i][c] += sum_k a[i*row + k*step] x[k*stride + c] for R rows i and 4 C columns c; the sums stay in registers
template <int R, int C> void multiply_block( int depth, const double* a, size_t row, size_t step, const double* x, size_t stride, double* y, size_t ystride )
{
    Vector s[R*C] = {};
    for( int k= 0; k < depth; k++, a+= step, x+= stride ) {
        for( int i= 0; i < R; i++ ) {
            for( int c= 0; c < C; c++ ) s[i*C+c]+= a[i*row]*reinterpret_cast<const Vector*>( x )[c];
        }
    }
    for( int i= 0; i < R; i++ ) {
        for( int c= 0; c < C; c++ ) reinterpret_cast<Vector*>( y+i*ystride )[c]+= s[i*C+c];
    }
}

/**
 * Matrix product y[i][c] += sum_k a[i*row + k*step] x[k*stride + c].
 * @param rows, columns number of i and c
 * @param depth numbers of k for every column, not increasing (the other elements of x are zero)
 * @param a, row, step first matrix and the distances between its elements
 * @param x, stride second matrix, rows of a multiple of four numbers
 * @param[in,out] y, ystride the result; nothing is written beyond the last column
 */
template <class Depth> void multiply( int rows, int columns, const Depth& depth, const double* a, size_t row, size_t step, const double* x, size_t stride, double* y, size_t ystride )
{
    typedef void ( *Kernel )( int, const double*, size_t, size_t, const double*, size_t, double*, size_t );
    static const Kernel wide[4] = { multiply_block<1, 2>, multiply_block<2, 2>, multiply_block<3, 2>, multiply_block<4, 2> };
    static const Kernel narrow[4] = { multiply_block<1, 1>, multiply_block<2, 1>, multiply_block<3, 1>, multiply_block<4, 1> };
    for( int c= 0; c < columns; ) {
        const int left = columns-c, width = left >= 8? 8 : 4, sum = depth( c );
        if( sum <= 0 ) return;
        for( int i= 0; i < rows; i+= 4 ) {
            const int r = std::min( rows-i, 4 );
            if( left >= 4 ) {
                ( left >= 8? wide : narrow )[r-1]( sum, a+i*row, row, step, x+c, stride, y+i*ystride+c, ystride );
            } else {
                double rest[16] = {};
                narrow[r-1]( sum, a+i*row, row, step, x+c, stride, rest, 4 );
                for( int j= 0; j < r; j++ ) {
                    for( int e= 0; e < left; e++ ) y[( i+j )*ystride+c+e]+= rest[j*4+e];
                }
            }
        }
        c+= width;
    }
}

/**
 * The products of two pair states and a c.m. matrix, summed over the c.m. states and over a list of pair states: numbers for every pair of relative states, the bra with S
 * and mj and the ket with Sp and mj-q. Without spin operator S = Sp and q = 0. One (S, Sp, mj) at a time, so that the matrix stays in the cache.
 * For the oscillator; with all energies up to Emax see CompleteProducts.
 */
class RelativeProducts
{
public:
    /// Two pair states, the ket has the projection of the bra minus q
    struct Item {
        const std::vector<double> *bra, *ket;
        const Basis::Layout *bra_layout, *ket_layout;
    };
    /// The rows of a matrix [bra][ket] of relative states: element j of state i, whose energy has the parity p, is [2*i+p][j]
    typedef std::vector<const double*> RelativeMatrix;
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
     * @return the matrix [bra][ket] of the states basis.relative[S][mj+jmax] and basis.relative[Sp][mj-q+jmax], empty if it is zero
     */
    const RelativeMatrix& matrix( int S, int Sp, int mj, int q, const std::vector<Item>& items, const CentreMotion& centre, int limit )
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
        rows.clear();
        for( size_t i= 0; any && i < 2*bra_states.size(); i++ ) rows.push_back( sum.data()+i/2*n );
        return rows;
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
    RelativeMatrix rows;
};

/**
 * The sums of RelativeProducts for pair states with all energies up to Emax, as products of complete matrices, for all nodes x together. The product of the c.m. matrix and the
 * kets is calculated once for all bras: those with S = 0, 1 and, with the projections q of the spin operator, those with different projections of the first nucleon. The c.m.
 * states of several pair states make one long sum. They are sorted by the energy that is left for the relative state, so every relative state needs the first ones of them.
 */
class CompleteProducts
{
public:
    typedef RelativeProducts::RelativeMatrix RelativeMatrix;
    /// Bras with total spin S and projection mj of the relative state: the pair states, one for every ket, with the projection of the ket plus mj minus the one of the ket's relative state
    struct Target {
        size_t total; ///< number of an entry in the call of start() with this S and mj
        int S, mj;
        const PairVectors::State* bras;
    };
    /// An entry of start(): sums with different factors of the matrices of these bras
    struct Bras {
        int S, mj; ///< total spin and projection of the relative states of the bras
        size_t number; ///< of sums
    };
    explicit CompleteProducts( const Basis& basis, const PairVectors& pairs ) : basis( basis ), pairs( pairs ), kets_v( TOGETHER ) {}

    /**
     * Starts sums over several calls of calculate() and add().
     * @param states the sums: the bras, and how many sums with different factors are made at the same time
     * @param Sp, mjk total spin and projection of the relative state of the kets
     * @param nodes number of nodes
     * @param limit for every node the largest energy of the two relative states together; the others are not calculated
     * @param isospins the states that are needed, also by calculate()
     */
    void start( const std::vector<Bras>& states, int Sp, int mjk, int nodes, const std::function<int( int )>& limit, const Isospins& isospins )
    {
        needed= isospins;
        all.resize( states.size() );
        for( size_t t= 0; t < states.size(); t++ ) {
            const std::vector<Basis::Relative>& bras = basis.relative[states[t].S][states[t].mj+basis.jmax];
            Total& total = all[t];
            total.lanes= number_of_lanes( states[t].number );
            total.rows= 2*bras.size();
            total.positions.assign( nodes*total.rows, 0 );
            size_t position= 0;
            for( int node= 0; node < nodes; node++ ) {
                for( int odd= 0; odd <= 1; odd++ ) {
                    if( !Isospins::has( needed.ket, Sp, odd ) ) continue;
                    const int first = basis.start[Sp][mjk+basis.jmax][odd][0];
                    for( size_t i= 0; i < bras.size(); i++ ) {
                        const int columns = basis.end( Sp, mjk, odd, limit( node )-bras[i].e )-first;
                        if( columns <= 0 || !Isospins::has( needed.bra, states[t].S, bras[i].e & 1 ) ) continue;
                        total.positions[node*total.rows+2*i+odd]= std::ptrdiff_t( position )-first;
                        position+= stride( columns );
                    }
                }
            }
            total.size= position;
            total.sums.assign( position*total.lanes, 0. );
        }
    }
    /// After calculate(): adds the matrices of one of its targets. @param target its number @param total number of the entry in the call of start() @param factors for every sum
    void add( size_t target, size_t total, const std::vector<double>& factors )
    {
        Total& to = all[total];
        padded.assign( to.lanes, 0. );
        std::copy( factors.begin(), factors.end(), padded.begin() );
        add_lanes( to.size, to.lanes, sums.data()+offsets[target], padded.data(), to.sums.data() );
    }
    /// @param total number in the call of start() @param node number of the node @return the sums of the matrices of the relative states, in number_of_lanes() lanes
    const RelativeMatrix& matrix( size_t total, int node )
    {
        const Total& from = all[total];
        one_matrix.resize( from.rows );
        for( size_t i= 0; i < from.rows; i++ ) one_matrix[i]= from.sums.data()+from.positions[node*from.rows+i]*from.lanes;
        return one_matrix;
    }

    /**
     * Calculates the sums over the pair states of bra*(c.m. matrix)*ket.
     * @param Sp total spin of the kets
     * @param mjk projection of the relative state of the kets
     * @param number number of pair states
     * @param kets the pair states; the shells of the first nucleon of all of them, and of all bras, are the same
     * @param targets the bras
     * @param centre the c.m. matrices at the nodes
     * @param nodes number of nodes
     * @param limit for every node the largest energy of the two relative states together; the others are not calculated
     */
    void calculate( int Sp, int mjk, int number, const PairVectors::State* kets, const std::vector<Target>& targets, const std::vector<CentreMotion>& centre, int nodes, const std::function<int( int )>& limit )
    {
        const std::vector<Basis::Relative>& ket_states = basis.relative[Sp][mjk+basis.jmax];
        const size_t ket_group = basis.group( Sp, mjk );
        size_t size= 0;
        offsets.clear();
        for( const Target& t : targets ) {
            offsets.push_back( size );
            size+= all[t.total].size;
        }
        sums.assign( size, 0. );
        packed.resize( targets.size() );
        bras_v.resize( targets.size()*TOGETHER );
        for( int begin= 0; begin < number; begin+= TOGETHER ) {
            const int end = std::min( number, begin+TOGETHER );
            for( int i= begin; i < end; i++ ) { // the pair states are made when they are needed
                pairs.get( kets[i], ket_group, kets_v[i-begin] );
                for( size_t t= 0; t < targets.size(); t++ ) pairs.get( targets[t].bras[i], basis.group( targets[t].S, targets[t].mj ), bras_v[t*TOGETHER+i-begin] );
            }
            for( int bra_odd= 0; bra_odd <= 1; bra_odd++ ) {
                int lowest= basis.Emax+1; // energy of the bras
                for( const Target& t : targets ) {
                    const int first = basis.start[t.S][t.mj+basis.jmax][bra_odd][0], last = basis.end( t.S, t.mj, bra_odd, basis.Emax );
                    if( first < last && Isospins::has( needed.bra, t.S, bra_odd ) ) lowest= std::min( lowest, basis.relative[t.S][t.mj+basis.jmax][first].e );
                }
                if( lowest > basis.Emax ) continue;
                const int rows = sort_rows( mjk, begin, end, kets, targets[0].bras, bra_odd, lowest );
                if( rows == 0 ) continue;
                for( size_t t= 0; t < targets.size(); t++ ) pack( targets[t], begin, bra_odd, &bras_v[t*TOGETHER], packed[t] );
                for( int odd= 0; odd <= 1; odd++ ) { // of the kets
                    if( !Isospins::has( needed.ket, Sp, odd ) ) continue;
                    const int first = basis.start[Sp][mjk+basis.jmax][odd][0];
                    int most= 0;
                    for( int i= begin; i < end; i++ ) most= std::max( most, pairs.layout( kets[i] ).matrices[ket_group][odd].columns );
                    for( int node= 0; node < nodes; node++ ) {
                        const int columns = std::min( most, basis.end( Sp, mjk, odd, limit( node )-lowest )-first );
                        if( columns <= 0 ) break;
                        const size_t stride = CompleteProducts::stride( columns );
                        half.assign( rows*stride, 0. );
                        for( int i= begin; i < end; i++ ) {
                            const Basis::Layout& in = pairs.layout( kets[i] );
                            const Basis::Matrix& K = in.matrices[ket_group][odd];
                            const Rows& r = of_item[i-begin];
                            const int wanted = std::min( K.columns, columns );
                            if( wanted <= 0 || r.number == 0 ) continue;
                            one.assign( r.number*stride, 0. );
                            multiply( r.number, wanted, [&]( int c ) { return basis.centre_states( r.ML, K.odd, in.highest-ket_states[first+c].e ); }, centre[node].all( r.odd, K.odd, r.ML ).data(),
                                      basis.centre_states( r.ML, K.odd, basis.Emax ), 1, kets_v[i-begin].data()+( K.offset-in.offset[ket_group] ), K.stride, one.data(), stride );
                            for( int k= 0; k < r.number; k++ ) std::copy_n( one.data()+k*stride, wanted, half.data()+positions[r.first+k]*stride );
                        }
                        for( size_t t= 0; t < targets.size(); t++ ) {
                            const std::vector<Basis::Relative>& bras = basis.relative[targets[t].S][targets[t].mj+basis.jmax];
                            const int first_bra = basis.start[targets[t].S][targets[t].mj+basis.jmax][bra_odd][0];
                            const Total& total = all[targets[t].total];
                            double* sum = sums.data()+offsets[t];
                            for( int i= 0, next= 0; i < packed[t].columns; i= next ) { // the bra states with one energy together
                                const int e = bras[first_bra+i].e, last = std::min( columns, basis.end( Sp, mjk, odd, limit( node )-e )-first );
                                while( next < packed[t].columns && bras[first_bra+next].e == e ) next++;
                                if( last <= 0 ) break;
                                // the rows of one energy have the same length; complete vectors of four numbers, the ones beyond the last column are not used
                                const size_t length = CompleteProducts::stride( basis.end( Sp, mjk, odd, limit( node )-e )-first );
                                multiply( next-i, CompleteProducts::stride( last ), [&]( int ) { return depth[e]; }, packed[t].v.data()+i, 1, packed[t].columns, half.data(), stride,
                                          sum+total.positions[node*total.rows+2*( first_bra+i )+odd]+first, length );
                            }
                        }
                    }
                }
            }
        }
    }

private:
    static constexpr int TOGETHER = 8; ///< number of pair states in one sum: the matrices stay in the cache
    /// c.m. states of one pair state
    struct Rows {
        int ML, odd, number; ///< not negative; parity of the energy
        int first; ///< in positions
    };
    /// Bras of several pair states: [c.m. state][relative state]
    struct Packed {
        int columns = 0;
        std::vector<double> v;
    };

    /// Order of the c.m. states of the bras (sets of_item, positions and depth) @return their number
    int sort_rows( int mjk, int begin, int end, const PairVectors::State* kets, const PairVectors::State* bras, int bra_odd, int lowest )
    {
        of_item.clear();
        left.clear();
        for( int i= begin; i < end; i++ ) {
            const int highest = pairs.layout( bras[i] ).highest, odd = ( highest-bra_odd ) & 1, ML = std::abs( pairs.layout( kets[i] ).M-mjk );
            Rows r = { ML, odd, 0, (int)left.size() };
            for( int f= odd; f <= highest-lowest; f+= 2 ) {
                const int number = f < ML? 0 : basis.centre[f][ML].size();
                r.number+= number;
                left.insert( left.end(), number, highest-f );
            }
            of_item.push_back( r );
        }
        depth.assign( basis.Emax+2, 0 ); // number of states with at least this energy left for the relative one
        for( const int e : left ) depth[e]++;
        for( int e= basis.Emax; e >= 0; e-- ) depth[e]+= depth[e+1];
        next= depth;
        positions.resize( left.size() );
        for( size_t k= 0; k < left.size(); k++ ) positions[k]= next[left[k]+1]++;
        return left.size();
    }
    void pack( const Target& target, int begin, int bra_odd, const std::vector<double>* v, Packed& p ) const
    {
        const size_t group = basis.group( target.S, target.mj );
        p.columns= 0;
        if( !Isospins::has( needed.bra, target.S, bra_odd ) ) return;
        for( size_t i= 0; i < of_item.size(); i++ ) p.columns= std::max( p.columns, pairs.layout( target.bras[begin+i] ).matrices[group][bra_odd].columns );
        p.v.assign( left.size()*p.columns, 0. );
        for( size_t i= 0; i < of_item.size(); i++ ) {
            const Basis::Layout& layout = pairs.layout( target.bras[begin+i] );
            const Basis::Matrix& B = layout.matrices[group][bra_odd];
            for( int k= 0; k < std::min( B.rows, of_item[i].number ) && B.columns > 0; k++ ) std::copy_n( v[i].data()+( B.offset-layout.offset[group] )+size_t( k )*B.stride, B.columns, p.v.data()+size_t( positions[of_item[i].first+k] )*p.columns );
        }
    }

    /// @return the number of columns, rounded up to complete vectors
    static size_t stride( int columns ) { return ( columns+3 )/4*4; }

    /// Sums over several calls of calculate(), only the elements that are needed, one node after the other
    struct Total {
        int lanes = 1; ///< number_of_lanes()
        size_t rows = 0, size = 0; ///< two rows for every bra, one for each parity of the kets; number of elements
        std::vector<std::ptrdiff_t> positions; ///< [node*rows + row] of the element with column 0 (which may be outside)
        std::vector<double> sums; ///< [element][lane]
    };
    std::vector<Total> all;
    std::vector<double> padded; ///< factors for all lanes
    Isospins needed;

    const Basis& basis;
    const PairVectors& pairs;
    std::vector<std::vector<double>> kets_v, bras_v; ///< components of the pair states: [state], [target*TOGETHER + state]
    std::vector<size_t> offsets; ///< [target]: position in sums
    RelativeMatrix one_matrix;
    std::vector<double> sums, half, one;
    std::vector<Packed> packed; ///< [target]
    std::vector<Rows> of_item;
    std::vector<int> left, depth, next, positions; ///< energy left for the relative state, and position in the sorted order, of every c.m. state
};

/**
 * The integrals of two radial functions and a Bessel function for all x, shared by the operators with and without spin. First the numbers that are needed are asked for with
 * add() and value(), then calculate() makes them all.
 */
class RadialIntegrals
{
public:
    /// @param a, b radial functions, a tensor function comes last @param u multipole @return number of the integral
    int add( int a, int b, int u )
    {
        const auto found = numbers.insert( {{{ a, b, u }}, (int)radial.size() } );
        if( found.second ) radial.push_back( { a, b, u } );
        umax= std::max( umax, u );
        return found.first->second;
    }
    /**
     * @param i number of the integral
     * @param slot which of the products of the functions, see RelativeIntegrals::Column
     * @param ga, gb factors of the spin-isospin operator, zero if they are not in the value
     * @return position in values()
     */
    size_t value( int i, int slot, int ga, int gb ) { return known.insert( { {{ i, slot, ga, gb }}, known.size() } ).first->second; }
    /// @return number of the integrals that add() knows
    size_t size() const { return radial.size(); }

    /**
     * Calculates all values.
     * @param waves the wave functions
     * @param x the values of x
     */
    void calculate( const Waves& waves, const std::vector<double>& x)
    {
        const size_t groups = ( x.size()+XVALUES-1 )/XVALUES;
        table.assign( groups*known.size(), XVector{} );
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
                        table[group*known.size()+value.second][ix-group*XVALUES]= y;
                    }
                }
            }
        }
    }
    /// @param group the group of x: XVALUES*group, ... @return the values that belong to RelativeIntegrals::Column::position
    const XVector* values( size_t group ) const { return table.data()+group*known.size(); }

private:
    static constexpr int PRODUCTS = 6; ///< products of the functions of a and b
    struct Radial {
        int a, b, u;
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

    std::map<std::array<int, 3>, int> numbers;
    std::vector<Radial> radial;
    int umax = 0;
    std::map<std::array<int, 4>, size_t> known; ///< [integral, slot, factors]: position, in the order in which they were asked for
    std::vector<XVector> table; ///< [group of x][position]
};

/**
 * The relative part of the operator, correlated minus uncorrelated: all different radial integrals. An element between the states a and b (before the correlation operator)
 * with projection mj is sum_u (-1)^(ja-mj) (ja u jb; -mj 0 mj) D_abu(x), so the pair states are needed only in the sums over mj with this 3j symbol. With the spin
 * operator it is sum_uk (-1)^(ja-mj) (ja k jb; -mj q mj-q) <u 0 1 q|k q> D_abuk(x), and the sum over q is done together with the one over mj. The integrals are sorted by the class of a and b, T(a) + 2 T(b) + 4 (parity of the
 * relative energies), and then by the energy of a and b. If the pairs are not ordered, T(a) != T(b) has T(a) = 0.
 */
class RelativeIntegrals
{
public:
    /**
     * The element <a|b> of a matrix of RelativeProducts: it is multiplied with (-1)^(ja-mj) (ja k jb; -mj q mj-q) <u 0 1 q|k q> and added to the reduced elements (a, b, u, k), one
     * for every integral D. These coefficients are the same for all states with ja, jb and the same list of u and k.
     */
    struct Place {
        std::uint16_t row, column; ///< of <a|b> in RelativeProducts::RelativeMatrix
        std::uint16_t row_t, column_t; ///< of <b|a>, the same if it is not needed
        std::uint32_t reduced; ///< position of the first (u, k)
        std::uint8_t energy, kind; ///< of a and b together; class
        std::uint32_t threej : 24, count : 7, negative : 1; ///< first coefficient, number of (u, k), sign of <b|a> relative to <a|b>
    };
    static constexpr int CLASSES = 8;
    static constexpr size_t BLOCK = 256; ///< number of radial integrals that are summed together

    RelativeIntegrals( const Basis& basis, const Waves& waves, const std::vector<WavePair>& pairs, const SpinOperator& spin, RadialIntegrals& radials )
        : radials( radials ), rank( spin.rank ), jmax( basis.jmax )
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
        std::vector<Use> uses; // of the integrals D, whose numbers are those of the reduced elements
        std::vector<std::uint16_t> kinds, energies; // of the integrals D: class; quanta of a and b together
        typedef std::vector<std::array<int, 2>> Multipoles; // u, k
        std::map<std::pair<std::array<int, 4>, Multipoles>, size_t> known_threej; // q, ja, jb, mj
        for( size_t begin= 0, end; begin < order.size(); begin= end ) { // the integrals of one pair of states (a, b)
            const Key& key = order[begin].second;
            const int S = key[0], ia = key[1], Sp = key[2], ib = key[3], kind = order[begin].first[0], energy = order[begin].first[1];
            const Basis::Relative &a = basis.relative[S][basis.jmax][ia], &b = basis.relative[Sp][basis.jmax][ib];
            Multipoles multipoles;
            for( end= begin; end < order.size() && std::equal( key.begin(), key.begin()+4, order[end].second.begin() ); end++ ) {
                multipoles.push_back( {{ order[end].second[4], order[end].second[5] }} );
                for( const std::array<int, 2>& use : found[order[end].second] ) {
                    const WavePair& pair = pairs[use[0]];
                    const double orders = !spin.ordered && ia == ib && pair.a != pair.b? 2. : 1.; // two partial waves of the same state: both orders belong to the same element
                    add_uses( waves, waves.waves[S][pair.a], waves.waves[Sp][pair.b], order[end].second[4], end, orders*pair.multipoles[use[1]].factor, uses );
                }
                kinds.push_back( kind );
                energies.push_back( energy );
            }
            if( multipoles.size() > 127 || energy > 255 ) throw Error( "SpectatorDensity: too many multipoles" );
            const double transposed = ia == ib || spin.ordered? 0. : sign( a.l+b.l );
            for( int q= -rank; q <= rank; q++ ) {
                for( int mj= std::max( -a.j, q-b.j ); mj <= std::min( a.j, q+b.j ); mj++ ) {
                    const auto place = [&]( const Basis::Relative& s, int m ) {
                        const std::vector<Basis::Relative>& list = basis.relative[s.S][m+basis.jmax];
                        return size_t( std::find_if( list.begin(), list.end(), [&]( const Basis::Relative& x ) { return x.n == s.n && x.l == s.l && x.j == s.j; } )-list.begin() );
                    };
                    const auto coefficients = known_threej.insert( { { {{ q, a.j, b.j, mj }}, multipoles }, threej.size() } );
                    if( coefficients.second ) {
                        for( const std::array<int, 2>& m : multipoles ) {
                            threej.push_back( sign( a.j-mj )*threej::local().get( 2*a.j, 2*m[1], 2*b.j, -2*mj, 2*q, 2*(mj-q) )*( rank == 0? 1. : clebsch( m[0], 0, 1, q, m[1], q ) ) );
                        }
                    }
                    const size_t at_a = place( a, mj ), at_b = place( b, mj-q );
                    const std::uint16_t row = 2*at_a+( b.e & 1 ), row_t = 2*at_b+( a.e & 1 );
                    places[q+1][group( S, Sp, mj )].push_back( { row, std::uint16_t( at_b ), transposed != 0.? row_t : row, std::uint16_t( transposed != 0.? at_a : at_b ), std::uint32_t( begin ), std::uint8_t( energy ), std::uint8_t( kind ), std::uint32_t( coefficients.first->second ),
                                                                 std::uint32_t( multipoles.size() ), transposed < 0. } );
                }
            }
            reduced_end[kind][energy]= end;
        }
        nreduced= order.size();
        for( std::vector<std::vector<Place>>& all : places ) {
            for( std::vector<Place>& list : all ) std::stable_sort( list.begin(), list.end(), []( const Place& x, const Place& y ) { return x.energy < y.energy; } );
        }
        // the columns of every class, by class and energy, and the matrix from the reduced elements to them. A function after the tensor operator belongs to
        // states of different energies: the energy of a column is the lowest one, which has the largest number of oscillator functions of x
        // The numbers of a column are packed into one, because there are millions of uses: class | energy | type | radial integral | factors
        struct Packed {
            enum { ENERGY = 45 }; // first bit of the energy (8 bits), the class is above it
            static std::uint64_t column( int kind, const Use& u ) // without the energy
            {
                return std::uint64_t( kind ) << 53 | std::uint64_t( u.type ) << 42 | std::uint64_t( u.radial ) << 13 | std::uint64_t( u.g[0]+3 ) << 5 | std::uint64_t( u.g[1]+3 );
            }
            static int kind( std::uint64_t order ) { return order >> 53; }
            static int energy( std::uint64_t order ) { return order >> ENERGY & 255; }
            static std::uint64_t run( std::uint64_t order ) { return order >> 42; } // class, energy and type
        };
        if( radials.size() >> 29 || 2*basis.Emax > 255 ) throw Error( "SpectatorDensity: too many radial integrals" );
        std::vector<std::pair<std::uint64_t, std::uint32_t>> sorted; // column and number of the use
        for( size_t i= 0; i < uses.size(); i++ ) sorted.push_back( { Packed::column( kinds[uses[i].entry], uses[i] ), std::uint32_t( i ) } );
        std::sort( sorted.begin(), sorted.end() );
        struct Group { // the uses of a column
            std::uint64_t order;
            size_t begin, end;
        };
        std::vector<Group> groups;
        for( size_t begin= 0, end; begin < sorted.size(); begin= end ) {
            int lowest= energies[uses[sorted[begin].second].entry];
            for( end= begin; end < sorted.size() && sorted[end].first == sorted[begin].first; end++ ) lowest= std::min<int>( lowest, energies[uses[sorted[end].second].entry] );
            groups.push_back( { sorted[begin].first | std::uint64_t( lowest ) << Packed::ENERGY, begin, end } );
        }
        std::sort( groups.begin(), groups.end(), []( const Group& x, const Group& y ) { return x.order < y.order; } );
        first.fill( 0 );
        first_reduced.fill( 0 );
        for( int c= 0; c < CLASSES; c++ ) { // the reduced elements are in the order of the classes and the energies, too
            for( size_t e= 0; e < reduced_end[c].size(); e++ ) reduced_end[c][e]= std::max( reduced_end[c][e], e == 0? first_reduced[c] : reduced_end[c][e-1] );
            first_reduced[c+1]= reduced_end[c].back();
        }
        for( size_t i= 0; i < groups.size(); i++ ) {
            const Group& group = groups[i];
            const Use& one = uses[sorted[group.begin].second];
            const int kind = Packed::kind( group.order ), energy = Packed::energy( group.order );
            columns.push_back( { energy, one.type, one.radial, one.g, {} } );
            first_weight.push_back( weight_element.size() );
            for( int c= kind+1; c <= CLASSES; c++ ) first[c]= columns.size();
            if( i == 0 || Packed::run( group.order ) != Packed::run( groups[i-1].order ) || columns.size()-runs.back().begin > BLOCK ) runs.push_back( { columns.size()-1, 0, kind, energy, one.type } );
            runs.back().end= columns.size();
            for( size_t j= group.begin; j < group.end; j++ ) {
                const Use& use = uses[sorted[j].second];
                const auto same = std::find( weight_element.begin()+first_weight.back(), weight_element.end(), std::uint32_t( use.entry ) );
                if( same != weight_element.end() ) {
                    weight_factor[same-weight_element.begin()]+= use.factor;
                } else {
                    weight_element.push_back( use.entry );
                    weight_energy.push_back( energies[use.entry] );
                    weight_factor.push_back( use.factor );
                }
            }
        }
        first_weight.push_back( weight_element.size() );
        for( Column& column : columns ) { // the positions of the values are in the order of the columns
            for( int slot= 0; slot < slots( column.type ); slot++ ) {
                const bool both = column.type == 0 && slot > 0;
                column.position[slot]= radials.value( column.radial, slot, both? column.g[0] : 0, both? column.g[1] : 0 );
            }
        }
        if( threej.size() >> 24 || 2*jmax+3 > 127 ) throw Error( "SpectatorDensity: too many relative states" );
    }

    /// The values that belong to Column::position
    RadialIntegrals& radials;
    /// Number of columns
    size_t size() const { return columns.size(); }
    /// Number of reduced elements (a, b, u, k), and of the integrals D
    size_t reduced_size() const { return nreduced; }
    /// The reduced elements at the nodes x: [class] number that is subtracted from the number of an element to get its position
    typedef std::array<std::ptrdiff_t, CLASSES> Shift;
    /// Reduced elements, several sums with different factors at the same time
    struct Output {
        size_t number; ///< of sums
        const double* factors; ///< [sum]
        double* values; ///< [position of the element][sum]
        size_t stride; ///< distance between two elements
    };
    /**
     * The sums over mj of products of pair states.
     * @param products workspace
     * @param q projection of the spin operator
     * @param items the pair states
     * @param centre the c.m. matrices
     * @param limit only elements with at most this energy of a and b together
     * @param shift positions of the elements
     * @param[in,out] out the elements (a, b, u, k) are added
     */
    void project( RelativeProducts& products, int q, const std::vector<RelativeProducts::Item>& items, const CentreMotion& centre, int limit, const Shift& shift, const Output& out ) const
    {
        for( int S= 0; S <= 1; S++ ) {
            for( int Sp= 0; Sp <= 1; Sp++ ) {
                for( int mj= -jmax; mj <= jmax; mj++ ) {
                    if( !connected( S, Sp, mj, q, limit ) ) continue;
                    const RelativeProducts::RelativeMatrix& m = products.matrix( S, Sp, mj, q, items, centre, limit );
                    if( !m.empty() ) project( S, Sp, mj, q, m, limit, shift, out );
                }
            }
        }
    }
    /// @return true if there are elements between relative states with S, mj and Sp, mj-q and at most this energy together
    bool connected( int S, int Sp, int mj, int q, int limit ) const
    {
        const std::vector<Place>& list = places[q+1][group( S, Sp, mj )];
        return !list.empty() && list[0].energy <= limit;
    }
    /// The same for one matrix m of RelativeProducts or CompleteProducts
    void project( int S, int Sp, int mj, int q, const RelativeProducts::RelativeMatrix& m, int limit, const Shift& shift, const Output& out, const Isospins& isospins = Isospins() ) const
    {
        for( const Place& p : places[q+1][group( S, Sp, mj )] ) {
            if( p.energy > limit ) break;
            if( !isospins.has( p.kind ) ) continue;
            double value= m[p.row][p.column];
            if( p.row_t != p.row || p.column_t != p.column ) value+= p.negative? -m[p.row_t][p.column_t] : m[p.row_t][p.column_t];
            if( value == 0. ) continue;
            const double* t = threej.data()+p.threej;
            double* y = out.values+( std::ptrdiff_t( p.reduced )-shift[p.kind] )*std::ptrdiff_t( out.stride );
            if( out.stride == 1 ) { // one sum
                const double c = value*out.factors[0];
                #pragma omp simd
                for( unsigned k= 0; k < p.count; k++ ) y[k]+= c*t[k];
                continue;
            }
            for( unsigned k= 0; k < p.count; k++, y+= out.stride ) {
                const double c = value*t[k];
                #pragma omp simd
                for( size_t i= 0; i < out.number; i++ ) y[i]+= c*out.factors[i];
            }
        }
    }
    /**
     * The same for a matrix of CompleteProducts, all sums at the same time.
     * @param lanes of the matrix and of the elements, number_of_lanes()
     * @param[in,out] out [position of the element][lane] the elements (a, b, u, k) are added
     */
    void project( int S, int Sp, int mj, int q, const RelativeProducts::RelativeMatrix& m, int lanes, int limit, const Shift& shift, double* out, const Isospins& isospins ) const
    {
        if( lanes == 1 ) {
            const double one = 1.;
            project( S, Sp, mj, q, m, limit, shift, { 1, &one, out, 1 }, isospins );
            return;
        }
        std::array<double, 64> sum;
        if( lanes > (int)sum.size() ) throw Error( "SpectatorDensity: too many multipoles of the spectator" );
        for( const Place& p : places[q+1][group( S, Sp, mj )] ) {
            if( p.energy > limit ) break;
            if( !isospins.has( p.kind ) ) continue;
            const double* value = m[p.row]+size_t( p.column )*lanes;
            if( p.row_t != p.row || p.column_t != p.column ) {
                const double *other = m[p.row_t]+size_t( p.column_t )*lanes, c = p.negative? -1. : 1.;
                #pragma omp simd
                for( int l= 0; l < lanes; l++ ) sum[l]= value[l]+c*other[l];
                value= sum.data();
            }
            add_lanes( p.count, lanes, threej.data()+p.threej, value, out+( std::ptrdiff_t( p.reduced )-shift[p.kind] )*lanes );
        }
    }
    /// Where the coefficients of the reduced elements of one class and energy are: the element number i has count numbers from (i-first)*count+offset on
    struct Elements {
        size_t first, end, offset;
        int count;
    };
    /**
     * From the reduced elements to the factors of the radial integrals. An integral D is a sum of radial integrals, so sum_i D_i(x) V_i is a sum over the radial
     * integrals and the integrals D are never calculated. Several numbers per element at the same time: the coefficients of the oscillator functions of x.
     * @param begin, end columns of the same class and energy
     * @param N numbers per column, at least those of the elements
     * @param elements [energy] position of the reduced elements of this class
     * @param reduced the reduced elements
     * @param[in,out] out [column][N] the factors of the radial integrals are added
     */
    void add_integrals( size_t begin, size_t end, int N, const std::vector<Elements>& elements, const double* reduced, double* out ) const
    {
        for( size_t i= begin; i < end; i++, out+= N ) {
            for( size_t k= first_weight[i]; k < first_weight[i+1]; k++ ) {
                const Elements& e = elements[weight_energy[k]];
                const double w = weight_factor[k], *in = reduced+e.offset+( weight_element[k]-e.first )*e.count;
                #pragma omp simd
                for( int n= 0; n < e.count; n++ ) out[n]+= w*in[n];
            }
        }
    }

    /**
     * The same for several sums at the same time: the list of the weights, which does not fit into the cache, is read once.
     * @param lanes number_of_lanes() of reduced: [number][lane]
     * @param out [sum] as above
     */
    void add_integrals( size_t begin, size_t end, int N, const std::vector<Elements>& elements, const double* reduced, int lanes, const std::vector<double*>& out ) const
    {
        constexpr int LARGEST = 512;
        Vector sum[LARGEST];
        const int used = ( N*lanes+3 )/4;
        if( used > LARGEST ) throw Error( "SpectatorDensity: too many oscillator functions" );
        double* values = reinterpret_cast<double*>( sum );
        for( size_t i= begin; i < end; i++ ) {
            std::fill_n( sum, used, Vector{} );
            for( size_t k= first_weight[i]; k < first_weight[i+1]; k++ ) {
                const Elements& e = elements[weight_energy[k]];
                const double w = weight_factor[k], *in = reduced+( e.offset+( weight_element[k]-e.first )*e.count )*lanes;
                const int number = e.count*lanes, vectors = number/4;
                for( int n= 0; n < vectors; n++ ) sum[n]+= w*reinterpret_cast<const Vector*>( in )[n];
                if( number%4 != 0 ) *reinterpret_cast<Half*>( values+4*vectors )+= w**reinterpret_cast<const Half*>( in+4*vectors );
            }
            for( size_t l= 0; l < out.size(); l++ ) {
                double* y = out[l]+( i-begin )*N;
                for( int n= 0; n < N; n++ ) y[n]+= sum[( n*lanes+l )/4][( n*lanes+l )%4];
            }
        }
    }

    /**
     * Two radial functions and a multipole for one class: the radial integrals with the different correlation functions, which have the same weights. The types are no
     * tensor function (0: the terms c, s and cs), one (1: b t, c t and s t) and two (2: t t).
     */
    struct Column {
        int energy, type; ///< quanta of a and b together
        int radial;
        std::array<std::int8_t, 2> g; ///< see Use
        std::array<std::uint32_t, 3> position; ///< [slot] in values()
        /// @param slot number of the integral @return factor of the value
        double factor( int slot ) const { return type == 1 && slot == 2? g[0] : 1.; }
    };
    /// @param type type of a column @return number of its integrals
    static int slots( int type ) { return type == 2? 1 : 3; }
    /// @param type type of a column @param slot number of the integral @return term of the correlated part
    static int part( int type, int slot ) { return 2*slot+( type > 0 ); }
    std::vector<Column> columns; ///< sorted by class, energy and type
    /// Consecutive columns (at most BLOCK) of the same class, energy and type
    struct Run {
        size_t begin, end;
        int kind, energy, type;
    };
    std::vector<Run> runs;
    std::array<size_t, CLASSES+1> first; ///< first column of every class
    std::array<size_t, CLASSES+1> first_reduced; ///< first reduced element of every class
    std::array<std::vector<size_t>, CLASSES> reduced_end; ///< [e]: end of the reduced elements with at most this energy of a and b together

private:
    /**
     * Term of an integral D (entry): factor times the integrals of a Column. With one tensor function s t has the spin-isospin factor g[0] of the other state, without they
     * are the terms c, s and cs with the factors g of a and b, which are the same for all states of a class: T and l fix S.
     */
    struct Use {
        int radial;
        std::uint32_t entry;
        std::array<std::int8_t, 2> g; ///< 0 if not needed
        std::int8_t type;
        double factor;
    };

    /// The radial integrals of two waves with the matrix elements of the operators: c times correlated minus uncorrelated belongs to the entry
    void add_uses( const Waves& waves, const Waves::Wave& A, const Waves::Wave& B, int u, std::uint32_t entry, double c, std::vector<Use>& uses )
    {
        for( const int with : { 0, 1 } ) { // tensor function in the first, in the second
            for( const int in : { 0, 1 } ) {
                for( const auto& of_a : with? A.with_tensor : A.plain ) {
                    for( const auto& of_b : in? B.with_tensor : B.plain ) {
                        int a = of_a.first, b = of_b.first;
                        int ga = std::lround( A.spinisospin() ), gb = std::lround( B.spinisospin() );
                        if( waves.functions[a].q > waves.functions[b].q ) { // the integrals are symmetric
                            std::swap( a, b );
                            std::swap( ga, gb );
                        }
                        const int r = radials.add( a, b, u );
                        const double w = c*( with? A.tensor : 1. )*( in? B.tensor : 1. )*of_a.second*of_b.second;
                        if( with && in ) {
                            uses.push_back( { r, entry, {}, 2, w } );
                        } else if( with || in ) {
                            uses.push_back( { r, entry, {{ std::int8_t( ga ), 0 }}, 1, w } );
                        } else {
                            uses.push_back( { r, entry, {{ std::int8_t( ga ), std::int8_t( gb ) }}, 0, w } );
                        }
                    }
                }
            }
        }
    }

    size_t group( int S, int Sp, int mj ) const { return size_t( 2*S+Sp )*(2*jmax+1)+mj+jmax; }

    int rank, jmax;
    size_t nreduced = 0;
    std::array<std::vector<std::vector<Place>>, 3> places; ///< [q+1][group( S, Sp, mj )]
    std::vector<double> threej; ///< the coefficients of Place
    // the matrix from the reduced elements to the columns, sorted by column: read once for every row of FourierSums, so its numbers are stored without gaps
    std::vector<std::uint32_t> weight_element; ///< number of the reduced element
    std::vector<std::uint16_t> weight_energy; ///< its energy
    std::vector<double> weight_factor;
    std::vector<size_t> first_weight; ///< [column], one more at the end
};

/**
 * sum[j] = sum_e V[j][e*stride] R[e] over some radial integrals, for P sets of numbers and XVALUES values of x together. The sums stay in registers.
 * @param count number of e
 * @param V the first numbers of the sets
 * @param stride distance between the numbers of two integrals
 * @param R values of the radial integrals
 * @param[out] sum the results
 */
template <int P> void sum_products( size_t count, const double* const* V, size_t stride, const XVector* R, XVector* sum )
{
    XVector s[P] = {};
    std::array<const double*, P> v;
    std::copy( V, V+P, v.begin() );
    for( size_t e= 0; e < count; e++ ) {
        for( int j= 0; j < P; j++ ) s[j]+= v[j][e*stride]*R[e];
    }
    for( int j= 0; j < P; j++ ) sum[j]= s[j];
}

/// The same for any number of sets
void sum_products( size_t count, const std::vector<const double*>& V, size_t stride, const XVector* R, std::vector<XVector>& sum )
{
    typedef void ( *Kernel )( size_t, const double* const*, size_t, const XVector*, XVector* );
    static const int TOGETHER = 6; // two registers of four numbers each for the sums, of 16
    static const Kernel kernels[TOGETHER] = { sum_products<1>, sum_products<2>, sum_products<3>, sum_products<4>, sum_products<5>, sum_products<6> };
    sum.resize( V.size() );
    for( size_t j= 0; j < V.size(); j+= TOGETHER ) kernels[std::min<size_t>( V.size()-j, TOGETHER )-1]( count, V.data()+j, stride, R, sum.data()+j );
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

    /// Starts new sums without rows. @param largest largest energy of bra and ket together @param isospins the classes that are needed
    void start( int largest, const Isospins& isospins = Isospins() )
    {
        needed_isospins= isospins;
        Etot= largest;
        rows= 0;
        std::vector<double>().swap( V ); // tens of MB in every object, which are not needed until the next rows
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
        size_t largest_class= 0;
        for( int c= 0; c < RelativeIntegrals::CLASSES; c++ ) {
            const std::vector<size_t>& ends = integrals.reduced_end[c];
            elements[c].clear();
            size_t numbers= 0;
            for( size_t e= 0; e < ends.size(); e++ ) {
                elements[c].push_back( { e == 0? integrals.first_reduced[c] : ends[e-1], ends[e], numbers, std::max( 0, terms( c, e ) ) } );
                numbers+= ( elements[c][e].end-elements[c][e].first )*elements[c][e].count;
            }
            largest_class= std::max( largest_class, numbers );
        }
        expanded.resize( largest_class );
        // the reduced elements at the few values of x: for every node those of low energy, see Expansion::limit()
        needed.clear();
        nneeded= 0;
        for( int i= 0; i < ex.nfew && Expansion::limit( Etot, i ) >= 0; i++ ) {
            needed.push_back( {} );
            for( int c= 0; c < RelativeIntegrals::CLASSES; c++ ) {
                const std::vector<size_t>& ends = integrals.reduced_end[c];
                const size_t begin = integrals.first_reduced[c], end = needed_isospins.has( c )? ends[std::min<size_t>( Expansion::limit( Etot, i ), ends.size()-1 )] : begin;
                needed[i][c]= std::ptrdiff_t( begin )-std::ptrdiff_t( nneeded );
                nneeded+= end-begin;
            }
        }
    }
    /// @return number of the reduced elements for all nodes, as add() expects them
    size_t elements_size() const { return nneeded; }
    /// @return after start(), for every node of the few values of x (those that are needed at all) the positions of the elements
    const std::vector<RelativeIntegrals::Shift>& nodes() const { return needed; }
    /// @param number number of new rows @return the first of them
    size_t append( size_t number )
    {
        const size_t first = rows;
        rows+= number;
        V.resize( rows*size, 0. );
        return first;
    }
    /// @return number of rows since start()
    size_t number() const { return rows; }
    /// @return true if start() was called with these arguments
    bool started( int largest, const Isospins& isospins ) const { return Etot == largest && needed_isospins == isospins; }
    /// Starts new sums of the same kind
    void restart() { start( Etot, needed_isospins ); }
    /**
     * @return enough rows for one sum(). It reads the table of the radial integrals, hundreds of MB for a nucleus without oscillator functions, so the time is
     * that of the memory unless several rows share it.
     */
    bool full() const { return rows*size >= 4000000; }
    /**
     * Adds to a row.
     * @param row the row
     * @param reduced the reduced elements at the few values of x, at the positions of nodes()
     * @param stride distance between two elements
     */
    void add( size_t row, const double* reduced, size_t stride = 1 )
    {
        size_t level= 0;
        for( int c= 0; c < RelativeIntegrals::CLASSES; c++ ) {
            if( !needed_isospins.has( c ) ) continue;
            std::fill( expanded.begin(), expanded.end(), 0. );
            for( const RelativeIntegrals::Elements& part : elements[c] ) {
                const int N = part.count;
                if( N == 0 || part.end == part.first ) continue;
                const double* matrix = ex.from_nodes[odd( c )][N-1].data();
                for( int i= 0; i < N; i++ ) {
                    const double *in = reduced+( std::ptrdiff_t( part.first )-needed[i][c] )*std::ptrdiff_t( stride ), *m = matrix+i*N;
                    double* out = expanded.data()+part.offset;
                    for( size_t e= 0; e < part.end-part.first; e++, out+= N ) {
                        const double value = in[e*stride];
                        #pragma omp simd
                        for( int n= 0; n < N; n++ ) out[n]+= value*m[n];
                    }
                }
            }
            for( ; level < levels.size() && levels[level].kind == c; level++ ) {
                const Level& l = levels[level];
                integrals.add_integrals( l.begin, l.end, l.N, elements[c], expanded.data(), V.data()+row*size+l.offset );
            }
        }
    }
    /**
     * Adds to several rows.
     * @param row the first row
     * @param step distance between the rows
     * @param number number of rows
     * @param reduced the reduced elements [position][lane], number_of_lanes( number ) lanes
     * @param several work space, one for all objects of a thread because it is large
     */
    void add_rows( size_t row, size_t step, size_t number, const double* reduced, std::vector<double>& several )
    {
        const int lanes = number_of_lanes( number );
        if( lanes == 1 ) {
            add( row, reduced );
            return;
        }
        std::vector<double*> out( number );
        size_t level= 0;
        for( int c= 0; c < RelativeIntegrals::CLASSES; c++ ) {
            if( !needed_isospins.has( c ) ) continue;
            size_t numbers= 0;
            for( const RelativeIntegrals::Elements& part : elements[c] ) numbers+= ( part.end-part.first )*part.count;
            several.assign( numbers*lanes, 0. );
            for( const RelativeIntegrals::Elements& part : elements[c] ) {
                const int N = part.count;
                if( N == 0 || part.end == part.first ) continue;
                const double* matrix = ex.from_nodes[odd( c )][N-1].data();
                for( int i= 0; i < N; i++ ) {
                    const double* in = reduced+( std::ptrdiff_t( part.first )-needed[i][c] )*lanes;
                    double* y = several.data()+part.offset*lanes;
                    for( size_t e= 0; e < part.end-part.first; e++, in+= lanes, y+= size_t( N )*lanes ) add_lanes( N, lanes, matrix+i*N, in, y );
                }
            }
            for( ; level < levels.size() && levels[level].kind == c; level++ ) {
                const Level& l = levels[level];
                for( size_t k= 0; k < number; k++ ) out[k]= V.data()+( row+k*step )*size+l.offset;
                integrals.add_integrals( l.begin, l.end, l.N, elements[c], several.data(), lanes, out );
            }
        }
    }
    /// Does the sums over the integrals, in runs of integrals and groups of x that stay in the cache
    void sum()
    {
        const size_t number = ex.groups*XVALUES;
        result.assign( rows*parts*number, Classes{} );
        for( size_t r= 0; r < integrals.runs.size(); r++ ) {
            const RelativeIntegrals::Run& run = integrals.runs[r];
            const int N = terms( run.kind, run.energy ), slots = RelativeIntegrals::slots( run.type );
            if( N <= 0 ) continue;
            const size_t count = run.end-run.begin;
            sets.clear();
            for( size_t row= 0; row < rows; row++ ) {
                for( int n= 0; n < N; n++ ) sets.push_back( V.data()+row*size+offset[r]+n );
            }
            values_of_run.resize( count );
            for( size_t group= 0; group < ex.groups; group++ ) {
                const XVector *all = integrals.radials.values( group ), *functions = &ex.at_x[odd( run.kind )][group*ex.nfew];
                for( int first= 0; first < slots; first+= parts > 1? 1 : slots ) { // without split all integrals of a column together
                    const int part = parts > 1? RelativeIntegrals::part( run.type, first ) : 0;
                    for( size_t e= 0; e < count; e++ ) {
                        const RelativeIntegrals::Column& column = integrals.columns[run.begin+e];
                        values_of_run[e]= column.factor( first )*all[column.position[first]];
                        for( int slot= first+1; slot < slots && parts == 1; slot++ ) values_of_run[e]+= column.factor( slot )*all[column.position[slot]];
                    }
                    sum_products( count, sets, N, values_of_run.data(), of_sets );
                    for( size_t row= 0; row < rows; row++ ) {
                        XVector sum = {};
                        for( int n= 0; n < N; n++ ) sum+= of_sets[row*N+n]*functions[n];
                        for( int i= 0; i < XVALUES; i++ ) result[( row*parts+part )*number+group*XVALUES+i][run.kind]+= sum[i];
                    }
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
    int terms( int kind, int energy ) const { return energy > Etot-odd( kind ) || !needed_isospins.has( kind )? 0 : std::min( ex.nfew, ( Etot-odd( kind )-energy )/2+1 ); }

    int parts, Etot = 0;
    Isospins needed_isospins;
    size_t rows = 0, size = 0;
    std::vector<Level> levels;
    std::vector<size_t> offset; ///< [run]: position in a row of V
    std::array<std::vector<RelativeIntegrals::Elements>, RelativeIntegrals::CLASSES> elements; ///< [class][energy]: positions in expanded, for every class from 0 on
    std::vector<RelativeIntegrals::Shift> needed; ///< [node]
    size_t nneeded = 0; ///< elements_size()
    std::vector<double> V, expanded; ///< V: [row], then for every run [column][oscillator function]; expanded: coefficients of the reduced elements of one class
    std::vector<Classes> result;
    std::vector<const double*> sets; ///< of a run in sum(): V for n = 0 and every row and oscillator function
    std::vector<XVector> values_of_run, of_sets;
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
    for( SpectatorDensity& result : results ) {
        result.range3= range3;
        if( s.cm && nucleus.getA() > 2 ) {
            result.A= nucleus.getA();
            result.recoil= 1./( nucleus.getA()-1 );
        }
    }
    const double largest = results[0].largest_argument( pmax, std::min( pmax, range3 ) ); // [fm^-1] of the momentum p2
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
    const double kappamax = std::max( 22., std::sqrt( 2. )*largest+root*(edge+6.) ), Kmax = root*(edge+7.);
    const auto count = [&]( double phase, int more ) { return int( accuracy.nodes*(0.55*phase+more) ); }; // a Gauss-Legendre rule needs half the phase and some
    Nodes x = gauss_legendre( count( xmax*(largest+8.), 40 ), 0., xmax );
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
    // alpha <= gamma, the large ones first; for functions that depend on the charge also those of alpha, beta and gamma, ta + 2 tb + 4 tc (-1: all). Those with the same
    // Isospins one after the other, as they are summed together
    std::vector<std::array<int, 3>> tasks;
    for( const int species : several? std::vector<int>{ 2, 1+4, 3, 4, 1, 2+4, 0, 1+2+4 } : std::vector<int>{ -1 } ) {
        const int ta = species & 1, tc = species >> 2;
        for( int ga= shells-1; ga >= 0; ga-- ) {
            for( int al= ga; al >= 0; al-- ) {
                if( several && ( ( ta != tc && !charge_exchange ) || al >= (int)filled[ta].size() || ga >= (int)filled[tc].size() ) ) continue;
                tasks.push_back( {{ al, ga, species }} );
            }
        }
    }
    // both operators in one loop, because the products of the pair states are the same for rank 0 and for q = 0, S = S' of rank 1
    RadialIntegrals radials;
    std::vector<std::unique_ptr<const RelativeIntegrals>> integrals( ranks );
    for( int rank= ranks-1; rank >= 0; rank-- ) { // the operator with spin has nearly all radial integrals of the other one
        const SpinOperator spin = { rank, rank > 0 || charge_exchange };
        integrals[rank]= std::make_unique<const RelativeIntegrals>( basis, waves, wave_pairs( waves, selection, spin ), spin, radials );
        logger::debug() << "[SpectatorDensity] " << ( rank? "spin operator, " : "" ) << terms.size() << " terms, " << nx << " nodes x (" << nfew << " for the pair states), " << waves.kappa.x.size() << " relative momenta, "
                        << waves.waves[0].size()+waves.waves[1].size() << " relative waves, " << integrals[rank]->reduced_size() << " relative integrals (" << integrals[rank]->size() << " different ones with the radial functions), pair states up to " << basis.Emax << " quanta" << std::endl;
    }
    radials.calculate( waves, x.x );

    #pragma omp parallel
    {
        RelativeProducts products( basis );
        CompleteProducts complete( basis, pairs );
        std::vector<RelativeProducts::Item> items;
        struct Addition { // a row that is added to the result: product of spectator functions, factors for the isospins of the two pair states [T + 2 T']
            bool exchanged;
            size_t row;
            Product product;
            SpectatorChannel channel;
            std::array<double, 4> isospin;
            double factor;
        };
        struct Batch { // the rows of several tasks
            int rank;
            FourierSums sums;
            std::vector<Addition> additions;
        };
        std::vector<Batch> batches; // [2 rank + parity of Etot]
        for( int i= 0; i < 2*ranks; i++ ) batches.push_back( { i/2, FourierSums( *integrals[i/2], expansion, split ), {} } );
        const auto finish = [&]( Batch& batch ) {
            if( batch.additions.empty() ) return;
            batch.sums.sum();
            std::vector<double> value( nx );
            #pragma omp critical( spectator_density )
            for( const Addition& a : batch.additions ) {
                for( int part= 0; part < parts; part++ ) {
                    const FourierSums::Classes* e = batch.sums.values( a.row, part );
                    for( size_t ix= 0; ix < nx; ix++ ) {
                        double sum= 0.;
                        for( int c= 0; c < 4; c++ ) sum+= a.isospin[c]*(e[ix][c]+e[ix][c+4]);
                        value[ix]= a.factor*sum;
                    }
                    for( size_t n= 0; n < a.product.c.size(); n++ ) {
                        std::vector<double>& target = F[batch.rank][a.exchanged][( a.product.first+n )*width+part*CHANNELS+a.channel.index()];
                        if( target.empty() ) target.assign( nx, 0. );
                        RelativeProducts::axpy( nx, a.product.c[n], value.data(), target.data() );
                    }
                }
            }
            batch.additions.clear();
            batch.sums.restart();
        };
        std::vector<std::vector<double>> bras, kets;
        std::array<std::vector<double>, 2> reduced; // [rank]
        std::vector<double> several_rows; // work space of FourierSums::add_rows()
        std::vector<PairVectors::State> bra_states, ket_states;
        #pragma omp for schedule( dynamic, 1 ) nowait
        for( size_t task= 0; task < tasks.size(); task++ ) {
            const int al = tasks[task][0], ga = tasks[task][1], only = tasks[task][2], ja = Shell::shells[al].getTwo_j(), jc = Shell::shells[ga].getTwo_j();
            // the exchange terms: lambda, summed over kappa (the spectator has kappa only in the factor), and the species of alpha, beta and gamma, as far
            // as their weights for the shells beta differ
            struct Coupling {
                int lambda, kappa;
                double factor;
                size_t l; // index in lambdas
            };
            struct Part { // the sums of the operator of one rank
                std::vector<const Shells*> lambdas; // the terms
                std::vector<Coupling> couplings;
                bool direct; // with the direct term
                size_t exchange, first_row; // rows [lambda][group], then the traces for the direct term
                size_t nfactors; // lambdas and direct term
                int lanes;
                Batch* batch;
                std::vector<double>* projected; // reduced elements [as in FourierSums::nodes()][lane]
            };
            std::array<Part, 2> of_rank;
            const bool direct = al == ga && ( !several || ( only & 1 ) == only >> 2 );
            for( auto p= position.begin(); p != position.end(); ++p ) {
                if( p->first[3] != al || p->first[4] != ga ) continue;
                Part& part = of_rank[p->first[0]];
                if( part.couplings.empty() || part.couplings.back().lambda != p->first[1] ) part.lambdas.push_back( &p->second );
                part.couplings.push_back( { p->first[1], p->first[2], p->second.factor, part.lambdas.size()-1 } );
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
            const size_t ngroups = groups.size();
            if( ngroups == 0 ) continue;

            const Isospins isospins = several? Isospins::of( only & 1, only >> 1 & 1, only >> 2 ) : Isospins();
            std::vector<int> used; // the ranks with rows
            for( int rank= 0; rank < ranks; rank++ ) {
                Part& part = of_rank[rank];
                part.direct= direct && rank == 0;
                part.nfactors= part.lambdas.size()+( part.direct? 1 : 0 );
                part.exchange= part.lambdas.size()*ngroups;
                if( part.nfactors == 0 ) continue;
                used.push_back( rank );
                part.lanes= several? number_of_lanes( part.nfactors ) : part.nfactors;
                part.batch= &batches[2*rank+( Etot & 1 )];
                part.projected= &reduced[rank];
                FourierSums& sums = part.batch->sums;
                if( sums.number() == 0 || !sums.started( Etot, isospins ) ) {
                    finish( *part.batch );
                    sums.start( Etot, isospins );
                }
                part.first_row= sums.append( part.nfactors*ngroups );
            }
            if( used.empty() ) continue;
            const int nodes = of_rank[used[0]].batch->sums.nodes().size(); // depends on Etot only
            const auto limit = [&]( int node ) { return Expansion::limit( Etot, node ); };
            const auto needs = [&]( int rank, int S, int Sp, int mj, int q ) { return ( rank > 0 || ( q == 0 && S == Sp ) ) && integrals[rank]->connected( S, Sp, mj, q, Etot ); };
            for( size_t g= 0; g < ngroups; g++ ) {
                std::vector<std::array<int, 2>> others; // shell and state of the second nucleon, those with similar projections one after the other
                for( const int be : groups[g] ) {
                    for( int b= pairs.first[be]; b < pairs.first[be+1]; b++ ) others.push_back( {{ be, b }} );
                }
                std::stable_sort( others.begin(), others.end(), [&]( const std::array<int, 2>& x, const std::array<int, 2>& y ) { return pairs.two_m[x[1]] < pairs.two_m[y[1]]; } );
                const size_t number = others.size();
                for( const int rank : used ) {
                    const size_t size = of_rank[rank].lanes*of_rank[rank].batch->sums.elements_size();
                    // hundreds of MB for the largest tasks: not kept for the smaller ones, and not twice while it grows
                    if( reduced[rank].capacity() < size || reduced[rank].capacity() > size+size/4 ) std::vector<double>().swap( reduced[rank] );
                    reduced[rank].assign( size, 0. );
                }
                const int ta = several? only & 1 : 0, tb = several? only >> 1 & 1 : 0, tc = several? only >> 2 : 0;
                struct Projection { // of the first nucleon: 2m of the ket, and the spin operator changes m to m-q
                    int two_mc;
                    std::vector<int> q;
                    std::vector<std::array<std::vector<double>, 2>> factors; // [q][rank]
                };
                std::vector<Projection> projections;
                for( int two_mc= -jc; two_mc <= jc; two_mc+= 2 ) {
                    Projection next = { two_mc, {}, {} };
                    for( int q= 1-ranks; q < ranks; q++ ) {
                        const int two_m = two_mc+2*q;
                        if( two_m < 0 || two_m > ja ) continue;
                        std::array<std::vector<double>, 2> factors;
                        for( const int rank : used ) {
                            if( std::abs( q ) > rank ) continue;
                            factors[rank].assign( of_rank[rank].nfactors, 0. );
                            for( const Coupling& c : of_rank[rank].couplings ) { // 2: (m, q) and (-m, -q)
                                const double coupled = rank == 0? 1. : clebsch( c.lambda, 0, 1, q, c.kappa, q );
                                factors[rank][c.l]+= 2.*c.factor*coupled*sign( (ja-two_m)/2 )*threej::local().get( ja, 2*c.kappa, jc, -two_m, 2*q, two_mc );
                            }
                            if( of_rank[rank].direct ) factors[rank].back()= 2.;
                        }
                        next.q.push_back( q );
                        next.factors.push_back( factors );
                    }
                    if( !next.q.empty() ) projections.push_back( next );
                }
                if( !several ) {
                    if( kets.size() < number ) kets.resize( number );
                    if( bras.size() < number ) bras.resize( number );
                    for( const Projection& m : projections ) {
                        for( size_t j= 0; j < m.q.size(); j++ ) {
                            items.clear();
                            for( size_t i= 0; i < number; i++ ) {
                                const Basis::Layout* bra = pairs.get( { 0, 0, al, others[i][0], m.two_mc+2*m.q[j], pairs.two_m[others[i][1]] }, bras[i] );
                                items.push_back( { &bras[i], &kets[i], bra, pairs.get( { 0, 0, ga, others[i][0], m.two_mc, pairs.two_m[others[i][1]] }, kets[i] ) } );
                            }
                            for( int S= 0; S <= 1; S++ ) {
                                for( int Sp= 0; Sp <= 1; Sp++ ) {
                                    for( int mj= -basis.jmax; mj <= basis.jmax; mj++ ) {
                                        std::vector<int> all;
                                        for( const int rank : used ) {
                                            if( needs( rank, S, Sp, mj, m.q[j] ) ) all.push_back( rank );
                                        }
                                        for( int i= 0; i < nodes && !all.empty(); i++ ) {
                                            const RelativeProducts::RelativeMatrix& matrix = products.matrix( S, Sp, mj, m.q[j], items, centre[i], limit( i ) );
                                            for( size_t k= 0; k < all.size() && !matrix.empty(); k++ ) {
                                                const Part& part = of_rank[all[k]];
                                                const RelativeIntegrals::Output out = { part.nfactors, m.factors[j][all[k]].data(), part.projected->data(), part.nfactors };
                                                integrals[all[k]]->project( S, Sp, mj, m.q[j], matrix, limit( i ), part.batch->sums.nodes()[i], out );
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                } else {
                    ket_states.clear(); // [projection][second nucleon]
                    bra_states.clear();
                    for( const Projection& m : projections ) {
                        for( const std::array<int, 2>& b : others ) ket_states.push_back( { tc, tb, ga, b[0], m.two_mc, pairs.two_m[b[1]] } );
                    }
                    for( int two_m= 1; two_m <= ja; two_m+= 2 ) {
                        for( const std::array<int, 2>& b : others ) bra_states.push_back( { ta, tb, al, b[0], two_m, pairs.two_m[b[1]] } );
                    }
                    for( int Sp= 0; Sp <= 1; Sp++ ) {
                        for( int mjk= -basis.jmax; mjk <= basis.jmax; mjk++ ) { // of the relative states of the ket
                            struct Sum {
                                int S, mj, rank;
                            };
                            std::vector<Sum> totals;
                            for( int q= 1-ranks; q < ranks; q++ ) {
                                for( int S= 0; S <= 1 && std::abs( mjk+q ) <= basis.jmax; S++ ) {
                                    for( const int rank : used ) {
                                        if( needs( rank, S, Sp, mjk+q, q ) ) totals.push_back( { S, mjk+q, rank } );
                                    }
                                }
                            }
                            if( totals.empty() ) continue;
                            std::vector<CompleteProducts::Bras> states;
                            for( const Sum& t : totals ) states.push_back( { t.S, t.mj, of_rank[t.rank].nfactors } );
                            complete.start( states, Sp, mjk, nodes, limit, isospins );
                            for( size_t m= 0; m < projections.size(); m++ ) {
                                std::vector<CompleteProducts::Target> targets;
                                std::vector<std::array<size_t, 2>> of; // for every one of the sums: target and number of q
                                for( size_t t= 0; t < totals.size(); t++ ) {
                                    const auto q = std::find( projections[m].q.begin(), projections[m].q.end(), totals[t].mj-mjk );
                                    if( q == projections[m].q.end() ) {
                                        of.push_back( {{ totals.size(), 0 }} );
                                        continue;
                                    }
                                    // the two ranks, one after the other, have the same matrices
                                    if( t == 0 || of.back()[0] == totals.size() || totals[t].S != totals[t-1].S || totals[t].mj != totals[t-1].mj ) {
                                        targets.push_back( { t, totals[t].S, totals[t].mj, bra_states.data()+( projections[m].two_mc+2**q-1 )/2*number } );
                                    }
                                    of.push_back( {{ targets.size()-1, size_t( q-projections[m].q.begin() ) }} );
                                }
                                if( targets.empty() ) continue;
                                complete.calculate( Sp, mjk, number, ket_states.data()+m*number, targets, centre, nodes, limit );
                                for( size_t t= 0; t < totals.size(); t++ ) {
                                    if( of[t][0] < totals.size() ) complete.add( of[t][0], t, projections[m].factors[of[t][1]][totals[t].rank] );
                                }
                            }
                            for( size_t t= 0; t < totals.size(); t++ ) {
                                const Part& part = of_rank[totals[t].rank];
                                for( int i= 0; i < nodes; i++ ) {
                                    integrals[totals[t].rank]->project( totals[t].S, Sp, totals[t].mj, totals[t].mj-mjk, complete.matrix( t, i ), part.lanes, limit( i ), part.batch->sums.nodes()[i], part.projected->data(), isospins );
                                }
                            }
                        }
                    }
                }
                for( const int rank : used ) {
                    const Part& part = of_rank[rank];
                    FourierSums& sums = part.batch->sums;
                    if( several ) sums.add_rows( part.first_row+g, ngroups, part.nfactors, part.projected->data(), several_rows );
                    for( size_t l= 0; l < part.nfactors && !several; l++ ) sums.add( part.first_row+l*ngroups+g, part.projected->data()+l, part.nfactors );
                }
            }

            const auto add = [&]( const Part& part, bool exchanged, size_t row, const Product& product, const SpectatorChannel& channel, const std::array<double, 4>& isospin, double w ) {
                part.batch->additions.push_back( { exchanged, part.first_row+row, product, channel, isospin, w } );
            };
            const auto add_exchange = [&]( bool exchanged, int species, const SpectatorChannel& channel, const std::array<double, 4>& isospin ) {
                for( size_t g= 0; g < ngroups; g++ ) {
                    const double w = weights[weights_of[species]][groups[g][0]];
                    if( w == 0. ) continue;
                    for( const int rank : used ) {
                        const std::vector<const Shells*>& lambdas = of_rank[rank].lambdas;
                        for( size_t l= 0; l < lambdas.size(); l++ ) add( of_rank[rank], exchanged, l*ngroups+g, products3[lambdas[l]->product[( species & 1 )+2*( species >> 2 )]], channel, isospin, w );
                    }
                }
            };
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
                        if( !all.c.empty() ) add( of_rank[0], false, of_rank[0].exchange+g, all, { t1, t2, t3 }, isospin, 1. );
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
            for( const int rank : used ) {
                if( !several || of_rank[rank].batch->sums.full() ) finish( *of_rank[rank].batch );
            } // with oscillator functions the tasks have different energies
        }
        for( Batch& batch : batches ) finish( batch );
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
    RadialIntegrals radials;
    RelativeIntegrals integrals( basis, waves, wave_list, spin, radials );
    radials.calculate( waves, x.x );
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
        CompleteProducts complete( basis, pairs );
        std::array<FourierSums, 2> batches = {{ FourierSums( integrals, expansion, true ), FourierSums( integrals, expansion, true ) }}; // for even and odd Etot
        std::array<std::vector<const Task*>, 2> waiting; // the task of every row
        std::vector<double> projected, F( nx );
        std::vector<std::vector<double>> states;
        std::vector<RelativeProducts::Item> items;
        const auto finish = [&]( int odd ) {
            FourierSums& sums = batches[odd];
            if( waiting[odd].empty() ) return;
            sums.sum();
            for( size_t row= 0; row < waiting[odd].size(); row++ ) {
                const Task& task = *waiting[odd][row];
                for( int k= 0; k < 2; k++ ) {
                    if( task.parts[k] < 0 ) continue;
                    // the projector on the charge of nucleon 2 (np: first the proton, then the neutron, which is in the first shell); 2 for the projections, 2 for the two nucleons
                    const double mixed = k == 0? 0.25 : -0.25;
                    const std::array<double, 4> isospin = task.parts[1] < 0? std::array<double, 4>{{ 0., 0., 0., 1. }} : std::array<double, 4>{{ 0.25, mixed, mixed, 0.25 }};
                    ShellPart& part = list[task.parts[k]];
                    for( int term= 0; term < ShellPart::TERMS; term++ ) {
                        const FourierSums::Classes* e = sums.values( row, term );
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
            waiting[odd].clear();
            sums.restart();
        };
        #pragma omp for schedule( dynamic, 1 ) nowait
        for( size_t t= 0; t < tasks.size(); t++ ) {
            const Task& task = tasks[t];
            const int i1 = task.pair.i1, i2 = task.pair.i2, ta = several? task.ta : 0, tb = several? task.tb : 0;
            items.clear();
            std::vector<PairVectors::State> all;
            for( int a= pairs.first[i1]; a < pairs.first[i1+1]; a++ ) {
                if( pairs.two_m[a] < 0 ) continue; // (-m, -m') gives the same as (m, m')
                for( int b= pairs.first[i2]; b < pairs.first[i2+1]; b++ ) all.push_back( { ta, tb, i1, i2, pairs.two_m[a], pairs.two_m[b] } );
            }
            if( !several ) {
                states.resize( std::max( states.size(), all.size() ) );
                for( size_t i= 0; i < all.size(); i++ ) {
                    const Basis::Layout* layout = pairs.get( all[i], states[i] );
                    items.push_back( { &states[i], &states[i], layout, layout } );
                }
            }
            const int Etot = 2*basis.highest( pairs.lowest( i1, i2 ) ), odd = Etot & 1;
            FourierSums& sums = batches[odd];
            const Isospins isospins = several? Isospins::of( ta, tb, ta ) : Isospins();
            if( sums.number() == 0 || !sums.started( Etot, isospins ) ) {
                finish( odd );
                sums.start( Etot, isospins );
            }
            projected.assign( sums.elements_size(), 0. );
            const double factor = 1.;
            const int nodes = sums.nodes().size();
            const RelativeIntegrals::Output out = { 1, &factor, projected.data(), 1 };
            for( int i= 0; i < nodes && !several; i++ ) integrals.project( products, 0, items, centre[i], Expansion::limit( Etot, i ), sums.nodes()[i], out );
            for( int S= 0; S <= 1 && several; S++ ) {
                for( int mj= -basis.jmax; mj <= basis.jmax; mj++ ) {
                    if( !integrals.connected( S, S, mj, 0, Etot ) ) continue;
                    const auto limit = [&]( int node ) { return Expansion::limit( Etot, node ); };
                    complete.start( { { S, mj, 1 } }, S, mj, nodes, limit, isospins );
                    complete.calculate( S, mj, all.size(), all.data(), { { 0, S, mj, all.data() } }, centre, nodes, limit );
                    complete.add( 0, 0, { factor } );
                    for( int i= 0; i < nodes; i++ ) integrals.project( S, S, mj, 0, complete.matrix( 0, i ), 1, Expansion::limit( Etot, i ), sums.nodes()[i], projected.data(), isospins );
                }
            }
            sums.add( sums.append( 1 ), projected.data() );
            waiting[odd].push_back( &task );
            if( sums.full() ) finish( odd );
        }
        for( int odd= 0; odd < 2; odd++ ) finish( odd );
    }
}

void SpectatorDensity::remove_motion( std::vector<Term>& all, std::vector<std::vector<double>>& F, const Nodes& x, int A ) const
{
    // In the Fourier transform of n(p2, p3), with x and y the variables of p2 and p3, the motion of the nucleus is the factor exp( -nu (x+y)^2/(4A) ). A term is
    // P_lambda(cos) times F(x) times an oscillator function of y with nu/2. After the division by the factor the Gaussian in y has its centre at x/(A-1): with
    // r = y - x/(A-1) it is a polynomial times exp(-nu (1-1/A) r^2/4), again a finite sum of terms, and the shift of y replaces p2 by p2 + p3/(A-1)
    const size_t nx = x.x.size(), width = F.size()/all.size();
    int quanta= 0, lambdas= 0;
    for( const Term& t : all ) {
        quanta= std::max( quanta, 2*t.n+t.lambda );
        lambdas= std::max( lambdas, t.lambda );
    }
    std::vector<int> nmax( lambdas+1, -1 );
    for( const Term& t : all ) nmax[t.lambda]= std::max( nmax[t.lambda], t.n );
    std::vector<Term> result;
    std::vector<size_t> first; // [mu]: index of n = 0 in result
    for( int mu= 0; mu <= quanta; mu++ ) {
        first.push_back( result.size() );
        for( int n= 0; 2*n+mu <= quanta; n++ ) result.push_back( { mu, n } );
    }
    std::vector<size_t> columns; // the parts that do not vanish
    for( size_t part= 0; part < width; part++ ) {
        for( size_t t= 0; t < all.size(); t++ ) {
            if( !F[t*width+part].empty() ) { columns.push_back( part ); break; }
        }
    }
    std::vector<std::vector<double>> G( result.size()*width );
    for( size_t t= 0; t < result.size(); t++ ) {
        for( const size_t part : columns ) G[t*width+part].assign( nx, 0. );
    }
    const double nu3 = nu*( 1.-1./A );
    const Nodes c = gauss_legendre( quanta+1, -1., 1. ), r = gauss_legendre( 60+4*quanta, 0., ( std::sqrt( 2.*quanta+3. )+8. )/std::sqrt( 0.5*nu3 ) ); // exact in the angle
    std::vector<double> legendre( c.x.size()*( quanta+1 ) ), functions( r.x.size()*result.size() ); // [point][mu], [r][term], with weights and signs
    for( size_t i= 0; i < c.x.size(); i++ ) {
        gsl_sf_legendre_Pl_array( quanta, c.x[i], &legendre[i*( quanta+1 )] );
        for( int mu= 0; mu <= quanta; mu++ ) legendre[i*( quanta+1 )+mu]*= ( mu+0.5 )*c.w[i];
    }
    std::vector<double> R( quanta/2+1 );
    for( size_t i= 0; i < r.x.size(); i++ ) {
        for( int mu= 0; mu <= quanta; mu++ ) {
            const int last = ( quanta-mu )/2;
            oscillator( last, mu, r.x[i], 0.5*nu3, R.data() );
            for( int n= 0; n <= last; n++ ) functions[i*result.size()+first[mu]+n]= r.w[i]*r.x[i]*r.x[i]*sign( mu+n )*R[n];
        }
    }
    #pragma omp parallel
    {
        std::vector<double> value( columns.size() ), radial( ( quanta+1 )*columns.size() ), P( lambdas+1 );
        std::vector<std::vector<double>> O( lambdas+1 );
        for( int lambda= 0; lambda <= lambdas; lambda++ ) O[lambda].resize( nmax[lambda]+1 );
        #pragma omp for schedule( dynamic, 1 )
        for( size_t ix= 0; ix < nx; ix++ ) {
            const double shift = x.x[ix]*recoil;
            for( size_t ir= 0; ir < r.x.size(); ir++ ) {
                std::fill( radial.begin(), radial.end(), 0. );
                for( size_t ic= 0; ic < c.x.size(); ic++ ) {
                    const double along = r.x[ir]*c.x[ic]+shift, y = std::sqrt( r.x[ir]*r.x[ir]+2.*r.x[ir]*c.x[ic]*shift+shift*shift );
                    const double factor = std::exp( 0.25*nu/A*( x.x[ix]*x.x[ix]+2.*x.x[ix]*along+y*y ) );
                    gsl_sf_legendre_Pl_array( lambdas, y > 0.? std::max( -1., std::min( 1., along/y ) ) : 1., P.data() );
                    for( int lambda= 0; lambda <= lambdas; lambda++ ) if( nmax[lambda] >= 0 ) oscillator( nmax[lambda], lambda, y, 0.5*nu, O[lambda].data() );
                    std::fill( value.begin(), value.end(), 0. );
                    for( size_t t= 0; t < all.size(); t++ ) {
                        const double w = factor*sign( all[t].lambda+all[t].n )*P[all[t].lambda]*O[all[t].lambda][all[t].n];
                        for( size_t i= 0; i < columns.size(); i++ ) {
                            const std::vector<double>& f = F[t*width+columns[i]];
                            if( !f.empty() ) value[i]+= w*f[ix];
                        }
                    }
                    for( int mu= 0; mu <= quanta; mu++ ) RelativeProducts::axpy( value.size(), legendre[ic*( quanta+1 )+mu], value.data(), &radial[mu*value.size()] );
                }
                for( size_t t= 0; t < result.size(); t++ ) {
                    const double w = functions[ir*result.size()+t];
                    for( size_t i= 0; i < columns.size(); i++ ) G[t*width+columns[i]][ix]+= w*radial[result[t].lambda*columns.size()+i];
                }
            }
        }
    }
    all.swap( result );
    F.swap( G );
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

    // the functions for the table; n2(k) and the norms do not depend on the motion of the centre of mass
    std::vector<std::vector<double>> functions; // [term*(number of parts)+part][x]
    for( size_t t= 0; t < terms.size(); t++ ) {
        for( const int part : parts ) functions.push_back( F[index[t]*width+part] );
    }
    if( recoil > 0. ) {
        remove_motion( terms, functions, x, A );
        lambda_max= terms.back().lambda;
    }

    // F(p2) = 2/pi int x^2 dx j_lambda(p2 x) F(x)
    const size_t points = size_t( std::ceil( largest_argument( pmax, std::min( pmax, range3 ) )/step ) )+STENCIL, columns = terms.size()*parts.size();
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
                for( size_t part= 0; part < parts.size(); part++ ) {
                    const std::vector<double>& f = functions[t*parts.size()+part];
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
    double nu3 = nu; // of the spectator functions
    if( recoil > 0. ) { // the first argument is |p2 + recoil p3|, the angle the one between this sum and p3
        const double q = std::sqrt( std::max( 0., p2*p2+2.*recoil*p2*p3*cos23+recoil*recoil*p3*p3 ) );
        cos23= q > 0.? ( p2*cos23+recoil*p3 )/q : 0.;
        p2= q;
        nu3= nu*( 1.-1./A );
    }
    // the functions of p3 and of the angle
    std::vector<double> legendre( lambda_max+1 ), R( terms.back().n+terms.size()+1 ), factor( terms.size() );
    gsl_sf_legendre_Pl_array( lambda_max, std::max( -1., std::min( 1., cos23 ) ), legendre.data() );
    for( size_t t= 0; t < terms.size(); ) {
        size_t end= t; // of the terms with this lambda, n ascending
        while( end < terms.size() && terms[end].lambda == terms[t].lambda ) end++;
        const int nmax = terms[end-1].n;
        if( (int)R.size() <= nmax ) R.resize( nmax+1 );
        oscillator( nmax, terms[t].lambda, p3, 2./nu3, R.data() );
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
