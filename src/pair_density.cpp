#include "pair_density.h"
#include "correlation_functions.h"
#include "dot.h"
#include "lca_error.h"
#include "log.h"
#include "pair_separation.h"
#include "pair_waves.h"
#include "projected_links.h"
#include "provenance.h"
#include "spectator_density.h"
#include "tensor_me.h"
#include "wavefunctionp.h"
#include <gsl/gsl_sf_legendre.h>
#include <algorithm>
#include <cmath>
#include <ctime>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>

namespace lca {

namespace {
typedef ProjectedLinks::State State;
}

const std::vector<std::string>& PairDensity::names()
{
    static const std::vector<std::string> n = { "all", "pp", "nn", "np" };
    return n;
}

int PairDensity::largest_multipole( const NucleusIso& nucleus, bool tensor, bool odd )
{
    const ProjectedLinks& projected = nucleus.projected_links();
    int largest= 0;
    for( const ProjectedLinks::Link& link : projected.links() ) {
        const State& a = projected.states()[link.a];
        const State& b = projected.states()[link.b];
        if( a.T == b.T || odd ) { // K has the parity of a.L+b.L: even for equal T, odd for T = 0 with 1
            const int K = std::min( std::min( a.l+b.l+(tensor && a.S == 1? 4 : 0), a.L+b.L ), a.j+b.j );
            largest= std::max( largest, K-((K+a.L+b.L) & 1) );
        }
    }
    return largest;
}

namespace {

/**
 * The different relative functions of the pair states after the correlation operator, at all momenta: states that differ in j only share them. The tensor function has no
 * factor, the matrix element of S12 is part of the strengths; the factor of the spin-isospin function belongs to the function.
 */
struct RelativeFunctions {
    struct Function {
        int lp; ///< orbital angular momentum
        bool tensor;
        int n, l; ///< of the state before the correlation operator
        int g;    ///< factor of the spin-isospin function
        std::array<std::vector<double>, 3> f; ///< bare, central, spin-isospin, or only f[0]: tensor; empty if zero
    };
    struct Wave {
        int function;
        double factor;
    };
    std::vector<Function> functions;
    std::vector<std::vector<Wave>> waves; ///< of every state

    RelativeFunctions( const std::vector<State>& states, const WavefunctionP& wf, const options::Settings& settings, double nu, const std::vector<double>& ks ) : waves( states.size() )
    {
        std::vector<std::array<int, 4>> keys; // n, l, lp, spin-isospin factor (tensor: 0)
        std::map<std::array<int, 4>, int> known;
        const auto add = [&]( size_t a, int lp, int g, double factor ) {
            const std::array<int, 4> key = {{ states[a].n, states[a].l, lp, g }};
            const auto found = known.insert( { key, (int)keys.size() } );
            if( found.second ) keys.push_back( key );
            waves[a].push_back( { found.first->second, factor } );
        };
        for( size_t a= 0; a < states.size(); a++ ) {
            const State& s = states[a];
            add( a, s.l, (4*s.S-3)*(4*s.T-3), 1. );
            for( int lp= s.l < 2? s.l : s.l-2; settings.corr.tensor && lp <= s.l+2; lp+= 2 ) {
                double tensor= 0.;
                if( tensor_me( lp, s.l, s.S, s.j, s.T, tensor ) && tensor != 0. ) add( a, lp, 0, tensor );
            }
        }
        functions.resize( keys.size() );
        if( ks.empty() ) return;
        // the correlation function times R_nl, transformed with a Gauss rule: the closed form (MapWavefunctionP) needs a hypergeometric function per power of r
        const double range = 8.; // [fm] of the relative coordinate, the correlation functions are negligible beyond
        const double root = std::sqrt( 2. ); // k sqrt(2) is the momentum of the oscillator coordinate (r1-r2)/sqrt(2)
        const Nodes r = gauss_legendre( int( 0.55*range*root*ks.back() )+60, 0., range );
        int lmax= 0;
        std::vector<std::array<std::vector<double>, 3>> products( keys.size() ); // [function][as in Function::f][r], empty if there is no integral
        for( size_t i= 0; i < keys.size(); i++ ) {
            const int n = keys[i][0], l = keys[i][1], g = keys[i][3];
            Function& f = functions[i];
            f.lp= keys[i][2];
            f.tensor= g == 0;
            f.n= n;
            f.l= l;
            f.g= g;
            lmax= std::max( lmax, f.lp );
            std::vector<double> R( n+1 );
            for( size_t j= 0; j < r.x.size(); j++ ) {
                const double x = r.x[j];
                oscillator( n, l, x, nu, R.data() );
                const double c = std::sqrt( 2./M_PI )*r.w[j]*x*x*R[n];
                if( f.tensor ) {
                    products[i][0].push_back( c*tensor_fit( x ) );
                } else {
                    if( settings.corr.central ) products[i][1].push_back( c*( settings.central == options::Central::HardCore? min_central_fit_Hard( x ) : min_central_fit_VMC( x ) ) );
                    if( settings.corr.spinisospin ) products[i][2].push_back( c*g*spinisospin_fit( x ) );
                }
            }
            for( int c= 0; c < 3; c++ ) {
                if( !products[i][c].empty() || ( c == 0 && !f.tensor ) ) f.f[c].assign( ks.size(), 0. );
            }
        }
        #pragma omp parallel
        {
            std::vector<std::vector<double>> bessel;
            #pragma omp for schedule( dynamic, 1 )
            for( size_t ik= 0; ik < ks.size(); ik++ ) {
                bessel_table( lmax, root*ks[ik], r.x, bessel );
                for( size_t i= 0; i < keys.size(); i++ ) {
                    Function& f = functions[i];
                    if( !f.tensor ) f.f[0][ik]= wf.bare.get( keys[i][0], f.lp, f.lp, root*ks[ik] );
                    for( int c= 0; c < 3; c++ ) {
                        if( !products[i][c].empty() ) f.f[c][ik]= dot( products[i][c].data(), bessel[f.lp].data(), r.x.size() );
                    }
                }
            }
        }
    }
};

/**
 * @brief Products of two c.m. functions of a pair without the motion of the whole nucleus (settings with cm).
 *
 * The momentum of the pair relative to the nucleus at rest is P - (2/A) P_A. The nucleus is in the state 0s, so the Fourier transform of the distribution in P is multiplied
 * by exp(nu x^2/A). The multipole K of a product is a polynomial times exp(-Q^2/nu), Q = P/sqrt(2): a finite sum of oscillator functions with nu/2 in coordinate space,
 * and after the multiplication one of oscillator functions with nu/2 (1-2/A).
 * @param c N, L, N', L'
 * @param K multipole
 * @param wf wave functions
 * @param nu oscillator parameter
 * @param A mass number, at least 3
 * @param Ps [fm^-1] pair momenta
 * @return the values at Ps, instead of the product of the two functions of P/sqrt(2)
 */
std::vector<double> product_at_rest( const std::array<int,4>& c, int K, const WavefunctionP& wf, double nu, int A, const std::vector<double>& Ps )
{
    const int quanta = 2*c[0]+c[1]+2*c[2]+c[3], nmax = ( quanta-K )/2;
    const double mu = 0.5*nu*( 1.-2./A ), edge = std::sqrt( 2.*quanta+3. )+8.;
    std::vector<double> before( nmax+1, 0. ), after( nmax+1, 0. ), R( nmax+1 ), S( nmax+1 );
    const Nodes Q = gauss_legendre( 80+2*quanta, 0., edge*std::sqrt( 0.5*nu ) ), y = gauss_legendre( 80+2*quanta, 0., edge/std::sqrt( mu ) );
    for( size_t i= 0; i < Q.x.size(); i++ ) {
        oscillator( nmax, K, Q.x[i], 2./nu, R.data() );
        const double f = Q.w[i]*Q.x[i]*Q.x[i]*wf.bare.get( c[0], c[1], c[1], Q.x[i] )*wf.bare.get( c[2], c[3], c[3], Q.x[i] );
        for( int n= 0; n <= nmax; n++ ) before[n]+= ( n & 1? -1. : 1. )*f*R[n]; // sign: Bessel transform of an oscillator function
    }
    for( size_t i= 0; i < y.x.size(); i++ ) {
        const double y2 = y.x[i]*y.x[i];
        oscillator( nmax, K, y.x[i], 0.5*nu, R.data() );
        oscillator( nmax, K, y.x[i], mu, S.data() );
        const double f = y.w[i]*y2*std::exp( 0.5*nu*y2/A )*dot( before.data(), R.data(), before.size() );
        for( int n= 0; n <= nmax; n++ ) after[n]+= ( n & 1? -1. : 1. )*f*S[n];
    }
    std::vector<double> values;
    for( const double P : Ps ) {
        oscillator( nmax, K, P/std::sqrt( 2. ), 1./mu, R.data() );
        values.push_back( dot( after.data(), R.data(), after.size() ) );
    }
    return values;
}

/**
 * @brief The function of the relative coordinate that belongs to a relative function.
 * @param f the function
 * @param s which correlation functions
 * @param nu oscillator parameter
 * @param correlated with the correlation operator (always for the tensor function), otherwise the oscillator function
 * @return the function of |r1-r2|/sqrt(2)
 */
SeparationWave separation_wave( const RelativeFunctions::Function& f, const options::Settings& s, double nu, bool correlated )
{
    const int n = f.n, l = f.l, g = f.g;
    const bool tensor = f.tensor;
    return { f.lp, [=]( double r ) {
        std::vector<double>& R = []() -> std::vector<double>& { static thread_local std::vector<double> values; return values; }();
        if( (int)R.size() <= n ) R.resize( n+1 );
        oscillator( n, l, r, nu, R.data() );
        if( tensor ) return R[n]*tensor_fit( r );
        double c= 1.;
        if( correlated && s.corr.central ) c+= s.central == options::Central::HardCore? min_central_fit_Hard( r ) : min_central_fit_VMC( r );
        if( correlated && s.corr.spinisospin ) c+= g*spinisospin_fit( r );
        return R[n]*c;
    } };
}

} // namespace

PairDensity::PairDensity( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& k, const std::vector<double>& P, int Kmax, const StateSelection& selection, bool odd, bool split, double separation )
    : ks( k ), Ps( P ), Kmax( Kmax ), step( odd? 1 : 2 ), split( split ), limit( separation )
{
    nucleus.check( s );
    if( Kmax < 0 || Kmax%step ) {
        throw Error( "PairDensity: Kmax must not be negative, and even without the odd multipoles" );
    }
    if( s.cm && nucleus.getA() < 3 ) {
        throw Error( "PairDensity: without the motion of the centre of mass the pair momentum of a nucleus with two nucleons is zero" );
    }
    if( separation < 0. ) {
        throw Error( "PairDensity: the largest separation of the pairs must not be negative" );
    }
    const int multipoles = Kmax/step+1, close = 2*multipoles+( split? PairTerms::COUNT : 0 ); // mean field, two-body part (every K), terms
    const int quantities = close+( has_separation()? 2 : 0 ); // mean field and two-body part of the close pairs
    for( std::vector<double>& v : values ) {
        v.assign( quantities*Ps.size()*ks.size(), 0. );
    }
    const ProjectedLinks& projected = nucleus.projected_links();
    const std::vector<State>& states = projected.states();
    const double nu = s.nu( nucleus.getA() );
    const WavefunctionP wf( s.central, nu );
    const RelativeFunctions relative_functions( states, wf, s, nu, ks );
    typedef RelativeFunctions::Function Function;
    const std::vector<Function>& functions = relative_functions.functions;

    // links with the same c.m. functions: their relative parts are added first
    const ProjectedLinks::Links links = projected.links();
    std::map< std::array<int,4>, std::vector<size_t> > by_cm; // numbers of the links
    for( size_t i= 0; i < links.size(); i++ ) {
        const ProjectedLinks::Link link = links[i];
        const State& a = states[link.a];
        const State& b = states[link.b];
        if( a.T != b.T && !odd ) {
            continue; // T = 0 with 1 is the difference of the two orders of an np pair (odd K), it cancels in their sum
        }
        if( selection.weight( a, b ) == 0. ) {
            continue;
        }
        std::array<int,4> key = {{ a.N, a.L, b.N, b.L }};
        if( std::make_pair( a.N, a.L ) > std::make_pair( b.N, b.L ) ) {
            key= {{ b.N, b.L, a.N, a.L }};
        }
        by_cm[key].push_back( i );
    }
    std::vector< std::pair< std::array<int,4>, std::vector<size_t> > > groups( by_cm.begin(), by_cm.end() );
    std::vector< std::array<std::vector<double>, 3> > relative( groups.size() ); // [type][quantity][k]

    typedef std::pair< std::array<int, 2>, std::array<double, 3> > PairStrength; // two functions, strength for pp, nn, np
    std::vector< std::vector<PairStrength> > averaged( groups.size() ); // K = 0, for the close pairs

    #pragma omp parallel for schedule( dynamic, 1 )
    for( size_t g= 0; g < groups.size(); g++ ) {
        // the strengths of every pair of functions and multipole; there are much less of them than links
        std::map< std::array<int,8>, std::vector<double> > known; // angular factors for all J from Jmin
        std::unordered_map< size_t, std::array<double, 3> > strengths; // ((function of A)*functions + function of B)*multipoles + K/step
        for( size_t number : groups[g].second ) {
            const ProjectedLinks::Link link = links[number];
            const State& a = states[link.a];
            const State& b = states[link.b];
            const double order = ( link.a == link.b? 1. : 2. )*selection.weight( a, b ); // (a,b) and (b,a)
            for( const RelativeFunctions::Wave& A : relative_functions.waves[link.a] ) {
                for( const RelativeFunctions::Wave& B : relative_functions.waves[link.b] ) {
                    const int lA = functions[A.function].lp, lB = functions[B.function].lp;
                    for( int K= std::max( std::abs( lA-lB ), std::abs( a.L-b.L ) ); K <= std::min( std::min( Kmax, a.j+b.j ), std::min( lA+lB, a.L+b.L ) ); K+= 2 ) {
                        std::vector<double>& factors = known[{{ K, a.S, lA, a.j, a.L*64+b.L, lB, b.j, link.Jmin }}];
                        while( factors.size() < link.s.size() ) factors.push_back( angular( K, a.S, lA, a.j, a.L, lB, b.j, b.L, link.Jmin+(int)factors.size() ) );
                        IsoMatrixElement strength;
                        for( size_t i= 0; i < link.s.size(); i++ ) strength+= link.s[i]*factors[i];
                        const double w = order*A.factor*B.factor;
                        std::array<double, 3>& sum = strengths[( size_t( std::min( A.function, B.function ) )*functions.size()+std::max( A.function, B.function ) )*multipoles+K/step];
                        sum[0]+= w*strength.pp_res;
                        sum[1]+= w*strength.nn_res;
                        sum[2]+= w*( a.T == b.T? strength.np_p_res+strength.np_n_res : strength.np_n_res-strength.np_p_res ); // neutron minus proton for odd K
                    }
                }
            }
        }

        for( std::vector<double>& v : relative[g] ) v.assign( quantities*ks.size(), 0. );
        std::vector<double> product( ks.size() );
        for( const auto& entry : strengths ) {
            const size_t m = entry.first%multipoles, pair = entry.first/multipoles;
            const Function &A = functions[pair/functions.size()], &B = functions[pair%functions.size()];
            if( has_separation() && m == 0 ) averaged[g].push_back( { {{ int( pair/functions.size() ), int( pair%functions.size() ) }}, entry.second } );
            const auto add = [&]( int quantity ) {
                for( int type= 0; type < 3; type++ ) {
                    const double w = entry.second[type];
                    if( w == 0. ) continue;
                    double* target = relative[g][type].data()+quantity*ks.size();
                    #pragma omp simd
                    for( size_t i= 0; i < product.size(); i++ ) target[i]+= w*product[i];
                }
            };
            // x y, for two different functions x y + y x of the two states
            const auto correlated = [&]( int term, const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>* u = nullptr, const std::vector<double>* v = nullptr ) {
                const bool first = !x.empty() && !y.empty(), second = u && !u->empty() && !v->empty();
                if( !first && !second ) return;
                for( size_t i= 0; i < product.size(); i++ ) product[i]= ( first? x[i]*y[i] : 0. )+( second? (*u)[i]*(*v)[i] : 0. );
                add( multipoles+m );
                if( split && m == 0 ) add( 2*multipoles+term );
            };
            if( A.tensor && B.tensor ) {
                correlated( 1, A.f[0], B.f[0] );
            } else if( A.tensor || B.tensor ) {
                const Function &t = A.tensor? A : B, &x = A.tensor? B : A;
                correlated( 1, x.f[0], t.f[0] );
                correlated( 3, x.f[1], t.f[0] );
                correlated( 5, x.f[2], t.f[0] );
            } else {
                for( size_t i= 0; i < product.size(); i++ ) product[i]= A.f[0][i]*B.f[0][i];
                add( m );
                correlated( 0, A.f[1], B.f[1] );
                correlated( 0, A.f[0], B.f[1], &A.f[1], &B.f[0] );
                correlated( 2, A.f[2], B.f[2] );
                correlated( 2, A.f[0], B.f[2], &A.f[2], &B.f[0] );
                correlated( 4, A.f[1], B.f[2], &A.f[2], &B.f[1] );
            }
        }
    }

    if( has_separation() && !ks.empty() ) {
        // every function once without (mean field) and once with the correlation operator; the two-body part is the difference of the two products
        const int number = functions.size();
        std::vector<SeparationWave> waves;
        double range= 0.; // of the functions: classical turning point and 6.5 oscillator lengths
        for( const bool correlated : { false, true } ) {
            for( const Function& f : functions ) {
                waves.push_back( separation_wave( f, s, nu, correlated ) );
                range= std::max( range, ( std::sqrt( 4.*f.n+2.*f.l+3. )+6.5 )/std::sqrt( nu ) );
            }
        }
        std::map< std::array<int, 2>, int > numbers; // of the products
        std::vector< std::array<int, 2> > pairs;
        const auto product_number = [&]( int i, int j ) {
            const auto found = numbers.insert( { {{ i, j }}, (int)pairs.size() } );
            if( found.second ) pairs.push_back( {{ i, j }} );
            return found.first->second;
        };
        std::vector< std::vector< std::array<int, 2> > > used( groups.size() ); // numbers of the products without (-1: none) and with correlations
        for( size_t g= 0; g < groups.size(); g++ ) {
            for( const PairStrength& p : averaged[g] ) {
                const int i = p.first[0], j = p.first[1];
                const bool tensor = functions[i].tensor || functions[j].tensor;
                used[g].push_back( {{ tensor? -1 : product_number( i, j ), product_number( number+i, number+j ) }} );
            }
        }
        std::vector<double> q;
        for( const double x : ks ) q.push_back( std::sqrt( 2. )*x );
        const std::vector< std::vector<double> > products = close_products( waves, pairs, separation/std::sqrt( 2. ), range, q );
        #pragma omp parallel for schedule( dynamic, 1 )
        for( size_t g= 0; g < groups.size(); g++ ) {
            for( size_t p= 0; p < used[g].size(); p++ ) {
                const std::array<int, 2>& u = used[g][p];
                for( int type= 0; type < 3; type++ ) {
                    const double w = averaged[g][p].second[type];
                    double* target = relative[g][type].data()+close*ks.size();
                    for( size_t i= 0; i < ks.size() && w != 0.; i++ ) {
                        const double bare = u[0] < 0? 0. : products[u[0]][i];
                        target[i]+= w*bare;
                        target[ks.size()+i]+= w*( products[u[1]][i]-bare );
                    }
                }
            }
        }
    }

    std::vector<std::vector<std::vector<double>>> at_rest( groups.size() ); // [group][K/step][P], without the motion of the centre of mass
    if( s.cm ) {
        #pragma omp parallel for schedule( dynamic, 1 )
        for( size_t g= 0; g < groups.size(); g++ ) {
            const std::array<int,4>& c = groups[g].first;
            at_rest[g].assign( multipoles, std::vector<double>( Ps.size(), 0. ) );
            for( int K= std::abs( c[1]-c[3] ); K <= std::min( Kmax, c[1]+c[3] ); K+= 2 ) { // other multipoles do not occur; without odd all K are even
                at_rest[g][K/step]= product_at_rest( c, K, wf, nu, nucleus.getA(), Ps );
            }
        }
    }

    #pragma omp parallel for schedule( static )
    for( size_t iP= 0; iP < Ps.size(); iP++ ) {
        const double Q = Ps[iP]/std::sqrt( 2. ); // momentum of (r1+r2)/sqrt(2); p^2 dp Q^2 dQ = k^2 dk P^2 dP
        for( size_t g= 0; g < groups.size(); g++ ) {
            const std::array<int,4>& c = groups[g].first;
            const double product = s.cm? 0. : wf.bare.get( c[0], c[1], c[1], Q )*wf.bare.get( c[2], c[3], c[3], Q );
            for( int type= 0; type < 3; type++ ) {
                for( int quantity= 0; quantity < quantities; quantity++ ) {
                    const double cm = !s.cm? product : at_rest[g][quantity < 2*multipoles? quantity%multipoles : 0][iP]; // the terms per correlation function: K = 0
                    const double* source = relative[g][type].data()+quantity*ks.size();
                    double* target = values[type].data()+( quantity*Ps.size()+iP )*ks.size();
                    #pragma omp simd
                    for( size_t i= 0; i < ks.size(); i++ ) {
                        target[i]+= cm*source[i];
                    }
                }
            }
        }
    }
}

double PairDensity::term( Type type, int term, size_t iP, size_t ik ) const
{
    if( !split ) throw Error( "PairDensity: the terms per correlation function were not calculated" );
    if( type == ALL || term < 0 || term >= PairTerms::COUNT ) throw Error( "PairDensity: no such term" );
    return values[type-PP].at( ( ( 2*( Kmax/step+1 )+term )*Ps.size()+iP )*ks.size()+ik );
}

double PairDensity::close( Type type, Part part, size_t iP, size_t ik ) const
{
    if( !has_separation() ) throw Error( "PairDensity: the part of the close pairs was not calculated" );
    const size_t i = ( ( size_t( 2*( Kmax/step+1 )+( split? PairTerms::COUNT : 0 )+part ) )*Ps.size()+iP )*ks.size()+ik;
    return type == ALL? values[0].at( i )+values[1].at( i )+values[2].at( i ) : values[type-PP].at( i );
}

double PairDensity::get( Type type, Part part, int K, size_t iP, size_t ik ) const
{
    const size_t i = index( part, K, iP, ik );
    return type == ALL? values[0].at( i )+values[1].at( i )+values[2].at( i ) : values[type-PP].at( i );
}

double PairDensity::at_angle( Type type, Part part, double costheta, size_t iP, size_t ik ) const
{
    double sum= 0.;
    for( int K= 0; K <= Kmax; K+= step ) {
        sum+= 0.5*get( type, part, K, iP, ik )*gsl_sf_legendre_Pl( K, costheta );
    }
    return sum;
}

const std::array<std::string, PairTerms::COUNT>& PairTerms::names()
{
    static const std::array<std::string, COUNT> n = {{ "central", "tensor", "spiniso", "ce/te", "ce/si", "te/si" }};
    return n;
}

std::array<int,2> pair_projections( PairDensity::Type type )
{
    if( type == PairDensity::ALL ) throw Error( "the files of the two-body drivers are for pp, nn or np pairs, not for their sum" );
    return {{ type == PairDensity::PP? 1 : -1, type == PairDensity::NN? -1 : 1 }};
}

std::string pair_density_file( const std::string& outputdir, const std::string& name, const options::Settings& s, const options::PairGrid& grid, const PairOutput& out, bool three_body )
{
    const std::array<int,2> t = pair_projections( out.type );
    const auto digit = []( bool on ) { return on? "1" : "0"; };
    std::ostringstream tag;
    tag << s.difference( options::Settings() ) << grid.tag() << out.selection.tag() << out.measured.tag() << ( out.two_body? "" : "_3b" ) << ( three_body? "" : "_2b" );
    if( out.odd ) tag << "_odd";
    if( out.Kmax > 0 ) tag << "_K" << out.Kmax;
    for( size_t i= 0; i < out.angles.size(); i++ ) tag << ( i == 0? "_angles" : "-" ) << out.angles[i];
    if( out.separation > 0. ) tag << "_separation" << out.separation;
    if( three_body && !out.triplets ) tag << "_notriplets";
    if( !out.terms ) tag << "_noterms";
    if( out.normalised ) tag << "_normalised";
    return outputdir+"/dens_td."+std::to_string( t[0] )+std::to_string( t[1] )+"."+digit( s.corr.central )+digit( s.corr.tensor )+digit( s.corr.spinisospin )+"."+name+options::file_suffix( tag.str() );
}

std::string pair_header( const PairOutput& out, bool three_body, const options::Settings& s, int A, int Z )
{
    std::ostringstream file;
    const time_t now = time( nullptr );
    char date[80];
    strftime( date, sizeof( date ), "%Y-%m-%d.%X", localtime( &now ) );
    const int t1 = pair_projections( out.type )[0], t2 = pair_projections( out.type )[1];
    const auto number = [&]( int t ) { return t == 1? Z : A-Z; };
    file << provenance::header() << "# " << date << "\n# P= k1+k2, k = (k1-k2)/2 \n# A= " << A << "\t T1= " << t1 << "\t T2= " << t2 << "\t A1= " << number( t1 ) << "\t A2= " << number( t2 ) << "\n";
    file << "# central = " << s.corr.central << "\t tensor = " << s.corr.tensor << "\t spinisospin = " << s.corr.spinisospin << "\n";
    file << "# correlations = " << options::describe( s.corr, options::name( s.central ) ) << ", a = " << s.a << ", b = " << s.b << ", nu = " << s.nu( A ) << "\n# norm = " << out.norm << "\n";
    if( out.selection.any() ) {
        file << "# selection of the correlated pair:" << out.selection.describe() << " (nA, lA: relative state of the bra, nB, lB: of the ket, both before the correlation operator acts)\n";
        if( three_body ) file << "# in the three-body part these are not the quantum numbers of the measured pair\n";
        if( three_body && out.selection.T >= 0 ) file << "# T = 0 and T = 1 do not add up to all T in the three-body part: the interference of the correlated np pairs is missing (its integral is 0)\n";
    }
    if( out.measured.any() ) {
        file << "# selection of the measured pair:" << out.measured.describe() << " (its total spin and isospin; in the three-body part it is not the correlated pair)\n";
        if( three_body && out.triplets && out.type == PairDensity::NP && out.measured.T >= 0 ) {
            file << "# the terms 3b[pp+n] and 3b[np+p], and 3b[nn+p] and 3b[np+n], interfere for given mT: half of the interference is in each column\n";
        }
    }
    if( s.cm ) file << "# without the motion of the centre of mass: P is the pair momentum relative to the nucleus at rest"
                      << ( s.mean_field == options::MeanField::Oscillator? "" : " (approximation: the correction of the oscillator with the same radius)" ) << "\n";
    for( const std::string& line : out.notes ) file << "# " << line << "\n";
    if( !three_body ) file << "# the three-body part is not included\n";
    return file.str();
}

std::string channel_header( const std::vector<int>& split )
{
    std::ostringstream file;
    if( !split.empty() ) {
        file << "# 3b[correlated pair + spectator]: parts of 3b. The measured pair is the spectator and one nucleon of the correlated pair; the other one is not measured\n";
        for( const int c : split ) {
            const SpectatorChannel channel = SpectatorChannel::at( c );
            const auto letter = []( int charge ) { return charge == 0? "p" : "n"; };
            file << "#   3b[" << channel.name() << "]: triplet " << channel.triplet() << ", measured " << PairDensity::names()[1+channel.type()] << " = " << letter( channel.measured )
                 << " of the correlated " << PairDensity::names()[1+channel.correlated()] << " pair and the spectator " << letter( channel.spectator ) << "\n";
        }
    }
    return file.str();
}

std::string term_header( bool two_body, bool three_body )
{
    return std::string( "# central ... te/si: corr" )+( three_body? two_body? " + 3b" : " (3b only)" : "" )+" per correlation function; ce/te, ce/si, te/si are the interference terms. They add up to the correlated part\n";
}

std::string integral_lines(const PairTable& table, const std::vector<int>& split, const std::vector<double>& k, const std::vector<double>& P) {
    const auto has = [&](const char* column) { return std::find(table.columns.begin(), table.columns.end(), column) != table.columns.end(); };
    const double mf = table.integral("mf", k, P), corr = table.integral("corr", k, P), three = table.integral("3b", k, P);
    std::ostringstream lines;
    if (has("mf"))
        lines << "mf integral is " << mf << "\ncor integral is " << corr << "\n";
    if (has("3b"))
        lines << "cor 3b integral is " << three << "\n";
    for (const int c : split) {
        const std::string channel = "3b[" + SpectatorChannel::at(c).name() + "]";
        lines << "cor " << channel << " integral is " << table.integral(channel, k, P) << "\n";
    }
    lines << "tot integral is " << mf + corr + three << "\n";
    return lines.str();
}

double PairTable::integral(const std::string& column, const std::vector<double>& k, const std::vector<double>& P) const {
    const auto found = std::find(columns.begin(), columns.end(), column);
    if (found == columns.end())
        return 0.;
    const std::vector<double>& value = values[found - columns.begin()];
    const auto step = [](const std::vector<double>& x) { return x.size() > 1 ? x[1] - x[0] : 0.; };
    const double cell = step(k) * (P.empty() ? 1. : step(P));
    double sum = 0.;
    for (size_t i = 0; i < value.size(); i++) {
        const double q = k[i % k.size()], Q = P.empty() ? 1. : P[i / k.size()];
        sum += cell * q * q * Q * Q * value[i];
    }
    return sum;
}

std::vector<int> spectator_channels(PairDensity::Type type) {
    std::vector<int> channels;
    for (int c = 0; c < SpectatorChannel::COUNT; c++) {
        if (type - PairDensity::PP == SpectatorChannel::at(c).type())
            channels.push_back(c);
    }
    return channels;
}

PairTable pair_table(const PairDensity& density, const SpectatorGrid* three, const PairOutput& out) {
    if (out.type == PairDensity::ALL)
        throw Error("pair_table: one pair type at a time");
    if( density.kmax() < out.Kmax ) {
        throw Error("pair_table: the multipoles were calculated up to K = " + std::to_string(density.kmax()) + " only");
    }
    if( out.terms && ( ( out.two_body && !density.has_terms() ) || ( three && !three->has_terms() ) ) ) {
        throw Error("pair_table: the terms per correlation function were not calculated");
    }
    if (out.separation != density.separation() && out.two_body) {
        throw Error("pair_table: calculated for another largest separation of the pairs");
    }
    if (density.has_odd() != out.odd || (three && three->has_odd() != out.odd)) {
        throw Error("pair_table: calculated with or without the odd multipoles, not as asked for");
    }
    const size_t momenta = density.k().size(), points = momenta * density.P().size();
    // columns: for every quantity the parts mf, corr, 3b (as far as they are wanted) and, if there are several of them, the total
    const int step = out.odd && out.type == PairDensity::NP ? 1 : 2; // the odd multipoles of pp and nn vanish
    std::vector<std::string> suffixes = { "" };
    for( int K= step; K <= out.Kmax; K+= step ) suffixes.push_back( std::to_string( K ) );
    for( const double angle : out.angles ) {
        std::ostringstream text;
        text << "@" << angle;
        suffixes.push_back( text.str() );
    }
    const size_t multipoles = suffixes.size()-out.angles.size();
    const auto has_total = [&]( size_t quantity ) { return out.two_body && ( quantity == 0 || quantity >= multipoles ); };
    std::vector<std::string> columns;
    for( size_t i= 0; i < suffixes.size(); i++ ) {
        if( out.two_body ) columns.insert( columns.end(), { "mf"+suffixes[i], "corr"+suffixes[i] } );
        if( three ) columns.push_back( "3b"+suffixes[i] );
        if( has_total( i ) ) columns.push_back( "total"+suffixes[i] );
    }

    // the channels of the three-body part of this pair type; their columns come after all others
    const std::vector<int> channels = three ? spectator_channels(out.type) : std::vector<int>();
    const std::vector<int> split = out.triplets? channels : std::vector<int>();
    const size_t split_first = columns.size();
    for( const std::string& suffix : suffixes ) {
        for( const int c : split ) columns.push_back( "3b"+suffix+"["+SpectatorChannel::at( c ).name()+"]" );
    }

    const size_t terms_first = columns.size();
    if( out.terms ) columns.insert( columns.end(), PairTerms::names().begin(), PairTerms::names().end() );
    const size_t close_first = columns.size();
    const bool close = out.separation > 0. && out.two_body;
    if( close ) columns.insert( columns.end(), { "mf_close", "corr_close" } );

    PairTable table;
    table.columns = columns;
    table.values.assign(columns.size(), std::vector<double>(points));
    for (size_t point = 0; point < points; point++) {
        const size_t iP = point / momenta, ik = point % momenta;
        for (int t = 0; t < PairTerms::COUNT && out.terms; t++) {
            double sum = out.two_body ? density.term(out.type, t, iP, ik) : 0.;
            for (const int c : channels)
                sum += three->terms(iP, ik)[t][c];
            table.values[terms_first + t][point] = sum / out.norm;
        }
        for (int p = 0; p < 2 && close; p++)
            table.values[close_first + p][point] = density.close(out.type, PairDensity::Part(p), iP, ik) / out.norm;
        size_t column = 0;
        const auto add = [&](double value) { table.values[column++][point] = value; };
        for (size_t i = 0; i < suffixes.size(); i++) {
            std::array<double, 3> part = {{0., 0., 0.}};
            const SpectatorDensity::Channels three_body = !three ? SpectatorDensity::Channels{} : i < multipoles ? three->multipole(step * (int)i, iP, ik)
                                                                                                                 : three->at_angle(i - multipoles, iP, ik);
            if (i < multipoles) {
                for (int p = 0; p < 2 && out.two_body; p++)
                    part[p] = density.get(out.type, PairDensity::Part(p), step * (int)i, iP, ik) / out.norm;
            } else {
                const double u = std::cos(out.angles[i - multipoles] * M_PI / 180.);
                for (int p = 0; p < 2 && out.two_body; p++)
                    part[p] = density.at_angle(out.type, PairDensity::Part(p), u, iP, ik) / out.norm;
            }
            for (const int c : channels)
                part[2] += three_body[c] / out.norm;
            for (size_t c = 0; c < split.size(); c++)
                table.values[split_first + i * split.size() + c][point] = three_body[split[c]] / out.norm;
            if (out.two_body) {
                add(part[0]);
                add(part[1]);
            }
            if (three)
                add(part[2]);
            if (has_total(i))
                add(part[0] + part[1] + part[2]);
        }
    }
    return table;
}

void write_pair_density(const std::string& name, const PairDensity& density, const SpectatorGrid* three, const PairOutput& out, const options::Settings& s, int A, int Z) {
    write_pair_density(name, pair_table(density, three, out), density, three, out, s, A, Z);
}

void write_pair_density(const std::string& name, const PairTable& table, const PairDensity& density, const SpectatorGrid* three, const PairOutput& out, const options::Settings& s, int A, int Z) {
    const std::vector<double>&ks = density.k(), &Ps = density.P();
    const std::vector<int> split = three && out.triplets ? spectator_channels(out.type) : std::vector<int>();
    std::ofstream file;
    open_out( file, name );
    file << pair_header( out, three != nullptr, s, A, Z );
    if( out.Kmax > 0 || !out.angles.empty() ) {
        file << "# mf, corr, 3b, total: n2(k, P), integrated over the angle theta between k and P = multipole K = 0\n";
        file << "# n2(k, P, theta) = 1/2 sum_K n_K(k, P) P_K(cos theta) pairs per k^2 dk P^2 dP dcos(theta)\n";
    }
    if( out.Kmax > 0 ) {
        file << "# mf<K>, corr<K>, 3b<K>: multipoles n_K. " << ( three? "The sum over K does not end for the three-body part (use angles=)\n" : "\n" );
    }
    if( !out.angles.empty() ) file << "# mf@<theta>, ...: n2(k, P, theta), theta in degrees" << ( out.odd && out.type == PairDensity::NP? "\n" : "; the same for 180-theta\n" );
    if( out.odd && out.type == PairDensity::NP ) {
        file << "# k = (k_n-k_p)/2, neutron minus proton: k_n^2-k_p^2 = 2 k P cos(theta), the neutron is the faster nucleon for theta < 90 degrees. The odd K vanish if protons and neutrons fill the same shells\n";
    }
    file << channel_header( split );
    if( out.terms ) file << term_header( out.two_body, three != nullptr );
    if( out.separation > 0. ) {
        file << "# mf_close, corr_close: the part of mf and corr from pairs with a separation |r1-r2| < " << out.separation << " fm (integral of the Wigner distribution of the relative motion, can be negative); mf - mf_close: the other pairs"
             << ( three? ". The three-body part is not divided\n" : "\n" );
    }
    file << "#P \t k";
    for (const std::string& column : table.columns)
        file << " \t " << column;
    file << "\n";
    for( size_t iP= 0; iP < Ps.size(); iP++ ) {
        for( size_t ik= 0; ik < ks.size(); ik++ ) {
            file << Ps[iP] << "\t" << ks[ik];
            for (const std::vector<double>& value : table.values)
                file << "\t" << value[iP * ks.size() + ik];
            file << "\n";
        }
        file << "\n";
    }
    const std::string summary = integral_lines(table, split, ks, Ps); // the lines of the footer
    std::istringstream lines(summary);
    for( std::string line; std::getline( lines, line ); ) file << "# " << line << "\n";
    close_out( file, name );
    logger::info() << "written to file " << name << "\n"
                   << summary << std::flush;
}
}
