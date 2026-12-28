#include "triplet_relative_density.h"
#include "lca_error.h"
#include "log.h"
#include "provenance.h"
#include "threej.h"
#include "two_body_states.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <vector>
using std::endl;
using std::ofstream;
using std::stringstream;

namespace {
lca::StateSelection selection( const lca::TripletRelativeParams& p )
{
    return { p.nA, p.lA, p.nB, p.lB, p.S, p.T };
}

/// Without selected n, l (or with the same for bra and ket) the terms with the correlation operator on the left and on the right are equal: one is calculated, twice
bool symmetric( const lca::TripletRelativeParams& p )
{
    return p.nA == p.nB && p.lA == p.lB;
}

/// Orders of the Bessel functions of one integral of lca::TripletRelativeIntegral
struct Orders {
    int l, la, k;
};

/// Add an integral with state A first
template <class State> void add( lca::TripletRelativeIntegral* integral, const State& a, const State& b, const Orders& o, double value )
{
    integral->add( a.getn12(), a.getl12(), a.getn123(), a.getl123(), b.getn12(), b.getl12(), b.getn123(), b.getl123(), o.l, o.la, o.k, value );
}

/**
 * Angular part of one term of the three-body part: spins and projections summed.
 *
 * lpA, lpB: orbital momenta of the pair (1,2) after the correlation operators; q: multipole of the plane wave; S: spin of the measured pair (-1: all)
 */
template <class State> double angular_sum( const State& a, const State& b, int lpA, int lpB, int q, const Orders& o, int S )
{
    threej& w= threej::threejs;
    const int LA= a.getl123(), LB= b.getl123(), SA= a.getS12(), SB= b.getS12(), jA= a.getj12(), jB= b.getj12();
    const double parity= w.get( 2*LA, 2*o.l, 2*q, 0, 0, 0 )*w.get( 2*LB, 2*o.la, 2*q, 0, 0, 0 )*w.get( 2*lpA, 2*o.la, 2*o.k, 0, 0, 0 )*w.get( 2*lpB, 2*o.l, 2*o.k, 0, 0, 0 );
    if( parity == 0. ) return 0.;
    double sum= 0.;
    for( int MSA= -SA; MSA <= SA; MSA++ ) {
        for( int MSB= -SB; MSB <= SB; MSB++ ) {
            const double spin= S < 0 ? MSA == MSB : lca::measured_pair_weight( SA, MSA, a.gettwo_ms3(), SB, MSB, b.gettwo_ms3(), S );
            if( spin == 0. ) continue;
            const int mlpA= a.getmj12()-MSA, mlpB= b.getmj12()-MSB;
            const double cg= w.get( 2*lpA, 2*SA, 2*jA, 2*mlpA, 2*MSA, -2*a.getmj12() )*w.get( 2*lpB, 2*SB, 2*jB, 2*mlpB, 2*MSB, -2*b.getmj12() );
            if( cg == 0. ) continue;
            for( int mq= -q; mq <= q; mq++ ) {
                const int ml= -mq-a.getml123(), mla= -mq-b.getml123(), mk= -ml-mlpB;
                sum+= spin*cg*w.get( 2*LA, 2*o.l, 2*q, 2*a.getml123(), 2*ml, 2*mq )*w.get( 2*LB, 2*o.la, 2*q, 2*b.getml123(), 2*mla, 2*mq )
                      *w.get( 2*lpA, 2*o.la, 2*o.k, 2*mlpA, 2*mla, 2*mk )*w.get( 2*lpB, 2*o.l, 2*o.k, 2*mlpB, 2*ml, 2*mk );
            }
        }
    }
    const double dimensions= std::sqrt( ( 2.*jA+1. )*( 2.*jB+1. )*( 2.*LA+1. )*( 2.*LB+1. )*( 2.*lpA+1. )*( 2.*lpB+1. ) )*( 2*o.l+1 )*( 2*o.la+1 )*( 2*q+1 )*( 2*o.k+1 );
    const int phase= a.getmj12()+b.getmj12()+lpA+lpB+SA+SB;
    return ( phase%2 ? -1. : 1. )*parity*dimensions*sum;
}
}

lca::TripletRelativeDensity::TripletRelativeDensity(Nucleus* nucleus, const options::Settings& s, double norm)
    : operator_virtual( nucleus, s, norm ), qmax( s.qmax ), wf( s.central, nu )
{
    lca::logger::debug() << "[lca::TripletRelativeDensity] rel density operator made" << endl;
}

void lca::TripletRelativeDensity::write( const char* outputdir, const char* name, int nA, int lA, int nB, int lB, int S, int T, double* intmf, double* int2b, double* int3b, bool two_body, bool three_body )
{
    if( settings.grid.kmax > K_LIMIT ) {
        throw lca::Error( "lca::TripletRelativeDensity: kmax must be at most " + std::to_string( (int)K_LIMIT ) + " fm^-1" );
    }
    const std::vector<double> ks= settings.grid.k();
    //create File
    int t1= nucleus->getT1();
    int t2= nucleus->getT2();
    stringstream filename;
    filename << outputdir << "/dens_rel." << t1 << t2 << ".";
    filename << central << tensor << spinisospin << "."  << name;
    filename << "." << nA << lA << nB << lB;
    filename << "." << S << T;
    options::Settings standard;
    standard.qmax= QMAX;
    filename << options::file_suffix( settings.difference( standard ) + ( two_body ? "" : "_3b" ) + ( three_body ? "" : "_2b" ) + ( norm != 1. ? "_normalised" : "" ) );
    ofstream file; lca::open_out( file, filename.str() );

    time_t now = time(nullptr);
    struct tm tstruct;
    char buf[80];
    tstruct = *localtime(&now);
    strftime(buf, sizeof(buf), "%Y-%m-%d.%X", &tstruct );

    //create heading
    file << provenance::header();
    file << "# " <<  buf << endl;
    file << "# P = k1+k2, k = (k1-k2)/2 " << endl;
    file << "# qmax = " << qmax << endl;
    file << "# nAlA = " << nA << lA << endl;
    file << "# nBlB = " << nB << lB << endl;
    file << "# S, T = " << S  << ", " << T << endl;
    file << "# A    = " << nucleus->getA();
    file << "     T1= " << t1;
    file << "     T2= " << t2;
    file << "     A1= " << nucleus->getA1();
    file << "     A2= " << nucleus->getA2() << endl;
    file << "# central = " << central;
    file << "    tensor = " << tensor;
    file << "    spinisospin = " << spinisospin;
    file << endl;
    file << "# correlations = " << options::describe( settings.corr, options::name( settings.central ) ) << ", a = " << settings.a << ", b = " << settings.b << ", nu = " << nu << endl;
    file << "# norm = " << norm << endl;
    if( !two_body ) file << "# parts = 3b: mean field and two-body part not calculated (0)" << endl;
    if( !three_body ) file << "# parts = 2b: three-body part not calculated (0), also not in the columns per correlation function" << endl;
    file << "#  " << std::setw( 6) << "k ";
    file << "   " << std::setw(10) << "mf";
    file << "   " << std::setw(10) << "corr";
    file << "   " << std::setw(10) << "3b corr";
    file << "   " << std::setw(10) << "total";
    file << "   " << std::setw(10) << "central";
    file << "   " << std::setw(10) << "tensor";
    file << "   " << std::setw(10) << "spiniso";
    file << "   " << std::setw(10) << "ce/te";
    file << "   " << std::setw(10) << "ce/si";
    file << "   " << std::setw(10) << "te/si ";
    file << endl;
    const double kstep = settings.grid.kstep;
    const int digits = options::grid_precision( ks );

    /*
     * Three-body part: the sum over the triplets does not return a value (as in lca::TwoBodyNorm), it stores the strengths of the
     * radial integrals in the lca::TripletRelativeIntegral objects of the lca::TripletRelativeParams. The integrals are calculated afterwards, per k.
     */

    lca::logger::debug() << "[density rel] start initialization" << endl;
    enum { IC, IT, IS, ICC, ICT, ICS, ITT, ITS, ISS, INTEGRALS }; // order of lca::TripletRelativeParams
    std::vector<std::unique_ptr<lca::TripletRelativeIntegral>> integrals;
    for( int i= 0; i < INTEGRALS; i++ ) integrals.push_back( std::make_unique<lca::TripletRelativeIntegral>( nu ) );
    const auto params_at= [&]( double k ) {
        return lca::TripletRelativeParams{ k, nA, lA, nB, lB, S, T, integrals[IC].get(), integrals[IT].get(), integrals[IS].get(), integrals[ICC].get(), integrals[ICT].get(),
                                integrals[ICS].get(), integrals[ITT].get(), integrals[ITS].get(), integrals[ISS].get() };
    };
    lca::logger::debug() << "[density rel] init 3b " << endl;
    if( three_body ) sum_me_3b_corr_coefs( params_at( 0. ) );
    for( auto& i : integrals ) i->prepare();
    lca::logger::debug() << "[density rel] initialization done ... " << endl;

    /*
     * All the to-be-calculated integrals and their prefactors are known
     * So it is time to perform the integrations for all values "k" (or "p" )
     * And write it out to file
     */
    struct Row {
        double k, mf;
        double two[6], three[6]; // central, tensor, spin-isospin, central-tensor, central-spin-isospin, tensor-spin-isospin
    };
    std::vector<Row> rows( ks.size() );

    // mean field and two-body part: serial in k, because the switches of the correlation functions are changed (the sums are parallel)
    for( size_t int_k= 0; int_k< rows.size(); int_k++ ) {
        // k = |k1 - k2|/2, but the calculations are in Jacobi coordinates: |k1-k2|/sqrt(2)
        double k= ks[int_k];
        rows[int_k]= { k, 0., {}, {} };
        if( !two_body ) continue;
        const lca::TripletRelativeParams drp= params_at( k*sqrt(2) );
        double mf= sum_me( drp );

        // the two-body part per combination of correlation functions: from calculations with some of them switched off
        const bool on[3]= { central, tensor, spinisospin };
        const auto with= [&]( bool c, bool t, bool s ) {
            if( ( c && !on[0] ) || ( t && !on[1] ) || ( s && !on[2] ) ) return 0.;
            central= c;
            tensor= t;
            spinisospin= s;
            const double sum= sum_me_corr_coefs( drp );
            central= on[0];
            tensor= on[1];
            spinisospin= on[2];
            return sum;
        };
        const double corr_c= with( true, false, false );
        const double corr_t= with( false, true, false );
        const double corr_s= with( false, false, true );
        const double corr_ct= on[0] && on[1] ? with( true, true, false )-corr_c-corr_t : 0.;
        const double corr_cs= on[0] && on[2] ? with( true, false, true )-corr_c-corr_s : 0.;
        const double corr_ts= on[1] && on[2] ? with( false, true, true )-corr_t-corr_s : 0.;

        rows[int_k]= { k, mf, { corr_c, corr_t, corr_s, corr_ct, corr_cs, corr_ts }, {} };
    }
    lca::logger::debug() << "[lca::TripletRelativeDensity] mean field and two-body part done" << endl;

    #pragma omp parallel for schedule(dynamic, 1)
    for( int int_k= 0; int_k< (int)rows.size(); int_k++ ) {
        if( !three_body ) continue;
        // chi at the momentum 2k: a sqrt(2) from the Jacobi coordinates and a sqrt(2) between thesis Eq. (D.34) (one-body) and (D.66)
        const double p= 2*rows[int_k].k;
        density_ob_integrand_cf cf0( A, p, lca::no_correlation, nu );
        density_ob_integrand_cf cfc( A, p, central_type == options::Central::HardCore ? lca::min_central_fit_Hard : lca::min_central_fit_VMC, nu );
        density_ob_integrand_cf cft( A, p, lca::tensor_fit, nu );
        density_ob_integrand_cf cfs( A, p, lca::spinisospin_fit, nu );
        // first argument: function of state A (with la), second: of state B (with l); the linear terms are correlated in A
        const double three[6]= { 2*integrals[IC]->get( cfc, cf0 )+ integrals[ICC]->get( cfc, cfc ),
                                 2*integrals[IT]->get( cft, cf0 )+ integrals[ITT]->get( cft, cft ),
                                 2*integrals[IS]->get( cfs, cf0 )+ integrals[ISS]->get( cfs, cfs ),
                                 integrals[ICT]->get( cfc, cft ),
                                 integrals[ICS]->get( cfc, cfs ),
                                 integrals[ITS]->get( cft, cfs ) };
        for( int c= 0; c< 6; c++ ) {
            rows[int_k].three[c]= three[c]*3*2/M_PI*8/norm;
        }
    }

    double integral= 0, integral_mf= 0, integral_3b= 0;
    for( const Row& row : rows ) {
        double corr= 0, corr_3b= 0;
        for( int c= 0; c< 6; c++ ) {
            corr+= row.two[c];
            corr_3b+= row.three[c];
        }
        file << std::scientific << std::setprecision(digits) << std::setw(10) << row.k << std::setprecision(3);
        for( double value : { row.mf, corr, corr_3b, row.mf+corr+corr_3b } ) {
            file << "   " << std::setw(10) << value*sqrt(8);
        }
        for( int c= 0; c< 6; c++ ) {
            file << "   " << std::setw(10) << ( row.two[c]+row.three[c] )*sqrt(8);
        }
        file << endl;
        integral_mf += kstep*row.k*row.k*row.mf*sqrt(8);
        integral    += kstep*row.k*row.k*corr*sqrt(8);
        integral_3b += kstep*row.k*row.k*corr_3b*sqrt(8);
    }

    file << "# mf integral is " << integral_mf << endl;
    file << "# cor integral is " << integral << endl;
    file << "# cor 3b integral is " << integral_3b << endl;
    file << "# tot integral is " << integral+ integral_mf+ integral_3b << endl;
    file << "# elapsed time is: " << std::fixed << difftime(time(nullptr),now) << " s " << endl;
    lca::close_out( file, filename.str() );
    lca::logger::info() << "[lca::TripletRelativeDensity] written to file " << filename.str().c_str() << endl;
    lca::logger::info() << "[lca::TripletRelativeDensity] mf integral is " << integral_mf << endl;
    lca::logger::info() << "[lca::TripletRelativeDensity] corr integral is " << integral << endl;
    lca::logger::info() << "[lca::TripletRelativeDensity] corr 3b integral is " << integral_3b << endl;
    lca::logger::info() << "[lca::TripletRelativeDensity] total integral is " << integral+ integral_mf+ integral_3b << endl;
    if( intmf ) *intmf= integral_mf;
    if( int2b ) *int2b= integral;
    if( int3b ) *int3b= integral_3b;
}


double lca::TripletRelativeDensity::get_me( Pair* pair, const lca::TripletRelativeParams& params )
{
    // the averages over the directions of k and P give deltas in j, mj, l, S and in L, ML, the integral over P one in N; then n is equal too (energy)
    const lca::StateSelection s= selection( params );
    return lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) {
        const bool equal= lca::same_channel( a, b ) && a.getN() == b.getN() && a.getl() == b.getl();
        if( !equal || !lca::selected( s, a, b ) ) return 0.;
        const int l= a.getl();
        return value*wf.bare.get( a.getn(), l, l, params.k )*wf.bare.get( b.getn(), l, l, params.k );
    } );
}

template <class State> double lca::TripletRelativeDensity::linear( const State& correlated, const State& bare, double p ) const
{
    // the integral over P gives the delta in N, and a factor pi/2 that cancels the 2/pi of the Fourier transform
    if( !lca::same_channel( correlated, bare ) || correlated.getN() != bare.getN() ) return 0.;
    const double wave= correlated_wave( wf, correlated, bare.getl(), p );
    return wave == 0. ? 0. : wave*wf.bare.get( bare.getn(), bare.getl(), bare.getl(), p );
}

template <class State> double lca::TripletRelativeDensity::quadratic( const State& a, const State& b, double p ) const
{
    if( !lca::same_channel( a, b ) || a.getN() != b.getN() ) return 0.;
    return correlated_product( wf, a, b, p );
}

double lca::TripletRelativeDensity::get_me_corr_left( Pair* pair, const lca::TripletRelativeParams& params )
{
    const double factor= symmetric( params ) ? 2. : 1.;
    return factor*lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) { return lca::selected( selection( params ), a, b ) ? value*linear( a, b, params.k ) : 0.; } );
}

double lca::TripletRelativeDensity::get_me_corr_right( Pair* pair, const lca::TripletRelativeParams& params )
{
    if( symmetric( params ) ) return 0.;
    return lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) { return lca::selected( selection( params ), a, b ) ? value*linear( b, a, params.k ) : 0.; } );
}

double lca::TripletRelativeDensity::get_me_corr_both( Pair* pair, const lca::TripletRelativeParams& params )
{
    return lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) { return lca::selected( selection( params ), a, b ) ? value*quadratic( a, b, params.k ) : 0.; } );
}

double lca::TripletRelativeDensity::get_me_corr_left( Paircoef* pc1, Paircoef* pc2, const lca::TripletRelativeParams& params, double val )
{
    const double factor= symmetric( params ) ? 2. : 1.;
    return lca::selected( selection( params ), *pc1, *pc2 ) ? factor*val*linear( *pc1, *pc2, params.k ) : 0.;
}

double lca::TripletRelativeDensity::get_me_corr_right( Paircoef* pc1, Paircoef* pc2, const lca::TripletRelativeParams& params, double val )
{
    if( symmetric( params ) || !lca::selected( selection( params ), *pc1, *pc2 ) ) return 0.;
    return val*linear( *pc2, *pc1, params.k );
}

double lca::TripletRelativeDensity::get_me_corr_both( Paircoef* pc1, Paircoef* pc2, const lca::TripletRelativeParams& params, double val )
{
    return lca::selected( selection( params ), *pc1, *pc2 ) ? val*quadratic( *pc1, *pc2, params.k ) : 0.;
}

template <class State, class Partial, class Add>
void lca::TripletRelativeDensity::sum_multipoles( const State& a, const State& b, int S, double val, const Partial& partial_waves, const Add& add_term ) const
{
    if( a.getN123() != b.getN123() || a.getL123() != b.getL123() || a.getML123() != b.getML123() ) return;
    if( S < 0 && ( a.gettwo_ms3() != b.gettwo_ms3() || a.getS12() != b.getS12() ) ) return;
    const int LA= a.getl123(), LB= b.getl123();
    for( int q= 0; q <= qmax; q++ ) {
        for( int l= std::abs( LA-q ); l <= LA+q; l++ ) {
            for( int la= std::abs( LB-q ); la <= LB+q; la++ ) {
                // i^(LA-LB) i^(l-la): each can be imaginary if S or T of the measured pair is selected (states of (1,2) of opposite parity interfere), the product is real
                if( ( LA-LB+l-la )%2 ) continue;
                const double phase= ( LA-LB+l-la )%4 ? -2. : 2.;
                for( const std::array<int, 2>& lp : partial_waves ) {
                    for( int k= std::max( std::abs( lp[1]-l ), std::abs( lp[0]-la ) ); k <= std::min( lp[1]+l, lp[0]+la ); k++ ) {
                        const Orders orders= { l, la, k };
                        const double sum= angular_sum( a, b, lp[0], lp[1], q, orders, S );
                        if( std::fabs( sum ) >= 1e-10 ) add_term( lp[0], lp[1], orders, val*phase*sum );
                    }
                }
            }
        }
    }
}

template <class State> std::array<double, 3> lca::TripletRelativeDensity::operators( const State& s, int lp ) const
{
    std::array<double, 3> me;
    for( int c= 0; c < CORRELATIONS; c++ ) me[c]= correlation_me( c, lp, s.getl12(), s.getS12(), s.getj12(), s.getT12() );
    return me;
}

template <class State> std::vector<int> lca::TripletRelativeDensity::partial_waves( const State& s ) const
{
    std::vector<int> waves;
    for( int lp= std::max( 0, s.getj12()-1 ); lp <= s.getj12()+1; lp++ ) {
        const std::array<double, 3> me= operators( s, lp );
        if( me[CENTRAL] != 0. || me[TENSOR] != 0. || me[SPINISOSPIN] != 0. ) waves.push_back( lp );
    }
    return waves;
}

template <class State> void lca::TripletRelativeDensity::three_linear( const State& a, const State& b, const lca::TripletRelativeParams& params, double val ) const
{
    // operator_virtual takes this term twice instead of the operator on the left and on the right: both orders of A and B, averaged
    val*= lca::weight_12( selection( params ), a, b )*lca::isospin_weight( a, b, params.T );
    if( val == 0. ) return;
    std::vector<std::array<int, 2>> waves;
    for( int lp : partial_waves( a ) ) waves.push_back( { lp, b.getl12() } );
    lca::TripletRelativeIntegral* const target[CORRELATIONS]= { params.ic, params.it, params.is };
    sum_multipoles( a, b, params.S, val, waves, [&]( int lpA, int, const Orders& orders, double value ) {
        const std::array<double, 3> me= operators( a, lpA );
        for( int c= 0; c < CORRELATIONS; c++ ) {
            if( me[c] != 0. ) add( target[c], a, b, orders, me[c]*value );
        }
    } );
}

template <class State> void lca::TripletRelativeDensity::three_quadratic( const State& a, const State& b, const lca::TripletRelativeParams& params, double val ) const
{
    if( !lca::selected_12( selection( params ), a, b ) ) return;
    val*= lca::isospin_weight( a, b, params.T );
    if( val == 0. ) return;
    std::vector<std::array<int, 2>> waves;
    for( int lpA : partial_waves( a ) ) {
        for( int lpB : partial_waves( b ) ) waves.push_back( { lpA, lpB } );
    }
    lca::TripletRelativeIntegral* const target[CORRELATIONS][CORRELATIONS]= { { params.icc, params.ict, params.ics }, { nullptr, params.itt, params.its }, { nullptr, nullptr, params.iss } };
    sum_multipoles( a, b, params.S, val, waves, [&]( int lpA, int lpB, const Orders& orders, double value ) {
        const std::array<double, 3> left= operators( a, lpA ), right= operators( b, lpB );
        for( int c= 0; c < CORRELATIONS; c++ ) {
            for( int d= 0; d < CORRELATIONS; d++ ) {
                const double me= left[c]*right[d];
                if( me == 0. ) continue;
                // an integral has the functions in the order central, tensor, spin-isospin: otherwise A and B are interchanged
                if( c <= d ) add( target[c][d], a, b, orders, me*value );
                else add( target[d][c], b, a, Orders{ orders.la, orders.l, orders.k }, me*value );
            }
        }
    } );
}

double lca::TripletRelativeDensity::get_me_3b_corr_left( Triplet* triplet, const lca::TripletRelativeParams& params )
{
    return lca::sum_states( triplet, [&]( const Threebodycoef& a, const Threebodycoef& b, double value ) { three_linear( a, b, params, value ); return 0.; } );
}

double lca::TripletRelativeDensity::get_me_3b_corr_both( Triplet* triplet, const lca::TripletRelativeParams& params )
{
    return lca::sum_states( triplet, [&]( const Threebodycoef& a, const Threebodycoef& b, double value ) { three_quadratic( a, b, params, value ); return 0.; } );
}

double lca::TripletRelativeDensity::get_me_3b_corr_left( Tripletcoef* tc1, Tripletcoef* tc2, const lca::TripletRelativeParams& params, double val )
{
    three_linear( *tc1, *tc2, params, val );
    return 0.;
}

double lca::TripletRelativeDensity::get_me_3b_corr_both( Tripletcoef* tc1, Tripletcoef* tc2, const lca::TripletRelativeParams& params, double val )
{
    three_quadratic( *tc1, *tc2, params, val );
    return 0.;
}
