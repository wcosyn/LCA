#include "two_body_norm.h"
#include "correlation_functions.h"
#include "log.h"
#include "norm_laguerre.h"
#include "threej.h"
#include "two_body_states.h"
#include <cmath>
#include <iostream>
using std::endl;

namespace {
lca::StateSelection selection( const lca::TwoBodyNormParams& p )
{
    return { p.nA, p.lA, p.nB, p.lB, p.S, p.T };
}

/**
 * Spin factor between two states of a triplet whose pair (1,2) has the orbital momentum k after the correlation operators, summed over its projection:
 * 1 without selection (the states are equal then, see same_spectator), else the projection of the measured pair on the spin S.
 */
template <class State> double spin_weight( const State& a, const State& b, int k, int S )
{
    if( S < 0 ) return 1.;
    const int SA= a.getS12(), SB= b.getS12(), jA= a.getj12(), jB= b.getj12(), mjA= a.getmj12(), mjB= b.getmj12();
    double sum= 0.;
    for( int mk= -k; mk <= k; mk++ ) {
        const int MSA= mjA-mk, MSB= mjB-mk;
        if( std::abs( MSA ) > SA || std::abs( MSB ) > SB ) continue;
        const double weight= lca::measured_pair_weight( SA, MSA, a.gettwo_ms3(), SB, MSB, b.gettwo_ms3(), S );
        if( weight == 0. ) continue;
        sum+= weight*threej::threejs.get( 2*k, 2*SA, 2*jA, 2*mk, 2*MSA, -2*mjA )*threej::threejs.get( 2*k, 2*SB, 2*jB, 2*mk, 2*MSB, -2*mjB );
    }
    const int phase= mjA+mjB+SA+SB;
    return ( phase%2 ? -1. : 1. )*std::sqrt( ( 2.*jA+1. )*( 2.*jB+1. ) )*sum;
}

/// The norm operator leaves nucleon 3 alone: deltas in its orbital state and that of the c.m., and in the spin state if S of the measured pair is not selected
template <class State> bool same_spectator( const State& a, const State& b, int S )
{
    if( a.getN123() != b.getN123() || a.getL123() != b.getL123() || a.getML123() != b.getML123() ) return false;
    if( a.getn123() != b.getn123() || a.getl123() != b.getl123() || a.getml123() != b.getml123() ) return false;
    return S >= 0 || ( a.gettwo_ms3() == b.gettwo_ms3() && a.getS12() == b.getS12() && a.getj12() == b.getj12() && a.getmj12() == b.getmj12() );
}
}

lca::TwoBodyNorm::TwoBodyNorm( Nucleus* nucleus, const options::Settings& s )
    : operator_virtual( nucleus, s, 1. )
{
    // f_c = -g_c, f_t, f_s as polynomials in sqrt(nu) r times a Gaussian
    for( int i= 0; i < POWERS; i++ ) {
        const double scale= std::pow( nu, -0.5*i );
        linear[CENTRAL].power.push_back( -lca::get_central_pow( i, central_type )*scale );
        linear[TENSOR].power.push_back( lca::get_tensor_pow( i )*scale );
        linear[SPINISOSPIN].power.push_back( lca::get_spinisospin_pow( i )*scale );
    }
    linear[CENTRAL].exponent= lca::get_central_exp( central_type )/nu;
    linear[TENSOR].exponent= lca::get_tensor_exp()/nu;
    linear[SPINISOSPIN].exponent= lca::get_spinisospin_exp()/nu;
    for( int c= 0; c < CORRELATIONS; c++ ) {
        for( int d= 0; d < CORRELATIONS; d++ ) {
            Function& f= product[c][d];
            f.exponent= linear[c].exponent+linear[d].exponent;
            f.power.assign( 2*POWERS-1, 0. );
            for( int i= 0; i < POWERS; i++ ) {
                for( int j= 0; j < POWERS; j++ ) f.power[i+j]+= linear[c].power[i]*linear[d].power[j];
            }
        }
    }
    lca::logger::debug() << "lca::TwoBodyNorm operator made" << endl;
}

double lca::TwoBodyNorm::radial( int nA, int lA, int nB, int lB, const Function& f )
{
    std::vector<double> scratch_a, scratch_b;
    const std::vector<double>& a= lca::norm_laguerre( nA, lA, scratch_a );
    const std::vector<double>& b= lca::norm_laguerre( nB, lB, scratch_b );
    double sum= 0.;
    for( int m= 0; m <= nA+nB; m++ ) { // power lA+lB+2m of the two oscillator functions
        double c= 0.;
        for( int i= std::max( 0, m-nB ); i <= std::min( m, nA ); i++ ) c+= a[i]*b[m-i];
        for( size_t i= 0; i < f.power.size(); i++ ) {
            if( f.power[i] == 0. ) continue;
            const int two_n= 3+lA+lB+2*m+(int)i;
            sum+= c*f.power[i]*lca::hiGamma( two_n )*std::pow( 1.+f.exponent, -0.5*two_n );
        }
    }
    return 0.5*sum;
}

double lca::TwoBodyNorm::get_me( Pair* pair, const lca::TwoBodyNormParams& params )
{
    const lca::StateSelection s= selection( params );
    return 2./A/( A-1 )*lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) {
        const bool equal= lca::same_channel( a, b ) && a.getN() == b.getN() && a.getn() == b.getn() && a.getl() == b.getl();
        return equal && lca::selected( s, a, b ) ? value : 0.;
    } );
}

template <class State> double lca::TwoBodyNorm::linear_me( const State& correlated, const State& bare ) const
{
    if( !lca::same_channel( correlated, bare ) || correlated.getN() != bare.getN() ) return 0.;
    double sum= 0.;
    for( int c= 0; c < CORRELATIONS; c++ ) {
        const double me= correlation_me( c, bare.getl(), correlated.getl(), bare.getS(), bare.getj(), bare.getT() );
        if( me != 0. ) sum+= me*radial( correlated.getn(), correlated.getl(), bare.getn(), bare.getl(), linear[c] );
    }
    return 2./A/( A-1 )*sum;
}

template <class State> double lca::TwoBodyNorm::quadratic_me( const State& a, const State& b ) const
{
    if( !lca::same_channel( a, b ) || a.getN() != b.getN() ) return 0.;
    const int S= a.getS(), j= a.getj(), T= a.getT();
    double sum= 0.;
    for( int c= 0; c < CORRELATIONS; c++ ) {
        for( int d= 0; d < CORRELATIONS; d++ ) {
            double me= 0.; // sum over the partial waves after the operators
            for( int k= std::max( 0, j-1 ); k <= j+1; k++ ) me+= correlation_me( c, k, a.getl(), S, j, T )*correlation_me( d, k, b.getl(), S, j, T );
            if( me != 0. ) sum+= me*radial( a.getn(), a.getl(), b.getn(), b.getl(), product[c][d] );
        }
    }
    return 2./A/( A-1 )*sum;
}

template <class State> double lca::TwoBodyNorm::three_linear( const State& a, const State& b, const lca::TwoBodyNormParams& params ) const
{
    if( !same_spectator( a, b, params.S ) ) return 0.;
    const double weight= lca::weight_12( selection( params ), a, b )*lca::isospin_weight( a, b, params.T );
    if( weight == 0. ) return 0.;
    const int l= b.getl12(); // the correlation operator acts on A
    double sum= 0.;
    for( int c= 0; c < CORRELATIONS; c++ ) {
        const double me= correlation_me( c, l, a.getl12(), a.getS12(), a.getj12(), a.getT12() );
        if( me != 0. ) sum+= me*radial( a.getn12(), a.getl12(), b.getn12(), l, linear[c] );
    }
    if( sum == 0. ) return 0.;
    return three_body_factor()*weight*spin_weight( a, b, l, params.S )*sum;
}

template <class State> double lca::TwoBodyNorm::three_quadratic( const State& a, const State& b, const lca::TwoBodyNormParams& params ) const
{
    if( !same_spectator( a, b, params.S ) || !lca::selected_12( selection( params ), a, b ) ) return 0.;
    const double weight= lca::isospin_weight( a, b, params.T );
    if( weight == 0. ) return 0.;
    double me[CORRELATIONS][CORRELATIONS]= {};
    for( int k= std::max( 0, std::max( a.getj12(), b.getj12() )-1 ); k <= std::min( a.getj12(), b.getj12() )+1; k++ ) {
        const double spin= spin_weight( a, b, k, params.S );
        for( int c= 0; c < CORRELATIONS; c++ ) {
            const double left= spin*correlation_me( c, k, a.getl12(), a.getS12(), a.getj12(), a.getT12() );
            if( left == 0. ) continue;
            for( int d= 0; d < CORRELATIONS; d++ ) me[c][d]+= left*correlation_me( d, k, b.getl12(), b.getS12(), b.getj12(), b.getT12() );
        }
    }
    double sum= 0.;
    for( int c= 0; c < CORRELATIONS; c++ ) {
        for( int d= 0; d < CORRELATIONS; d++ ) {
            if( me[c][d] != 0. ) sum+= me[c][d]*radial( a.getn12(), a.getl12(), b.getn12(), b.getl12(), product[c][d] );
        }
    }
    return three_body_factor()*weight*sum;
}

double lca::TwoBodyNorm::get_me_corr_left( Pair* pair, const lca::TwoBodyNormParams& params )
{
    return lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) { return lca::selected( selection( params ), a, b ) ? value*linear_me( a, b ) : 0.; } );
}

double lca::TwoBodyNorm::get_me_corr_right( Pair* pair, const lca::TwoBodyNormParams& params )
{
    return lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) { return lca::selected( selection( params ), a, b ) ? value*linear_me( b, a ) : 0.; } );
}

double lca::TwoBodyNorm::get_me_corr_both( Pair* pair, const lca::TwoBodyNormParams& params )
{
    return lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) { return lca::selected( selection( params ), a, b ) ? value*quadratic_me( a, b ) : 0.; } );
}

double lca::TwoBodyNorm::get_me_corr_left( Paircoef* pc1, Paircoef* pc2, const lca::TwoBodyNormParams& params, double val )
{
    return lca::selected( selection( params ), *pc1, *pc2 ) ? val*linear_me( *pc1, *pc2 ) : 0.;
}

double lca::TwoBodyNorm::get_me_corr_right( Paircoef* pc1, Paircoef* pc2, const lca::TwoBodyNormParams& params, double val )
{
    return lca::selected( selection( params ), *pc1, *pc2 ) ? val*linear_me( *pc2, *pc1 ) : 0.;
}

double lca::TwoBodyNorm::get_me_corr_both( Paircoef* pc1, Paircoef* pc2, const lca::TwoBodyNormParams& params, double val )
{
    return lca::selected( selection( params ), *pc1, *pc2 ) ? val*quadratic_me( *pc1, *pc2 ) : 0.;
}

double lca::TwoBodyNorm::get_me_3b_corr_left( Triplet* triplet, const lca::TwoBodyNormParams& params )
{
    return lca::sum_states( triplet, [&]( const Threebodycoef& a, const Threebodycoef& b, double value ) { return value*three_linear( a, b, params ); } );
}

double lca::TwoBodyNorm::get_me_3b_corr_both( Triplet* triplet, const lca::TwoBodyNormParams& params )
{
    return lca::sum_states( triplet, [&]( const Threebodycoef& a, const Threebodycoef& b, double value ) { return value*three_quadratic( a, b, params ); } );
}

double lca::TwoBodyNorm::get_me_3b_corr_left( Tripletcoef* tc1, Tripletcoef* tc2, const lca::TwoBodyNormParams& params, double val )
{
    return val*three_linear( *tc1, *tc2, params );
}

double lca::TwoBodyNorm::get_me_3b_corr_both( Tripletcoef* tc1, Tripletcoef* tc2, const lca::TwoBodyNormParams& params, double val )
{
    return val*three_quadratic( *tc1, *tc2, params );
}
