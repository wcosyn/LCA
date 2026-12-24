#include "log.h"
#include "density_td.h"
#include "lca_error.h"
#include "two_body_states.h"

#include <iostream>
using std::endl;

density_td::density_td(Nucleus* nucleus, const options::Settings& s, double norm)
    : operator_virtual( nucleus, s, norm ), wf( s.central, nu )
{
    lca::logger::debug() << "td density operator made" << endl;

}

double density_td::com( int NA, int NB, int L, double P ) const
{
    return wf.bare.get( NA, L, L, P )*wf.bare.get( NB, L, L, P );
}

double density_td::get_me( Pair* pair, const dens_td_params& params )
{
    // the averages over the directions of k and P give deltas in j, mj, l, S and in L, ML
    return lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) {
        if( !lca::same_channel( a, b ) || a.getl() != b.getl() ) return 0.;
        const int l= a.getl();
        return value*com( a.getN(), b.getN(), a.getL(), params.P )*wf.bare.get( a.getn(), l, l, params.k )*wf.bare.get( b.getn(), l, l, params.k );
    } );
}

template <class State> double density_td::linear( const State& correlated, const State& bare, const dens_td_params& params ) const
{
    if( !lca::same_channel( correlated, bare ) ) return 0.;
    const double wave= correlated_wave( wf, correlated, bare.getl(), params.k );
    if( wave == 0. ) return 0.;
    return wave*wf.bare.get( bare.getn(), bare.getl(), bare.getl(), params.k )*com( correlated.getN(), bare.getN(), bare.getL(), params.P );
}

template <class State> double density_td::quadratic( const State& a, const State& b, const dens_td_params& params ) const
{
    if( !lca::same_channel( a, b ) ) return 0.;
    return correlated_product( wf, a, b, params.k )*com( a.getN(), b.getN(), a.getL(), params.P );
}

double density_td::get_me_corr_left( Pair* pair, const dens_td_params& params )
{
    return lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) { return value*linear( a, b, params ); } );
}

double density_td::get_me_corr_right( Pair* pair, const dens_td_params& params )
{
    return get_me_corr_left( pair, params ); // no selections: the two orders are equal
}

double density_td::get_me_corr_both( Pair* pair, const dens_td_params& params )
{
    return lca::sum_states( pair, [&]( const Newcoef& a, const Newcoef& b, double value ) { return value*quadratic( a, b, params ); } );
}

double density_td::get_me_corr_left( Paircoef* pc1, Paircoef* pc2, const dens_td_params& params, double val )
{
    return val*linear( *pc1, *pc2, params );
}

double density_td::get_me_corr_right( Paircoef* pc1, Paircoef* pc2, const dens_td_params& params, double val )
{
    return val*linear( *pc2, *pc1, params );
}

double density_td::get_me_corr_both( Paircoef* pc1, Paircoef* pc2, const dens_td_params& params, double val )
{
    return val*quadratic( *pc1, *pc2, params );
}

namespace {
[[noreturn]] void no_three_body()
{
    throw lca::Error( "density_td has no three-body part, use lca::SpectatorDensity" );
}
}

double density_td::get_me_3b_corr_left( Triplet* /*triplet*/, const dens_td_params& /*params*/ ) { no_three_body(); }
double density_td::get_me_3b_corr_both( Triplet* /*triplet*/, const dens_td_params& /*params*/ ) { no_three_body(); }
double density_td::get_me_3b_corr_left( Tripletcoef* /*tc1*/, Tripletcoef* /*tc2*/, const dens_td_params& /*params*/, double /*val*/ ) { no_three_body(); }
double density_td::get_me_3b_corr_both( Tripletcoef* /*tc1*/, Tripletcoef* /*tc2*/, const dens_td_params& /*params*/, double /*val*/ ) { no_three_body(); }
