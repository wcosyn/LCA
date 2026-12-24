#include "tensor_me.h"
#include <vector>
#include "log.h"
#include "operator_virtual_iso_ob.h"
#include "projected_links.h"
#include "relative_selection.h"
#include "density_iso_ob3.h"
#include "wigner_iso_ob3.h"
#include <algorithm>
#include <array>
#include <map>
#include <cmath>
#include <type_traits>

//#include <gsl/gsl_sf_hyperg.h>
//#include <gsl/gsl_sf_bessel.h>

#include <iostream>
using std::endl;
using std::isnan;
#include <omp.h>

template <class Params>
operator_virtual_iso_ob<Params>::operator_virtual_iso_ob( NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s )
    : nucleus( nucleus ), central_type( s.central ), bcentral( s.corr.central ), tensor( s.corr.tensor ), spinisospin( s.corr.spinisospin ), norm( norm ),
      A( nucleus->getA() ), nu( s.nu( nucleus->getA() ) )
{
    nucleus->check( s );
}


template <class Params>
IsoMatrixElement operator_virtual_iso_ob<Params>::sum_me_corr( const Params& params )
{
    return normalised( projects_on_J()? sum_projected( params, true ) : sum_direct( params, true ), true );
}

template <class Params>
IsoMatrixElement operator_virtual_iso_ob<Params>::sum_me_coefs( const Params& params )
{
    if constexpr( std::is_same<Params, lca::RelativeSelection>::value ) {
        const bool all = params.nA < 0 && params.lA < 0 && params.nB < 0 && params.lB < 0;
        double value= 0.;
        if( all && nucleus->mean_field_from_functions() && one_nucleon( {1.}, 0, value ) ) {
            return normalised( nucleus->mean_field().sum_over_pairs( A, nucleus->getZ(), [&]( const lca::MeanField::Expansion& c, int l ) {
                double x= 0.;
                one_nucleon( c, l, x );
                return x;
            } ), false );
        }
    }
    return normalised( projects_on_J()? sum_projected( params, false ) : sum_direct( params, false ), false );
}

template <class Params>
IsoMatrixElement operator_virtual_iso_ob<Params>::sum_me_corr_direct( const Params& params )
{
    return normalised( sum_direct( params, true ), true );
}

template <class Params>
IsoMatrixElement operator_virtual_iso_ob<Params>::sum_me_coefs_direct( const Params& params )
{
    return normalised( sum_direct( params, false ), false );
}

template <class Params>
double operator_virtual_iso_ob<Params>::get_me_part( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& link, bool corr )
{
    if( !corr ) {
        return get_me( pcA, pcB, params, link );
    }
    // is left == right? Sometimes, accounted for in those functions (one of them gets put to 0, the other *2)
    const double left = get_me_corr_left( pcA, pcB, params, link );
    const double both = get_me_corr_both( pcA, pcB, params, link );
    const double right = get_me_corr_right( pcA, pcB, params, link );
    return left+both+right;
}

template <class Params>
IsoMatrixElement operator_virtual_iso_ob<Params>::sum_direct( const Params& params, bool corr )
{
    // an array of pointers to the pair states: a map iterator cannot be used in an OpenMP loop
    std::vector<const IsoPaircoef*> loop_array;
    for( const auto& value : nucleus->getIsoPaircoefs() ) {
        loop_array.push_back( &value.second );
    }

    double pp_res=0.,nn_res=0.,np_p_res=0.,np_n_res=0.;
    #pragma omp parallel for schedule( dynamic, 10 ) reduction(+:pp_res, nn_res, np_p_res, np_n_res) num_threads(omp_get_max_threads())
    for( size_t i= 0; i < loop_array.size(); i++ ) {
        const IsoPaircoef* pcA= loop_array[i];
        //normalisation of partially filled shells taken into account in the linkstrength val
        const double diagonal= get_me_part( *pcA, *pcA, params, pcA->get_linkvalue(), corr );
        pp_res+=pcA->get_ppvalue()*diagonal; //first factor is linkstrength for the loop in the diagram
        nn_res+=pcA->get_nnvalue()*diagonal;
        np_p_res+=0.5*pcA->get_npvalue()*diagonal; //factor 0.5 from isospin projection, see the manual, section "Isospin projection part"
        np_n_res+=0.5*pcA->get_npvalue()*diagonal;

        for( const auto& link : pcA->getLinksmap() ) {
            const IsoPaircoef* pcB= link.first; //linked paircoef
            const double me= get_me_part( *pcA, *pcB, params, link.second, corr )+get_me_part( *pcB, *pcA, params, link.second, corr );
            pp_res+=link.second.pplink*me; //first factor is linkstrength to pcB
            nn_res+=link.second.nnlink*me;
            np_p_res+=0.5*link.second.nplink*me;
            np_n_res+=0.5*((pcA->getT() == pcB->getT())?1.:-1.)*link.second.nplink*me; //first two factors from isospin projection rules, see the manual, section "Isospin projection part"
        }
        if( !(i%1000) ) {
            lca::logger::debug() << "[operator_virtual_iso_ob::sum_direct] " << i << " of the " << loop_array.size() << " done" << endl;
        }
    }
    return IsoMatrixElement( pp_res, nn_res, np_p_res, np_n_res );
}

namespace {

/// The sums of the link strengths that go with one relative matrix element
struct RelativeSum {
    int a, b; ///< a link with these relative parts
    const lca::VectorCoupling* coupling; ///< for T = 0 with 1: angular part of the first link
    IsoMatrixElement diagonal, centre; ///< equal T: strengths with the same c.m. state, strengths times centre_scalar(); otherwise [centre] strengths times centre_vector() and the angular part
};

} // namespace

template <class Params>
IsoMatrixElement operator_virtual_iso_ob<Params>::sum_projected( const Params& params, bool corr )
{
    typedef lca::ProjectedLinks::State State;
    const std::vector<State>& states = nucleus->projected_links().states();
    const lca::ProjectedLinks::Links links = nucleus->projected_links().links();
    /*
     * V = sum over the projections of (link strength)*(matrix element) is (weight)*(matrix element at one set of projections). The weights are added for all links with the
     * same relative states, as the dependence on N, L, N', L' is known.
     */
    std::map< std::array<int, 9>, RelativeSum > sums;
    std::map< std::array<int, 4>, lca::VectorCoupling > couplings;
    for( size_t i= 0; i < links.size(); i++ ) {
        const lca::ProjectedLinks::Link link = links[i];
        const State& a = states[link.a];
        const State& b = states[link.b];
        const double order = link.a == link.b? 0.5 : 1.; // the matrix elements (a,b) and (b,a) are added below
        const std::array<int, 9> key = {{ a.S, a.n, a.l, a.j, a.T, b.n, b.l, b.j, b.T }};
        if( a.T == b.T ) {
            const double centre = a.L == b.L? centre_scalar( a.N, b.N, a.L ) : 0.;
            if( a.j != b.j || a.L != b.L || ( a.N != b.N && centre == 0. ) ) {
                continue;
            }
            IsoMatrixElement weight;
            for( size_t k= 0; k < link.s.size(); k++ ) { // the matrix element does not depend on J
                weight+= link.s[k]*order;
            }
            RelativeSum& sum = sums.insert( { key, { link.a, link.b, nullptr, {}, {} } } ).first->second;
            if( a.N == b.N ) sum.diagonal+= weight;
            sum.centre+= weight*centre;
        } else {
            if( std::abs( a.L-b.L ) != 1 ) {
                continue;
            }
            const double centre = centre_vector( a.N, a.L, b.N, b.L );
            if( centre == 0. ) {
                continue;
            }
            const lca::VectorCoupling& coupling = couplings.insert( { {{ a.j, a.L, b.j, b.L }}, lca::VectorCoupling( a.j, a.L, b.j, b.L ) } ).first->second;
            if( coupling.vanishes() ) {
                continue;
            }
            IsoMatrixElement weight;
            for( size_t k= 0; k < link.s.size(); k++ ) {
                weight+= link.s[k]*( order*coupling.ratio( link.Jmin+(int)k ) );
            }
            sums.insert( { key, { link.a, link.b, &coupling, {}, {} } } ).first->second.centre+= weight*( centre*coupling.unit_vector() );
        }
    }
    const auto vanishes = []( const IsoMatrixElement& w ) { // the strengths cancel, only rounding noise left
        return std::max( std::max( std::fabs( w.pp_res ), std::fabs( w.nn_res ) ), std::max( std::fabs( w.np_p_res ), std::fabs( w.np_n_res ) ) ) < 1e-14;
    };
    std::vector<const RelativeSum*> list;
    for( const auto& entry : sums ) {
        if( !vanishes( entry.second.diagonal ) || !vanishes( entry.second.centre ) ) list.push_back( &entry.second );
    }
    std::vector<IsoMatrixElement> results( list.size() ); // summed in the order of the list afterwards: independent of the thread schedule
    const Isolinkstrength unused = { 0., 0., 0. };

    #pragma omp parallel for schedule( dynamic, 10 )
    for( size_t i= 0; i < list.size(); i++ ) {
        const State& a = states[list[i]->a];
        const State& b = states[list[i]->b];
        // (a,b) and (b,a) with the c.m. states N L and N' L'
        const auto element = [&]( int Na, int La, int Nb, int Lb, const lca::VectorCoupling::Projections& m ) {
            const IsoPaircoef pcA( a.n, a.l, a.S, a.j, m.mjA, Na, La, m.MLA, a.T );
            const IsoPaircoef pcB( b.n, b.l, b.S, b.j, m.mjB, Nb, Lb, m.MLB, b.T );
            return get_me_part( pcA, pcB, params, unused, corr )+get_me_part( pcB, pcA, params, unused, corr );
        };
        if( a.T == b.T ) {
            const lca::VectorCoupling::Projections m = { a.j, 0, b.j, 0 };
            const double centre = centre_scalar( 0, 1, 0 );
            const double Y = centre == 0.? 0. : element( 0, 0, 1, 0, m )/centre, X = element( 0, 0, 0, 0, m )-Y*centre_scalar( 0, 0, 0 );
            results[i]= list[i]->diagonal*X+list[i]->centre*Y;
        } else {
            const lca::VectorCoupling& coupling = *list[i]->coupling;
            results[i]= list[i]->centre*( element( 0, a.L, 0, b.L, coupling.reference() )/( centre_vector( 0, a.L, 0, b.L )*coupling.unit_vector() ) );
        }
    }
    IsoMatrixElement sum;
    for( const IsoMatrixElement& r : results ) {
        sum+= r;
    }
    return sum;
}

template <class Params>
IsoMatrixElement operator_virtual_iso_ob<Params>::normalised( const IsoMatrixElement& sum, bool corr ) const
{
    IsoMatrixElement result= sum/norm;
    if( !corr ) {
        result= result/(A-1.);
    }
    // For Z=1 (N=1) nuclei there are no pp (nn) pairs: the pair weight in `norm` is 0 and this channel is 0/0.
    // Give it a finite placeholder AFTER the division (it used to be set before, which divided 1 by 0 -> inf,
    // and inf*0 -> NaN in e.g. (mf+corr)*prenorm for the deuteron). Convention: mean-field part 1, correlated part 0,
    // so the channel's total norm is 1 and density/norm = 0 stays finite.
    if(nucleus->getZ()==1) result.pp_res= corr? 0. : 1.;
    if(nucleus->getN()==1) result.nn_res= corr? 0. : 1.;
    return result;
}

template <class Params>
int operator_virtual_iso_ob<Params>::get_central_me( int lp, int l, double& result )
{
    result= 0;
    if( lp == l ) {
        result= 1;
        return 1;
    } else
        return 0;
}

template <class Params>
int operator_virtual_iso_ob<Params>::get_tensor_me( int lp, int l, int S, int J, int T, double& result )
{
    return lca::tensor_me( lp, l, S, J, T, result );
}

template <class Params>
int operator_virtual_iso_ob<Params>::get_spinisospin_me( int lp, int l, int S, int T, double& result )
{
    result= 0;
    if( lp == l ) {
        int fT= 4*T-3;
        //  if( T == 0 ) fT= -3;
        //  else if( T == 1 ) fT= 1;
        int fS= 4*S-3;
        //  if( S == 0 ) fS= -3;
        //  else if( S == 1 ) fS= 1;
        result= fS* fT;
        return 1;
    } else
        return 0;
}

// the parameter types of the operators in the library; a new operator with another type needs a line here
template class operator_virtual_iso_ob<lca::RelativeSelection>; // norm, radius, kinetic energy
template class operator_virtual_iso_ob<dens_ob_params>;
template class operator_virtual_iso_ob<wigner_ob_params>;
