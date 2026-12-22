#include "tensor_me.h"
#include <vector>
#include "log.h"
#include "operator_virtual_iso_ob.h"
#include "projected_links.h"
#include <algorithm>
#include <cmath>

//#include <gsl/gsl_sf_hyperg.h>
//#include <gsl/gsl_sf_bessel.h>

#include <iostream>
using std::cout;
using std::endl;
using std::cerr;
using std::isnan;
#include <omp.h>

operator_virtual_iso_ob::operator_virtual_iso_ob( NucleusIso* nucleus,  const IsoMatrixElement &norm, double nu1, double nu2, bool hard, bool central, bool tensor, bool isospin)
    : nucleus( nucleus ), hard(hard), bcentral( central ), tensor( tensor ), spinisospin( isospin ), norm( norm )
{
    A= nucleus->getA();
    double hbaromega = nu1 * pow(A, -1./3.) - nu2 * pow( A, -2./3.); //MeV
    nu = 938.*hbaromega/197.327/197.327; // Mev*Mev/MeV/MeV/fm/fm
}


IsoMatrixElement operator_virtual_iso_ob::sum_me_corr( void* params )
{
    return normalised( projects_on_J()? sum_projected( params, true ) : sum_direct( params, true ), true );
}

IsoMatrixElement operator_virtual_iso_ob::sum_me_coefs( void* params )
{
    return normalised( projects_on_J()? sum_projected( params, false ) : sum_direct( params, false ), false );
}

IsoMatrixElement operator_virtual_iso_ob::sum_me_corr_direct( void* params )
{
    return normalised( sum_direct( params, true ), true );
}

IsoMatrixElement operator_virtual_iso_ob::sum_me_coefs_direct( void* params )
{
    return normalised( sum_direct( params, false ), false );
}

double operator_virtual_iso_ob::get_me_part( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& link, bool corr )
{
    if( !corr ) {
        return get_me( pc1, pc2, params, link );
    }
    // is left == right? Sometimes, accounted for in those functions (one of them gets put to 0, the other *2)
    const double left = get_me_corr_left( pc1, pc2, params, link );
    const double both = get_me_corr_both( pc1, pc2, params, link );
    const double right = get_me_corr_right( pc1, pc2, params, link );
    return left+both+right;
}

IsoMatrixElement operator_virtual_iso_ob::sum_direct( void* params, bool corr )
{
    // an array of pointers to the pair states: a map iterator cannot be used in an OpenMP loop
    std::vector<const IsoPaircoef*> loop_array;
    for( const auto& value : nucleus->getIsoPaircoefs() ) {
        loop_array.push_back( &value.second );
    }

    double pp_res=0.,nn_res=0.,np_p_res=0.,np_n_res=0.;
    #pragma omp parallel for schedule( dynamic, 10 ) reduction(+:pp_res, nn_res, np_p_res, np_n_res) num_threads(omp_get_max_threads())
    for( size_t i= 0; i < loop_array.size(); i++ ) {
        const IsoPaircoef* pc1= loop_array[i];
        //normalisation of partially filled shells taken into account in the linkstrength val
        const double diagonal= get_me_part( *pc1, *pc1, params, pc1->get_linkvalue(), corr );
        pp_res+=pc1->get_ppvalue()*diagonal; //first factor is linkstrength for the loop in the diagram
        nn_res+=pc1->get_nnvalue()*diagonal;
        np_p_res+=0.5*pc1->get_npvalue()*diagonal; //factor 0.5 from isospin projection, see the manual, section "Isospin projection part"
        np_n_res+=0.5*pc1->get_npvalue()*diagonal;

        for( const auto& link : pc1->getLinksmap() ) {
            const IsoPaircoef* pc2= link.first; //linked paircoef
            const double me= get_me_part( *pc1, *pc2, params, link.second, corr )+get_me_part( *pc2, *pc1, params, link.second, corr );
            pp_res+=link.second.pplink*me; //first factor is linkstrength to pc2
            nn_res+=link.second.nnlink*me;
            np_p_res+=0.5*link.second.nplink*me;
            np_n_res+=0.5*((pc1->getT() == pc2->getT())?1.:-1.)*link.second.nplink*me; //first two factors from isospin projection rules, see the manual, section "Isospin projection part"
        }
        if( !(i%1000) ) {
            lca::logger::debug() << "[operator_virtual_iso_ob::sum_direct] " << i << " of the " << loop_array.size() << " done" << endl;
        }
    }
    return IsoMatrixElement( pp_res, nn_res, np_p_res, np_n_res );
}

IsoMatrixElement operator_virtual_iso_ob::sum_projected( void* params, bool corr )
{
    typedef lca::ProjectedLinks::State State;
    const std::vector<State>& states = nucleus->projected_links().states();
    const std::vector<lca::ProjectedLinks::Link>& links = nucleus->projected_links().links();
    std::vector<IsoMatrixElement> results( links.size() ); // summed in the order of the links afterwards: independent of the thread schedule

    #pragma omp parallel for schedule( dynamic, 10 )
    for( size_t i= 0; i < links.size(); i++ ) {
        const lca::ProjectedLinks::Link& link = links[i];
        const State& a = states[link.a];
        const State& b = states[link.b];
        // V = sum over the projections of (link strength)*(matrix element), as (weight)*(matrix element at one set of projections)
        IsoMatrixElement weight;
        lca::VectorCoupling::Projections m = { a.j, a.L, b.j, b.L };
        if( a.T == b.T ) {
            if( a.j != b.j || a.L != b.L ) {
                continue;
            }
            for( const IsoMatrixElement& s : link.s ) { // the matrix element does not depend on J
                weight+= s;
            }
        } else {
            const lca::VectorCoupling coupling( a.j, a.L, b.j, b.L );
            if( coupling.vanishes() ) {
                continue;
            }
            m = coupling.reference();
            for( size_t k= 0; k < link.s.size(); k++ ) {
                weight+= link.s[k]*coupling.ratio( link.Jmin+(int)k );
            }
        }
        if( std::max( std::max( std::fabs( weight.pp_res ), std::fabs( weight.nn_res ) ), std::max( std::fabs( weight.np_p_res ), std::fabs( weight.np_n_res ) ) ) < 1e-14 ) {
            continue; // the strengths cancel, only rounding noise left
        }
        const IsoPaircoef pc1( a.n, a.l, a.S, a.j, m.mjA, a.N, a.L, m.MLA, a.T );
        const IsoPaircoef pc2( b.n, b.l, b.S, b.j, m.mjB, b.N, b.L, m.MLB, b.T );
        const Isolinkstrength unused = { 0., 0., 0. };
        double me= get_me_part( pc1, pc2, params, unused, corr );
        if( link.a != link.b ) {
            me+= get_me_part( pc2, pc1, params, unused, corr );
        }
        results[i]= weight*me;
    }
    IsoMatrixElement sum;
    for( const IsoMatrixElement& r : results ) {
        sum+= r;
    }
    return sum;
}

IsoMatrixElement operator_virtual_iso_ob::normalised( const IsoMatrixElement& sum, bool corr ) const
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

int operator_virtual_iso_ob::get_central_me( int lp, int l, double& result )
{
    result= 0;
    if( lp == l ) {
        result= 1;
        return 1;
    } else
        return 0;
}

int operator_virtual_iso_ob::get_tensor_me( int lp, int l, int S, int J, int T, double& result )
{
    return lca::tensor_me( lp, l, S, J, T, result );
}

int operator_virtual_iso_ob::get_spinisospin_me( int lp, int l, int S, int T, double& result )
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
