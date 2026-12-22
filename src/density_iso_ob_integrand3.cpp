#include "density_iso_ob_integrand3.h"
#include "memory_util.h"
#include "integration_params.h"
#include "norm_laguerre.h"

#include <map>
using std::map;
#include <string>
using std::string;
using std::stoi;
#include <gsl/gsl_sf_gamma.h>
#include <sstream>
using std::stringstream;
#include <omp.h>
#include <cmath>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_math.h>
#include <algorithm>
#include <cassert>
#include <mutex>
#include <vector>
using std::vector;
#include <iostream>
using std::cerr;
using std::endl;

density_iso_ob_integrand3::density_iso_ob_integrand3( double nu )
    : nu(nu), merged(true)
{
}

density_iso_ob_integrand3::~density_iso_ob_integrand3()
{
}

void density_iso_ob_integrand3::add( int nA, int lA, int NA, int LA, int nB, int lB, int NB, int LB, int l, int la, int k, const IsoMatrixElement& val )
{
    // The different integrals are saved in a map with a packed integer key
    // The key is independent of NA LA NB and LB.
    // In order to keep the number of integrals less, the cm wf |NALA> and |NBLB>
    // are expanded in powers of P.
    assert( nA < 64 && lA < 64 && la < 64 && nB < 64 && lB < 64 && l < 64 && k < 64 );
    const Key key = ((((((Key(nA)*64+lA)*64+la)*64+nB)*64+lB)*64+l)*64+k);

    if( merged.load( std::memory_order_relaxed ) ) {
        merged= false; // (written only when it changes: a store on every call would bounce the cache line between the threads)
    }

    //Calculation prefactor integral, see Eq. 66 LCA manual, second line.  Factors nu are absorbed in dimensionless variable X=P/sqrt(nu)
    std::vector<double> scratchA, scratchB;
    const std::vector<double>& cA = lca::norm_laguerre( NA, LA, scratchA ); //normalisation factors of the HO wf (dimensionless) times Laguerre coefficients
    const std::vector<double>& cB = lca::norm_laguerre( NB, LB, scratchB );
    const double phase = ((NA+NB) & 0b01)? -1 : 1; // = (-1)^{NA+NB}, -1 if NA+NB is odd, 1 if even

    // LA+LB+2*NA+2*NB+1 is maximum power in P
    const size_t size = LA+LB+2*NA+2*NB+1;
    lca::ShardedKeyMap< doi3_struct >::Shard& shard = shards.shard_of( key );
    std::lock_guard<std::mutex> lock( shard.mutex ); // only the threads that add to a key of this shard wait for each other
    doi3_struct* entry = shard.map.find( key );
    if( !entry ) {
        // Key doesnt exist yet. Create new structure and save in container
        doi3_struct key_struct = { nA, lA, la, nB, lB, l, k, std::vector<IsoMatrixElement>( size, IsoMatrixElement(0.,0.,0.,0.) ) };
        entry= &shard.map.insert( key, std::move( key_struct ) );
    } else if( entry->pow_values.size() < size ) {
        entry->pow_values.resize( size, IsoMatrixElement(0.,0.,0.,0.) );
    }
    std::vector< IsoMatrixElement >& key_vector = entry->pow_values;
    for (int i=0; i<=NA;i++){
        for (int j=0; j<=NB;j++){
            key_vector[LA+LB+2*i+2*j] += val*(phase*cA[i]*cB[j]); //[dimensionless]
        }
    }
}

void density_iso_ob_integrand3::merge()
{
    if( merged ) {
        return;
    }
    std::lock_guard<std::mutex> lock( merge_mutex );
    if( merged ) {
        return;
    }
    // every key lives in exactly one shard (a key of an earlier merge may already be in mapintegrals: its values are then added);
    // the entries are moved and every shard is released as soon as it is done (clear() would keep the memory)
    for( size_t sh= 0; sh < shards.shard_count(); sh++ ) {
        IntegralMap& part = shards.shard( sh ).map;
        if( mapintegrals.empty() && part.size() > 0 ) {
            mapintegrals.swap( part );
            continue;
        }
        for( IntegralMap::iterator it = part.begin(); it != part.end(); ++it ) {
            doi3_struct* target = mapintegrals.find( it->key );
            if( !target ) {
                mapintegrals.insert( it->key, std::move( it->value ) );
            } else {
                std::vector< IsoMatrixElement >& dst = target->pow_values;
                const std::vector< IsoMatrixElement >& src = it->value.pow_values;
                if( dst.size() < src.size() ) {
                    dst.resize( src.size(), IsoMatrixElement(0.,0.,0.,0.) );
                }
                for( size_t i= 0; i < src.size(); i++ ) {
                    dst[i]+= src[i];
                }
            }
        }
        IntegralMap().swap( part );
    }
    mapintegrals.sort_by_key(); // deterministic summation order in get(), as with the std::map
    lca::release_free_memory(); // the memory of the shards goes back to the system (the resident size otherwise stays at the peak)
    merged= true;
}

std::map< unsigned long long, std::vector<IsoMatrixElement> > density_iso_ob_integrand3::strengths()
{
    merge();
    std::map< unsigned long long, std::vector<IsoMatrixElement> > result;
    for( const IntegralMap::Entry& entry : mapintegrals ) {
        result[entry.key]= entry.value.pow_values;
    }
    return result;
}

IsoMatrixElement density_iso_ob_integrand3::get( density_ob_integrand_cf& doic1, density_ob_integrand_cf& doic2)
{

    IsoMatrixElement sum(0.,0.,0.,0.);
    merge();

    for( IntegralMap::const_iterator it = mapintegrals.begin(); it != mapintegrals.end(); it++ ) {
        const doi3_struct& integral= it->value;

        int n1= integral.n1;
        int l1= integral.l1;
        int k1= integral.k1;
        int n2= integral.n2;
        int l2= integral.l2;
        int k2= integral.k2;
        int k= integral.k;
        const vector< IsoMatrixElement >* key_vector = &integral.pow_values;

        for( size_t i= 0;  i< key_vector->size(); i++ ) { //loop over powers of P
            IsoMatrixElement val= key_vector->at(i); //[dimmensionless]
            if( val.is_zero() ) {
//        cerr << "val == 0 " << endl;
                continue;
            }
            double result= calculate( n1, l1, k1, n2, l2, k2, k, i, doic1, doic2); //[fm^3]
            sum+= val*result; //[fm^3]
        }
    }
    return sum;//[fm^3]
}


namespace integration {
GridRule obmd_fixed = { 8.0, 4 };
}

namespace {
/**
 * @brief Per-thread cache of the Gauss-Legendre coefficients of the momentum-distribution radial integral.
 *
 * In a cell [P_i, P_{i+1}] of the P grid chi1 = (1-t) y_i + t y_{i+1}, chi2 = (1-t) z_i + t z_{i+1}, so
 * int dX X^{index+2} e^{-X^2} chi1 chi2 = sum_i A0_i y_i z_i + A1_i (y_i z_{i+1} + y_{i+1} z_i) + A2_i y_{i+1} z_{i+1}
 * with A0 = sum w f (1-t)^2, A1 = sum w f t (1-t), A2 = sum w f t^2 over the nodes of the cell, f = X^{index+2} e^{-X^2}.
 * Keyed by (nu, pstep, index, rule); dropped when the rule changes.
 */
struct ObmdCoefficients {
    integration::GridRule rule = { 0., 0 };
    std::map< std::vector<double>, std::vector<double> > cache; ///< key {nu, pstep, index} -> 3 coefficients per cell
    const std::vector<double>& get( double nu, double pstep, int ngrid, uint index ) {
        if( rule.pmax != integration::obmd_fixed.pmax || rule.order != integration::obmd_fixed.order ) {
            cache.clear();
            rule= integration::obmd_fixed;
        }
        std::vector<double> key( 3 );
        key[0]= nu; key[1]= pstep; key[2]= index;
        std::map< std::vector<double>, std::vector<double> >::iterator it = cache.find( key );
        if( it != cache.end() ) {
            return it->second;
        }
        const double sqrtnu = sqrt( nu );
        int ncell = (int)floor( rule.pmax/pstep + 1e-9 );
        if( ncell > ngrid-1 ) {
            ncell= ngrid-1; // the grid values end at ngrid-1
        }
        std::vector<double> c( 3*ncell, 0. );
        gsl_integration_glfixed_table* gl = gsl_integration_glfixed_table_alloc( rule.order );
        for( int i= 0; i < ncell; i++ ) {
            const double X0 = i*pstep/sqrtnu, X1 = (i+1)*pstep/sqrtnu;
            for( int g= 0; g < rule.order; g++ ) {
                double X, w;
                gsl_integration_glfixed_point( X0, X1, g, &X, &w, gl );
                const double t = (X-X0)/(X1-X0);
                const double f = w*gsl_pow_uint( X, index+2 )*std::exp( -X*X );
                c[3*i]+= (1.-t)*(1.-t)*f;
                c[3*i+1]+= t*(1.-t)*f;
                c[3*i+2]+= t*t*f;
            }
        }
        gsl_integration_glfixed_table_free( gl );
        return cache.insert( std::make_pair( key, c ) ).first->second;
    }
};
thread_local ObmdCoefficients obmd_coefficients;
}

double density_iso_ob_integrand3::calculate( int nA, int lA, int la, int nB, int lB, int l, int k, uint index,
                                    density_ob_integrand_cf& doic1, density_ob_integrand_cf& doic2 )
{
    const std::vector<double>& y = doic1.get_grid( k, la, nA, lA );
    const std::vector<double>& z = doic2.get_grid( k, l, nB, lB );
    const std::vector<double>& c = obmd_coefficients.get( nu, doic1.get_pstep(), doic1.grid_size(), index );
    const size_t ncell = c.size()/3;
    double result = 0;
    for( size_t i= 0; i < ncell; i++ ) {
        result+= c[3*i]*y[i]*z[i] + c[3*i+1]*(y[i]*z[i+1] + y[i+1]*z[i]) + c[3*i+2]*y[i+1]*z[i+1];
    }
    return result; //[fm^3]
}

double density_iso_ob_integrand3::calculate_adaptive( int nA, int lA, int la, int nB, int lB, int l, int k, uint index,
                                    density_ob_integrand_cf& doic1, density_ob_integrand_cf& doic2 )
{

    gsl_integration_workspace* w = gsl_integration_workspace_alloc( integration::obmd_radial.limit );
    gsl_function F ;
    // std::cout << "density_iso_ob_integrand3::" << nu << endl;
    struct params_int2 params= { nA, lA, la, nB, lB, l, k, index, sqrt(nu), &doic1, &doic2 };
    F.function = &integrand;
    F.params = &params;
    double abserr, result; //[fm^3]
//  int succes = gsl_integration_qagiu( &F, 0, 1e-7, 1e-3, 20000,  w, &result, &abserr );
    int succes = gsl_integration_qag( &F, 0, integration::radial_upper/sqrt(nu), integration::obmd_radial.epsabs, integration::obmd_radial.epsrel, integration::obmd_radial.limit, integration::obmd_radial.key, w, &result, &abserr );
//  size_t neval;
//  int succes = gsl_integration_qng( &F, 0, 10, 1e-5, 1e-2, &result, &abserr, &neval );

    if( succes ) {
        cerr << "integration failed: " << succes << __FILE__ << __LINE__ << endl;
        cerr << "nA lA la, nB lB l k    index " << endl;
        cerr << nA << lA << la << nB << lB << l << k << " " << index << "\t" << result << "\t" << abserr << endl;
    }
    gsl_integration_workspace_free(w);
    return result; //[fm^3]
}

double density_iso_ob_integrand3::integrand( double X, void* params )
{
    struct params_int2* p= (struct params_int2*) params;
 
    double exp= speedy::speedies.get_neg_exp( X*X );

    if( exp== 0) {
        return 0;
    }

    double res1= p->doic1->get_value( p->k, p->la, p->nA, p->lA, X*p->sqrtnu); //[fm^3/2] chi integral
    double res2= p->doic2->get_value( p->k, p->l, p->nB, p->lB, X*p->sqrtnu); //[fm^3/2] 2nd chi integral

    return gsl_pow_uint(X, p->index+2) *res1*res2* exp; //[fm^3]
}


