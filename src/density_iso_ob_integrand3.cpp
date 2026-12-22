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

void density_iso_ob_integrand3::add( int nA, int lA, int NA, int LA, int nB, int lB, int NB, int LB, int lb, int la, int k, const IsoMatrixElement& val )
{
    // The different integrals are saved in a map with a packed integer key
    // The key is independent of NA LA NB and LB.
    // In order to keep the number of integrals less, the cm wf |NALA> and |NBLB>
    // are expanded in powers of P.
    assert( nA < 64 && lA < 64 && la < 64 && nB < 64 && lB < 64 && lb < 64 && k < 64 );
    const Key key = ((((((Key(nA)*64+lA)*64+la)*64+nB)*64+lB)*64+lb)*64+k);

    if( merged.load( std::memory_order_relaxed ) ) {
        merged= false; // (written only when it changes: a store on every call would bounce the cache line between the threads)
    }

    //Calculation prefactor integral, see Eq. (eq:cm_mom_integral) of the manual, second line.  Factors nu are absorbed in dimensionless variable X=P/sqrt(nu)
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
        doi3_struct key_struct = { nA, lA, la, nB, lB, lb, k, std::vector<IsoMatrixElement>( size, IsoMatrixElement(0.,0.,0.,0.) ) };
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

IsoMatrixElement density_iso_ob_integrand3::get( density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB)
{

    IsoMatrixElement sum(0.,0.,0.,0.);
    merge();

    for( IntegralMap::const_iterator it = mapintegrals.begin(); it != mapintegrals.end(); it++ ) {
        const doi3_struct& integral= it->value;

        const vector< IsoMatrixElement >* key_vector = &integral.pow_values;

        for( size_t i= 0;  i< key_vector->size(); i++ ) { //loop over powers of P
            IsoMatrixElement val= key_vector->at(i); //[dimmensionless]
            if( val.is_zero() ) {
//        cerr << "val == 0 " << endl;
                continue;
            }
            double result= calculate( integral.nA, integral.lA, integral.la, integral.nB, integral.lB, integral.lb, integral.k, i, doicA, doicB); //[fm^3]
            sum+= val*result; //[fm^3]
        }
    }
    return sum;//[fm^3]
}


namespace {
/**
 * @brief Per-thread cache of the coefficients w_m X_m^{index+2} exp(-X_m^2) of the integral over the c.m. momentum, per power index.
 *
 * Dropped when the rule changes (only in the tests).
 */
struct ObmdCoefficients {
    integration::FixedGL rule = { 0., 0., 0 };
    std::vector< std::vector<double> > table; ///< per index; empty = not computed yet
    const std::vector<double>& get( const density_ob_integrand_cf& doic, uint index ) {
        const integration::FixedGL& wanted = doic.com_rule();
        if( rule.upper != wanted.upper || rule.panel != wanted.panel || rule.order != wanted.order ) {
            table.clear();
            rule= wanted;
        }
        if( table.size() <= index ) {
            table.resize( index+1 );
        }
        std::vector<double>& c = table[index];
        if( c.empty() ) {
            const std::vector<double>& x = doic.com_nodes();
            const std::vector<double>& w = doic.com_weights();
            for( size_t m= 0; m < x.size(); m++ ) {
                c.push_back( w[m]*gsl_pow_uint( x[m], index+2 )*std::exp( -x[m]*x[m] ) );
            }
        }
        return c;
    }
};
thread_local ObmdCoefficients obmd_coefficients;
}

double density_iso_ob_integrand3::calculate( int nA, int lA, int la, int nB, int lB, int lb, int k, uint index,
                                    density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB )
{
    const std::vector<double>& y = doicA.get_com_values( k, la, nA, lA );
    const std::vector<double>& z = doicB.get_com_values( k, lb, nB, lB );
    const std::vector<double>& c = obmd_coefficients.get( doicA, index );
    assert( y.size() == c.size() && z.size() == c.size() );
    double result = 0;
    for( size_t m= 0; m < c.size(); m++ ) {
        result+= c[m]*y[m]*z[m];
    }
    return result; //[fm^3]
}

double density_iso_ob_integrand3::calculate_adaptive( int nA, int lA, int la, int nB, int lB, int lb, int k, uint index,
                                    density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB )
{

    gsl_integration_workspace* w = gsl_integration_workspace_alloc( integration::obmd_radial.limit );
    gsl_function F ;
    // std::cout << "density_iso_ob_integrand3::" << nu << endl;
    struct params_int2 params= { nA, lA, la, nB, lB, lb, k, index, sqrt(nu), &doicA, &doicB };
    F.function = &integrand;
    F.params = &params;
    double abserr, result; //[fm^3]
//  int succes = gsl_integration_qagiu( &F, 0, 1e-7, 1e-3, 20000,  w, &result, &abserr );
    int succes = gsl_integration_qag( &F, 0, integration::radial_upper/sqrt(nu), integration::obmd_radial.epsabs, integration::obmd_radial.epsrel, integration::obmd_radial.limit, integration::obmd_radial.key, w, &result, &abserr );
//  size_t neval;
//  int succes = gsl_integration_qng( &F, 0, 10, 1e-5, 1e-2, &result, &abserr, &neval );

    if( succes ) {
        cerr << "integration failed: " << succes << __FILE__ << __LINE__ << endl;
        cerr << "nA lA la, nB lB lb k    index " << endl;
        cerr << nA << lA << la << nB << lB << lb << k << " " << index << "\t" << result << "\t" << abserr << endl;
    }
    gsl_integration_workspace_free(w);
    return result; //[fm^3]
}

double density_iso_ob_integrand3::integrand( double X, void* params )
{
    struct params_int2* p= (struct params_int2*) params;
 
    double exp= std::exp( -X*X );

    if( exp== 0) {
        return 0;
    }

    double resA= p->doicA->evaluate( p->k, p->la, p->nA, p->lA, X*p->sqrtnu); //[fm^3/2] chi integral
    double resB= p->doicB->evaluate( p->k, p->lb, p->nB, p->lB, X*p->sqrtnu); //[fm^3/2] 2nd chi integral

    return gsl_pow_uint(X, p->index+2) *resA*resB* exp; //[fm^3]
}


