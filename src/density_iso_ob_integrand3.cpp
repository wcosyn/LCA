#include "density_iso_ob_integrand3.h"
#include "memory_util.h"
#include "integration_params.h"
#include "norm_laguerre.h"
#include "dot.h"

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
    assert( LA+LB+2*NA+2*NB < 64 );
    const Key key = ((((((Key(nA)*64+lA)*64+la)*64+nB)*64+lB)*64+lb)*64+k);

    if( merged.load( std::memory_order_relaxed ) ) {
        merged= false; // (written only when it changes: a store on every call would bounce the cache line between the threads)
    }

    //Calculation prefactor integral, see Eq. (eq:cm_mom_integral) of the manual, second line.  Factors nu are absorbed in dimensionless variable X=P/sqrt(nu)
    std::vector<double> scratchA, scratchB;
    const std::vector<double>& cA = lca::norm_laguerre( NA, LA, scratchA ); //normalisation factors of the HO wf (dimensionless) times Laguerre coefficients
    const std::vector<double>& cB = lca::norm_laguerre( NB, LB, scratchB );
    const double phase = ((NA+NB) & 0b01)? -1 : 1; // = (-1)^{NA+NB}, -1 if NA+NB is odd, 1 if even

    // the power of P goes into the key: only the strengths that occur are stored. The shard is that of the key without the power, so one lock is enough
    lca::ShardedKeyMap< IsoMatrixElement >::Shard& shard = shards.shard_of( key );
    std::lock_guard<std::mutex> lock( shard.mutex ); // only the threads that add to a key of this shard wait for each other
    for( int m= 0; m <= NA+NB; m++ ) { // power LA+LB+2m
        double c= 0.;
        for( int i= std::max( 0, m-NB ); i <= std::min( m, NA ); i++ ) {
            c+= cA[i]*cB[m-i];
        }
        const Key power_key = key*64+(LA+LB+2*m);
        const IsoMatrixElement strength = val*(phase*c); //[dimensionless]
        IsoMatrixElement* entry = shard.map.find( power_key );
        if( entry ) {
            *entry+= strength;
        } else {
            shard.map.insert( power_key, strength );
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
    // all strengths in one list, every shard is released as soon as it is done (clear() would keep the memory)
    size_t total= entries.size();
    for( size_t sh= 0; sh < shards.shard_count(); sh++ ) {
        total+= shards.shard( sh ).map.size();
    }
    entries.reserve( total );
    for( size_t sh= 0; sh < shards.shard_count(); sh++ ) {
        StrengthMap& part = shards.shard( sh ).map;
        for( const StrengthMap::Entry& item : part ) {
            if( !item.value.is_zero() ) {
                entries.push_back( item );
            }
        }
        StrengthMap().swap( part );
    }
    // in key order: the summation order in get() does not depend on the threads, and the powers of one integral are next to each other. Equal
    // keys can only come from an earlier merge, they simply stay two entries
    std::sort( entries.begin(), entries.end(), []( const StrengthMap::Entry& a, const StrengthMap::Entry& b ) { return a.key < b.key; } );
    lca::release_free_memory(); // the memory of the shards goes back to the system (the resident size otherwise stays at the peak)
    merged= true;
}

std::map< unsigned long long, std::vector<IsoMatrixElement> > density_iso_ob_integrand3::strengths()
{
    merge();
    std::map< unsigned long long, std::vector<IsoMatrixElement> > result;
    for( const StrengthMap::Entry& entry : entries ) {
        std::vector<IsoMatrixElement>& values = result[entry.key/64];
        const size_t power = entry.key%64;
        if( values.size() <= power ) {
            values.resize( power+1 );
        }
        values[power]+= entry.value;
    }
    return result;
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

IsoMatrixElement density_iso_ob_integrand3::get( density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB )
{
    merge();
    IsoMatrixElement sum;
    std::vector<double> product( doicA.com_nodes().size() ); // the two chi integrals at the nodes
    for( size_t e= 0; e < entries.size(); ) {
        const Key key = entries[e].key/64;
        int field[7]; // nA, lA, la, nB, lB, lb, k
        Key rest = key;
        for( int f= 6; f >= 0; f-- ) {
            field[f]= rest%64;
            rest/= 64;
        }
        const std::vector<double>& y = doicA.get_com_values( field[6], field[2], field[0], field[1] );
        const std::vector<double>& z = doicB.get_com_values( field[6], field[5], field[3], field[4] );
        assert( y.size() == product.size() && z.size() == product.size() );
        for( size_t m= 0; m < product.size(); m++ ) {
            product[m]= y[m]*z[m];
        }
        for( ; e < entries.size() && entries[e].key/64 == key; e++ ) { // the powers of P
            const std::vector<double>& c = obmd_coefficients.get( doicA, entries[e].key%64 );
            sum+= entries[e].value*lca::dot( &c[0], &product[0], product.size() ); //[fm^3]
        }
    }
    return sum;//[fm^3]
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


