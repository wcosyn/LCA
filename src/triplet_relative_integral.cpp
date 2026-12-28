#include "triplet_relative_integral.h"
#include "dot.h"
#include "integration_params.h"
#include "lca_error.h"
#include "norm_laguerre.h"
#include <gsl/gsl_integration.h>
#include <gsl/gsl_math.h>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <mutex>

lca::TripletRelativeIntegral::TripletRelativeIntegral( double nu )
    : nu( nu ), prepared( true )
{
}

void lca::TripletRelativeIntegral::add( int nA, int lA, int NA, int LA, int nB, int lB, int NB, int LB, int l, int la, int k, double val )
{
    assert( nA < 64 && lA < 64 && la < 64 && nB < 64 && lB < 64 && l < 64 && k < 64 && LA+LB+2*NA+2*NB < 64 );
    const Key key = ((((((Key( nA )*64+lA)*64+la)*64+nB)*64+lB)*64+l)*64+k);
    std::vector<double> scratchA, scratchB;
    const std::vector<double>& cA = lca::norm_laguerre( NA, LA, scratchA );
    const std::vector<double>& cB = lca::norm_laguerre( NB, LB, scratchB );
    const double phase = (NA+NB)%2 ? -1. : 1.; // oscillator functions in momentum space: (-1)^N

    lca::ShardedKeyMap<double>::Shard& shard = shards.shard_of( key );
    std::lock_guard<std::mutex> lock( shard.mutex );
    #pragma omp atomic write
    prepared= false;
    for( int m= 0; m <= NA+NB; m++ ) { // power LA+LB+2m of P/sqrt(nu)
        double c = 0.;
        for( int i= std::max( 0, m-NB ); i <= std::min( m, NA ); i++ ) {
            c+= cA[i]*cB[m-i];
        }
        const Key power_key = key*64+(LA+LB+2*m);
        double* entry = shard.map.find( power_key );
        if( entry ) {
            *entry+= val*phase*c;
        } else {
            shard.map.insert( power_key, val*phase*c );
        }
    }
}

void lca::TripletRelativeIntegral::prepare()
{
    for( size_t sh= 0; sh < shards.shard_count(); sh++ ) {
        StrengthMap& part = shards.shard( sh ).map;
        entries.insert( entries.end(), part.begin(), part.end() );
        StrengthMap().swap( part );
    }
    // equal keys can only come from an earlier prepare(); they stay two entries
    std::sort( entries.begin(), entries.end(), []( const StrengthMap::Entry& a, const StrengthMap::Entry& b ) { return a.key < b.key; } );
    prepared= true;
}

namespace {
/// Quantum numbers of one integral
struct Fields {
    int nA, lA, la, nB, lB, l, k;
    explicit Fields( unsigned long long key ) {
        for( int* f : {&k, &l, &lB, &nB, &la, &lA, &nA} ) {
            *f= key%64;
            key/= 64;
        }
    }
};

/// Parameters of the adaptive reference integral
struct Adaptive {
    Fields q;
    unsigned power;
    double nu;
    density_ob_integrand_cf *doicA, *doicB;
};

double adaptive_integrand( double x, void* params )
{
    const Adaptive& a = *static_cast<Adaptive*>( params );
    const double P = std::sqrt( 3.*a.nu )*x;
    return gsl_pow_uint( x, a.power+2 )*std::exp( -x*x )*a.doicA->evaluate( a.q.k, a.q.la, a.q.nA, a.q.lA, P )*a.doicB->evaluate( a.q.k, a.q.l, a.q.nB, a.q.lB, P );
}
}

double lca::TripletRelativeIntegral::get( density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB ) const
{
    if( !prepared ) {
        throw lca::Error( "lca::TripletRelativeIntegral::get: prepare() must be called after the last add()" );
    }
    // the nodes y are those of chi, y = sqrt(3) x with x = P/sqrt(nu)
    const std::vector<double>& y = doicA.com_nodes();
    const std::vector<double>& w = doicA.com_weights();
    std::vector< std::vector<double> > factor; // per power: weight x^(power+2) exp(-x^2)
    std::vector<double> product( y.size() );
    double sum = 0.;
    for( size_t e= 0; e < entries.size(); ) {
        const Key key = entries[e].key/64;
        const Fields q( key );
        const std::vector<double>& a = doicA.get_com_values( q.k, q.la, q.nA, q.lA );
        const std::vector<double>& b = doicB.get_com_values( q.k, q.l, q.nB, q.lB );
        assert( a.size() == y.size() && b.size() == y.size() );
        for( size_t m= 0; m < y.size(); m++ ) {
            product[m]= a[m]*b[m];
        }
        for( ; e < entries.size() && entries[e].key/64 == key; e++ ) {
            const size_t power = entries[e].key%64;
            if( factor.size() <= power ) {
                factor.resize( power+1 );
            }
            if( factor[power].empty() ) {
                for( size_t m= 0; m < y.size(); m++ ) {
                    const double x = y[m]/std::sqrt( 3. );
                    factor[power].push_back( w[m]/std::sqrt( 3. )*gsl_pow_uint( x, power+2 )*std::exp( -x*x ) );
                }
            }
            sum+= entries[e].value*lca::dot( factor[power].data(), product.data(), product.size() );
        }
    }
    return sum;
}

double lca::TripletRelativeIntegral::get_adaptive( density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB ) const
{
    if( !prepared ) {
        throw lca::Error( "lca::TripletRelativeIntegral::get_adaptive: prepare() must be called after the last add()" );
    }
    gsl_integration_workspace* workspace = gsl_integration_workspace_alloc( 1000 );
    double sum = 0.;
    for( const StrengthMap::Entry& entry : entries ) {
        Adaptive params = { Fields( entry.key/64 ), unsigned( entry.key%64 ), nu, &doicA, &doicB };
        gsl_function f = { &adaptive_integrand, &params };
        double value, error;
        gsl_integration_qag( &f, 0., 10., 1e-12, 1e-9, 1000, GSL_INTEG_GAUSS31, workspace, &value, &error );
        sum+= entry.value*value;
    }
    gsl_integration_workspace_free( workspace );
    return sum;
}
