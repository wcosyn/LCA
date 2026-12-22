#include "wigner_iso_ob_integrand3.h"
#include "memory_util.h"
#include "integration_params.h"
#include "sphbessel.h"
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
#include <algorithm>
#include <cassert>
#include <mutex>
#include <vector>
using std::vector;
#include <iostream>
using std::cerr;
using std::endl;
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_math.h>
#include <cmath>

wigner_iso_ob_integrand3::wigner_iso_ob_integrand3( const int A, double nu)
    : A(A),nu(nu), merged(true)
{
}

wigner_iso_ob_integrand3::~wigner_iso_ob_integrand3()
{
}

void wigner_iso_ob_integrand3::add( int nA, int lA, int NA, int LA, 
                                    int nB, int lB, int NB, int LB, 
                                    int l, int la, int k, int q, const IsoMatrixElement& val )
{
    // The different integrals are saved in a map with a packed integer key
    // The key is independent of NA LA NB and LB.
    // In order to keep the number of integrals less, the cm wf |NALA> and |NBLB>
    // are expanded in powers of P.
    assert( nA < 64 && lA < 64 && la < 64 && nB < 64 && lB < 64 && l < 64 && k < 64 && q < 64 );
    const Key key = (((((((Key(nA)*64+lA)*64+la)*64+nB)*64+lB)*64+l)*64+k)*64+q);

    if( merged.load( std::memory_order_relaxed ) ) {
        merged= false; // (written only when it changes: a store on every call would bounce the cache line between the threads)
    }

    //Calculation prefactor integral, see Eq. 66 LCA manual, second line.  Factors nu are absorbed in dimensionless variable X=P/sqrt(nu)
    std::vector<double> scratchA, scratchB;
    const std::vector<double>& cA = lca::norm_laguerre( NA, LA, scratchA ); //normalisation factors of the HO wf (dimensionless) times Laguerre coefficients
    const std::vector<double>& cB = lca::norm_laguerre( NB, LB, scratchB );
    const double phase = ((NA+NB) & 0b01)? -1 : 1; // = (-1)^{NA+NB}, -1 if NA+NB is odd, 1 if even

    // (LA+2NA)*(LB+2NB) is the maximum power in P
    const size_t sizeA = LA+2*NA+1;
    const size_t sizeB = LB+2*NB+1;
    lca::ShardedKeyMap< doi3_struct >::Shard& shard = shards.shard_of( key );
    std::lock_guard<std::mutex> lock( shard.mutex ); // only the threads that add to a key of this shard wait for each other
    doi3_struct* entry = shard.map.find( key );
    if( !entry ) {
        // Key doesnt exist yet. Create new structure and save in container
        doi3_struct key_struct = { nA, lA, la, nB, lB, l, k, q, std::vector< std::vector<IsoMatrixElement> >( sizeA, std::vector<IsoMatrixElement>( sizeB, IsoMatrixElement(0.,0.,0.,0.) ) ), std::vector<Nonzero>(), 0 };
        entry= &shard.map.insert( key, std::move( key_struct ) );
    } else {
        // resize the integral values if they are not big enough (other pair coefficients of the same key can have larger N, L)
        std::vector< std::vector<IsoMatrixElement> >& pv = entry->pow_values;
        if( pv.size() < sizeA ) {
            pv.resize( sizeA );
        }
        for( size_t i= 0; i < pv.size(); i++ ) {
            if( pv[i].size() < sizeB ) {
                pv[i].resize( sizeB, IsoMatrixElement(0.,0.,0.,0.) );
            }
        }
    }
    std::vector< std::vector<IsoMatrixElement> >& key_vector = entry->pow_values;
    for (int i=0; i<=NA;i++){
        for (int j=0; j<=NB;j++){
            key_vector[LA+2*i][LB+2*j] += val*(phase*cA[i]*cB[j]); //[dimensionless]
        }
    }
}

void wigner_iso_ob_integrand3::merge()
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
                std::vector< std::vector<IsoMatrixElement> >& dst = target->pow_values;
                const std::vector< std::vector<IsoMatrixElement> >& src = it->value.pow_values;
                if( dst.size() < src.size() ) {
                    dst.resize( src.size() );
                }
                for( size_t i= 0; i < src.size(); i++ ) {
                    if( dst[i].size() < src[i].size() ) {
                        dst[i].resize( src[i].size(), IsoMatrixElement(0.,0.,0.,0.) );
                    }
                    for( size_t j= 0; j < src[i].size(); j++ ) {
                        dst[i][j]+= src[i][j];
                    }
                }
            }
        }
        IntegralMap().swap( part );
    }
    mapintegrals.sort_by_key(); // deterministic summation order in get(), as with the std::map
    // list of the non-zero (i, j) entries for get(): same order as the full loop, so the sums are unchanged
    for( IntegralMap::const_iterator it = mapintegrals.begin(); it != mapintegrals.end(); ++it ) {
        doi3_struct& integral= *mapintegrals.find( it->key );
        integral.nonzero.clear();
        integral.nj= 0;
        for( size_t i= 0; i < integral.pow_values.size(); i++ ) {
            const std::vector<IsoMatrixElement>& row= integral.pow_values[i];
            integral.nj= std::max( integral.nj, row.size() );
            for( size_t j= 0; j < row.size(); j++ ) {
                if( !row[j].is_zero() ) {
                    Nonzero nz = { (unsigned) i, (unsigned) j, row[j] };
                    integral.nonzero.push_back( nz );
                }
            }
        }
    }
    lca::release_free_memory(); // the buckets' memory goes back to the system
    merged= true;
}

namespace {
/// Key of one radial integral in the memo: n, l (wave function), la (correlation order k of the grid), k, q, index (power), 8 bits each
inline uint64_t memo_key( int n, int l, int la, int k, int q, size_t index ) {
    return ((((( (uint64_t)n*256 + (uint64_t)l )*256 + (uint64_t)la )*256 + (uint64_t)k )*256 + (uint64_t)q )*65536 + (uint64_t)index);
}
}

IsoMatrixElement wigner_iso_ob_integrand3::get( const double r, density_ob_integrand_cf& doic1, density_ob_integrand_cf& doic2)
{

    double s_pp= 0., s_nn= 0., s_np_p= 0., s_np_n= 0.;
    merge();
    const double r_dimless= r*sqrt(nu);
    const double nu32= pow(sqrt(nu),3.);
    // radial integrals shared between keys (and between the integrand objects at this r) through the memo of the correlation-function object
    lca::RadialMemo& memo1= doic1.radial_memo( r_dimless, nu, integration::wigner_fixed.pmax, integration::wigner_fixed.order );
    lca::RadialMemo& memo2= doic2.radial_memo( r_dimless, nu, integration::wigner_fixed.pmax, integration::wigner_fixed.order );
    for( IntegralMap::const_iterator it = mapintegrals.begin(); it != mapintegrals.end(); it++ ) {
        const doi3_struct& integral= it->value;
        // the integral of a pair coefficient factorises: left side (B parameters, power i) times right side (A parameters, power j);
        // every factor is computed at most once per key, only the non-zero entries of the table are visited
        static thread_local std::vector<double> left, right; // scratch buffers, reused between the integrals
        static thread_local std::vector<char> left_done, right_done;
        left.assign( integral.pow_values.size(), 0. );
        left_done.assign( integral.pow_values.size(), 0 );
        right.assign( integral.nj, 0. );
        right_done.assign( integral.nj, 0 );
        for( std::vector<Nonzero>::const_iterator nz = integral.nonzero.begin(); nz != integral.nonzero.end(); ++nz ) {
            const size_t i= nz->i, j= nz->j;
            if( !left_done[i] ) {
                const uint64_t mkey= memo_key( integral.n2, integral.l2, integral.k2, integral.k, integral.q, i );
                const double* hit= memo1.find( mkey );
                if( hit ) {
                    left[i]= *hit;
                } else {
                    left[i]= radial_fixed( r_dimless, integral.n2, integral.l2, integral.k2, integral.k, integral.q, i, doic1 );
                    memo1.insert( mkey, left[i] );
                }
                left_done[i]= 1;
            }
            if( !right_done[j] ) {
                const uint64_t mkey= memo_key( integral.n1, integral.l1, integral.k1, integral.k, integral.q, j );
                const double* hit= memo2.find( mkey );
                if( hit ) {
                    right[j]= *hit;
                } else {
                    right[j]= radial_fixed( r_dimless, integral.n1, integral.l1, integral.k1, integral.k, integral.q, j, doic2 );
                    memo2.insert( mkey, right[j] );
                }
                right_done[j]= 1;
            }
            const double w= left[i]*right[j]*nu32; //[]
            s_pp+= nz->val.pp_res*w; s_nn+= nz->val.nn_res*w; s_np_p+= nz->val.np_p_res*w; s_np_n+= nz->val.np_n_res*w; // same sums as IsoMatrixElement::operator+=, without the temporaries
        }
    }
    return IsoMatrixElement( s_pp, s_nn, s_np_p, s_np_n );//[]
}

namespace integration {
GridRule wigner_fixed = { 8.0, 4 };
}

namespace {
/**
 * @brief Per-thread cache of the Gauss-Legendre coefficients c_i(r, index, q) of the Wigner radial integral.
 *
 * For a cell [P_i, P_{i+1}] of the P grid the interpolated chi is (1-t) chi_i + t chi_{i+1}, t = (P-P_i)/step; the coefficient vector
 * collects w (1-t) f and w t f of all nodes of the cells, f = X^{index+2} exp(-X^2/2) j_q(sqrt2 r X), X = P/sqrt(nu).
 * Keyed by (r, nu, pstep, index, q, rule); the cache is dropped when the rule changes.
 */
struct WignerCoefficients {
    integration::GridRule rule = { 0., 0 };
    /// all coefficient vectors of one (r, nu, pstep): table[index*QSTRIDE+q], an empty vector = not computed yet
    struct Context {
        std::vector< std::vector<double> > table;
    };
    static const int QSTRIDE = 64;
    std::map< std::vector<double>, Context > cache; ///< key {r, nu, pstep} -> Context (node pointers stay valid)
    double last_r = 0., last_nu = 0., last_pstep = 0.;
    Context* last = 0; ///< context of the previous call: the get() of the integrand keeps r fixed, so this almost always hits
    const std::vector<double>& get( double r_dimless, double nu, double pstep, int ngrid, uint index, int q ) {
        if( rule.pmax != integration::wigner_fixed.pmax || rule.order != integration::wigner_fixed.order ) {
            cache.clear();
            last= 0;
            rule= integration::wigner_fixed;
        }
        if( !last || r_dimless != last_r || nu != last_nu || pstep != last_pstep ) {
            std::vector<double> key( 3 );
            key[0]= r_dimless; key[1]= nu; key[2]= pstep;
            last= &cache[key];
            last_r= r_dimless; last_nu= nu; last_pstep= pstep;
        }
        assert( q >= 0 && q < QSTRIDE );
        const size_t pos = (size_t)index*QSTRIDE + q;
        if( last->table.size() <= pos ) {
            last->table.resize( (index+1)*QSTRIDE );
        }
        std::vector<double>& c = last->table[pos];
        if( !c.empty() ) {
            return c;
        }
        c.assign( ngrid, 0. );
        const double sqrtnu = sqrt( nu );
        int ncell = (int)floor( rule.pmax/pstep + 1e-9 );
        if( ncell > ngrid-1 ) {
            ncell= ngrid-1; // the grid values end at ngrid-1
        }
        gsl_integration_glfixed_table* gl = gsl_integration_glfixed_table_alloc( rule.order );
        for( int i= 0; i < ncell; i++ ) {
            const double X0 = i*pstep/sqrtnu, X1 = (i+1)*pstep/sqrtnu;
            for( int g= 0; g < rule.order; g++ ) {
                double X, w;
                gsl_integration_glfixed_point( X0, X1, g, &X, &w, gl );
                const double t = (X-X0)/(X1-X0);
                const double f = w*gsl_pow_uint( X, index+2 )*std::exp( -0.5*X*X )*lca::sph_bessel_jl( q, r_dimless*X*M_SQRT2 );
                c[i]+= (1.-t)*f;
                c[i+1]+= t*f;
            }
        }
        gsl_integration_glfixed_table_free( gl );
        return c;
    }
};
thread_local WignerCoefficients wigner_coefficients;
}

double wigner_iso_ob_integrand3::radial_fixed( double r_dimless, int n, int lw, int la, int k, int q, uint index, density_ob_integrand_cf& doic )
{
    const std::vector<double>& y = doic.get_grid( k, la, n, lw );
    const std::vector<double>& c = wigner_coefficients.get( r_dimless, nu, doic.get_pstep(), doic.grid_size(), index, q );
    return lca::dot( &c[0], &y[0], y.size() );
}

double wigner_iso_ob_integrand3::radial_adaptive( double r_dimless, int n, int lw, int la, int k, int q, uint index, density_ob_integrand_cf& doic )
{
    gsl_integration_workspace* w = gsl_integration_workspace_alloc( integration::obwd_radial.limit );
    gsl_function F ;
    struct params_int2 params= {n, lw, la, k, q, index, sqrt(nu), r_dimless, &doic};
    F.function = &integrand;
    F.params = &params;
    double abserr, result; //[]
    int succes = gsl_integration_qag( &F, 0, integration::radial_upper/sqrt(nu), integration::obwd_radial.epsabs, integration::obwd_radial.epsrel, integration::obwd_radial.limit, integration::obwd_radial.key, w, &result, &abserr );
    if( succes ) {
        cerr << "integration failed: " << succes << __FILE__ << __LINE__ << endl;
        cerr << "n l la k q index r " << endl;
        cerr << n << lw << la << k << q << " " << index << " " << r_dimless << " " << r_dimless/sqrt(nu) << "\t" << result << "\t" << abserr << endl;
    }
    gsl_integration_workspace_free(w);
    return result;
}

double wigner_iso_ob_integrand3::integrand( double X, void* params )
{
    struct params_int2* p= (struct params_int2*) params;
 
    double exp= speedy::speedies.get_neg_exp( X*X/2. );

    if( exp== 0) {
        return 0;
    }

    double res1= p->doic->get_value( p->k, p->la, p->nA, p->lA, X*p->sqrtnu); //[fm^3/2] chi integral

    return gsl_pow_uint(X, p->index+2) *res1 *exp*lca::sph_bessel_jl(p->q,p->r_dimless*X*M_SQRT2); //[fm^3/2]
}


