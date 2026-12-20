#include "density_iso_ob_integrand3.h"
#include "integration_params.h"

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

density_iso_ob_integrand3::density_iso_ob_integrand3( double nu )
    : nu(nu), buckets( std::max( 1, omp_get_max_threads() ) ), merged(true)
{
}

density_iso_ob_integrand3::~density_iso_ob_integrand3()
{
}

namespace {
/**
 * @brief HO normalisation times Laguerre coefficients, c_i = ho_norm(N,L) * laguerre_coeff(N,L,i), i = 0..N (cached per thread).
 *
 * @param N radial quantum number of the c.m. wave function
 * @param L angular momentum of the c.m. wave function
 * @return the N+1 coefficients (reference valid until the next call with a different (N,L) that is not cached)
 */
const std::vector<double>& norm_laguerre( int N, int L, std::vector<double>& scratch )
{
    static thread_local std::vector< std::vector<double> > cache( 32*32 );
    std::vector<double>* v = &scratch;
    if( N < 32 && L < 32 ) {
        v = &cache[N*32+L];
    }
    if( v->empty() ) {
        v->resize( N+1 );
        const double honorm = ho_norm( N, L );
        for( int i= 0; i <= N; i++ ) {
            (*v)[i]= honorm*laguerre_coeff( N, L, i );
        }
    }
    return *v;
}
}

void density_iso_ob_integrand3::add( int nA, int lA, int NA, int LA, int nB, int lB, int NB, int LB, int l, int la, int k, const IsoMatrixElement& val )
{
    // The different integrals are saved in a map with a packed integer key
    // The key is independent of NA LA NB and LB.
    // In order to keep the number of integrals less, the cm wf |NALA> and |NBLB>
    // are expanded in powers of P.
    assert( nA < 64 && lA < 64 && la < 64 && nB < 64 && lB < 64 && l < 64 && k < 64 );
    const Key key = ((((((Key(nA)*64+lA)*64+la)*64+nB)*64+lB)*64+l)*64+k);

    const size_t tid = omp_get_thread_num();
    const bool own = tid < buckets.size();
    std::unique_lock<std::mutex> lock( overflow_mutex, std::defer_lock );
    if( !own ) {
        lock.lock(); // thread number beyond the allocated buckets (more threads than at construction): shared container, always locked
    }
    IntegralMap& mapint = own ? buckets[tid] : overflow;
    merged= false;

    // LA+LB+2*NA+2*NB+1 is maximum power in P
    const size_t size = LA+LB+2*NA+2*NB+1;
    IntegralMap::iterator it1 = mapint.find( key );
    if( it1 == mapint.end() ) {
        // Key doesnt exist yet. Create new structure and save in container
        doi3_struct key_struct = { nA, lA, la, nB, lB, l, k, std::vector<IsoMatrixElement>( size, IsoMatrixElement(0.,0.,0.,0.) ) };
        it1= mapint.insert( std::make_pair( key, key_struct ) ).first;
    } else if( it1->second.pow_values.size() < size ) {
        it1->second.pow_values.resize( size, IsoMatrixElement(0.,0.,0.,0.) );
    }
    std::vector< IsoMatrixElement >& key_vector = it1->second.pow_values;

    //Calculation prefactor integral, see Eq. 66 LCA manual, second line.  Factors nu are absorbed in dimensionless variable X=P/sqrt(nu)
    std::vector<double> scratchA, scratchB;
    const std::vector<double>& cA = norm_laguerre( NA, LA, scratchA ); //normalisation factors of the HO wf (dimensionless) times Laguerre coefficients
    const std::vector<double>& cB = norm_laguerre( NB, LB, scratchB );
    const double phase = ((NA+NB) & 0b01)? -1 : 1; // = (-1)^{NA+NB}, -1 if NA+NB is odd, 1 if even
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
    buckets.push_back( IntegralMap() ); // swap in the overflow container as a last bucket
    buckets.back().swap( overflow );
    for( size_t b= 0; b < buckets.size(); b++ ) {
        for( IntegralMap::iterator it = buckets[b].begin(); it != buckets[b].end(); ++it ) {
            IntegralMap::iterator target = mapintegrals.find( it->first );
            if( target == mapintegrals.end() ) {
                mapintegrals.insert( *it );
            } else {
                std::vector< IsoMatrixElement >& dst = target->second.pow_values;
                const std::vector< IsoMatrixElement >& src = it->second.pow_values;
                if( dst.size() < src.size() ) {
                    dst.resize( src.size(), IsoMatrixElement(0.,0.,0.,0.) );
                }
                for( size_t i= 0; i < src.size(); i++ ) {
                    dst[i]+= src[i];
                }
            }
        }
        buckets[b].clear();
    }
    buckets.pop_back();
    merged= true;
}

IsoMatrixElement density_iso_ob_integrand3::get( density_ob_integrand_cf& doic1, density_ob_integrand_cf& doic2)
{

    IsoMatrixElement sum(0.,0.,0.,0.);
    merge();

    for( IntegralMap::const_iterator it = mapintegrals.begin(); it != mapintegrals.end(); it++ ) {
        const doi3_struct& integral= it->second;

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
            if( val.norm() == 0. ) {
//        cerr << "val == 0 " << endl;
                continue;
            }
            double result= calculate( n1, l1, k1, n2, l2, k2, k, i, doic1, doic2); //[fm^3]
            sum+= val*result; //[fm^3]
        }
    }
    return sum;//[fm^3]
}


double density_iso_ob_integrand3::calculate( int nA, int lA, int la, int nB, int lB, int l, int k, uint index,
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


