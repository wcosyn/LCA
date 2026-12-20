#include "wigner_iso_ob_integrand3.h"
#include "integration_params.h"
#include "sphbessel.h"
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
#include <algorithm>
#include <cassert>
#include <mutex>
#include <vector>
using std::vector;
#include <iostream>
using std::cerr;
using std::endl;
#include <gsl/gsl_sf_bessel.h>

wigner_iso_ob_integrand3::wigner_iso_ob_integrand3( const int A, double nu)
    : A(A),nu(nu), buckets( std::max( 1, omp_get_max_threads() ) ), merged(true)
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

    const size_t tid = omp_get_thread_num();
    const bool own = tid < buckets.size();
    std::unique_lock<std::mutex> lock( overflow_mutex, std::defer_lock );
    if( !own ) {
        lock.lock(); // thread number beyond the allocated buckets (more threads than at construction): shared container, always locked
    }
    IntegralMap& mapint = own ? buckets[tid] : overflow;
    merged= false;

    // (LA+2NA)*(LB+2NB) is the maximum power in P
    const size_t sizeA = LA+2*NA+1;
    const size_t sizeB = LB+2*NB+1;
    IntegralMap::iterator it1 = mapint.find( key );
    if( it1 == mapint.end() ) {
        // Key doesnt exist yet. Create new structure and save in container
        doi3_struct key_struct = { nA, lA, la, nB, lB, l, k, q, std::vector< std::vector<IsoMatrixElement> >( sizeA, std::vector<IsoMatrixElement>( sizeB, IsoMatrixElement(0.,0.,0.,0.) ) ) };
        it1= mapint.insert( std::make_pair( key, key_struct ) ).first;
    } else {
        // resize the integral values if they are not big enough (other pair coefficients of the same key can have larger N, L)
        std::vector< std::vector<IsoMatrixElement> >& pv = it1->second.pow_values;
        if( pv.size() < sizeA ) {
            pv.resize( sizeA );
        }
        for( size_t i= 0; i < pv.size(); i++ ) {
            if( pv[i].size() < sizeB ) {
                pv[i].resize( sizeB, IsoMatrixElement(0.,0.,0.,0.) );
            }
        }
    }
    std::vector< std::vector<IsoMatrixElement> >& key_vector = it1->second.pow_values;

    //Calculation prefactor integral, see Eq. 66 LCA manual, second line.  Factors nu are absorbed in dimensionless variable X=P/sqrt(nu)
    std::vector<double> scratchA, scratchB;
    const std::vector<double>& cA = lca::norm_laguerre( NA, LA, scratchA ); //normalisation factors of the HO wf (dimensionless) times Laguerre coefficients
    const std::vector<double>& cB = lca::norm_laguerre( NB, LB, scratchB );
    const double phase = ((NA+NB) & 0b01)? -1 : 1; // = (-1)^{NA+NB}, -1 if NA+NB is odd, 1 if even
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
    buckets.push_back( IntegralMap() ); // swap in the overflow container as a last bucket
    buckets.back().swap( overflow );
    for( size_t b= 0; b < buckets.size(); b++ ) {
        for( IntegralMap::iterator it = buckets[b].begin(); it != buckets[b].end(); ++it ) {
            IntegralMap::iterator target = mapintegrals.find( it->first );
            if( target == mapintegrals.end() ) {
                mapintegrals.insert( *it );
            } else {
                std::vector< std::vector<IsoMatrixElement> >& dst = target->second.pow_values;
                const std::vector< std::vector<IsoMatrixElement> >& src = it->second.pow_values;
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
        buckets[b].clear();
    }
    buckets.pop_back();
    merged= true;
}

IsoMatrixElement wigner_iso_ob_integrand3::get( const double r, density_ob_integrand_cf& doic1, density_ob_integrand_cf& doic2)
{

    IsoMatrixElement sum(0.,0.,0.,0.);
    merge();
    for( IntegralMap::const_iterator it = mapintegrals.begin(); it != mapintegrals.end(); it++ ) {
        const doi3_struct& integral= it->second;

        const vector< vector<IsoMatrixElement> >* key_vector = &integral.pow_values;

        for( size_t i= 0;  i< key_vector->size(); i++ ) { //loop over powers of P
            for(size_t j=0; j<key_vector->at(i).size(); j++){
                IsoMatrixElement val= key_vector->at(i).at(j); //[dimmensionless]
                if( val.norm() == 0. ) {
    //        cerr << "val == 0 " << endl;
                    continue;
                }
                double result= calculate( r*sqrt(nu), integral.n1, integral.l1, integral.k1, integral.n2, integral.l2,
                    integral.k2, integral.k, integral.q, i, j, doic1, doic2); //[]
                sum+= val*result; //[]
            }
        }
    }
    return sum;//[]
}


double wigner_iso_ob_integrand3::calculate( double r_dimless, int nA, int lA, int la, int nB, int lB, int l, int k, int q, uint index1, uint index2,
                                    density_ob_integrand_cf& doic1, density_ob_integrand_cf& doic2 )
{
    const double result1 = radial( r_dimless, nB, lB, l, k, q, index1, doic1 );
    const double result2 = radial( r_dimless, nA, lA, la, k, q, index2, doic2 );
    return result1*result2*pow(sqrt(nu),3.); //[dimensionless]
}

double wigner_iso_ob_integrand3::radial( double r_dimless, int n, int lw, int la, int k, int q, uint index, density_ob_integrand_cf& doic )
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


