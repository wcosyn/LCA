/**
 * @file norm_laguerre.h
 * @brief Per-thread cache of the HO normalisation times the Laguerre coefficients of a radial wave function.
 *
 * Used by the `add()` methods of density_iso_ob_integrand3 and wigner_iso_ob_integrand3, which are called millions of times.
 */
#ifndef LCA_NORM_LAGUERRE_H
#define LCA_NORM_LAGUERRE_H

#include "correlation_functions.h"
#include <vector>

namespace lca {

/**
 * @brief c_i = lca::ho_norm(N,L) * lca::laguerre_coeff(N,L,i), i = 0..N, cached per thread for N, L < 32.
 *
 * @param N radial quantum number
 * @param L angular momentum
 * @param scratch storage used when N or L is outside the cached range
 * @return the N+1 coefficients (a reference into the cache or into `scratch`)
 */
inline const std::vector<double>& norm_laguerre( int N, int L, std::vector<double>& scratch )
{
    static thread_local std::vector< std::vector<double> > cache( 32*32 );
    std::vector<double>* v = &scratch;
    if( N < 32 && L < 32 ) {
        v = &cache[N*32+L];
    }
    if( v->empty() ) {
        v->resize( N+1 );
        const double honorm = lca::ho_norm( N, L );
        for( int i= 0; i <= N; i++ ) {
            (*v)[i]= honorm*lca::laguerre_coeff( N, L, i );
        }
    }
    return *v;
}

} // namespace lca

#endif // LCA_NORM_LAGUERRE_H
