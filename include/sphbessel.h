/**
 * @file sphbessel.h
 * @brief Fast spherical Bessel functions for the hot integrands.
 *
 * `gsl_sf_bessel_jl` is accurate for any order but slow; profiling (4 radial integrals dominate obmd/obwd, 97% of the
 * time of obmd for 12C is spent in two calls per integrand evaluation) showed it is the bottleneck. The orders needed are
 * small (<= 12), so a power series for x < l+1 and the upward recurrence (stable for x >= l) otherwise reproduce GSL to
 * about 1e-12 of the envelope of the function (see `test_ho`).
 */
#ifndef LCA_SPHBESSEL_H
#define LCA_SPHBESSEL_H

#ifndef _GNU_SOURCE
#define _GNU_SOURCE // sincos
#endif
#include <cmath>
#include <gsl/gsl_sf_bessel.h>

namespace lca {

namespace detail {
/** @brief Tables of reciprocals for the series of sph_bessel_jl (built once). */
struct JlTables {
    double inv_dfac[13];   ///< 1/(2l+1)!!
    double rk[13][60];     ///< 1/(k (2l+2k+1))
    JlTables() {
        double d = 1.;
        for (int l = 0; l <= 12; l++) {
            if (l > 0) d *= (2 * l + 1);
            inv_dfac[l] = 1. / d;
            for (int k = 1; k < 60; k++) rk[l][k] = 1. / (k * (2. * l + 2. * k + 1.));
        }
    }
};
inline const JlTables& jl_tables() { static const JlTables t; return t; }
} // namespace detail

/**
 * @brief Spherical Bessel function j_l(x) of the first kind.
 * @param l order, l >= 0 (orders > 12 and negative x are delegated to GSL)
 * @param x argument
 * @return j_l(x), agreeing with gsl_sf_bessel_jl to ~1e-12 relative to the envelope min(1, 1/x)
 */
inline double sph_bessel_jl(int l, double x) {
    if (l > 12 || x < 0. || l < 0) return gsl_sf_bessel_jl(l, x);
    if (x < l + 1.) {
        // series x^l/(2l+1)!! sum_k (-x^2/2)^k / (k! (2l+3)(2l+5)...(2l+2k+1))
        const detail::JlTables& T = detail::jl_tables();
        double pref = T.inv_dfac[l];
        for (int i = 0; i < l; i++) pref *= x;
        double t = 1., sum = 1.;
        const double y = -0.5 * x * x;
        const double* rk = T.rk[l];
        for (int k = 1; k < 60; k++) {
            t *= y * rk[k];
            sum += t;
            if (std::fabs(t) < 1e-17 * std::fabs(sum)) break;
        }
        return pref * sum;
    }
    double s, c;
    sincos(x, &s, &c); // GNU extension: one libm call for both
    const double inv = 1. / x;
    const double j0 = s * inv;
    if (l == 0) return j0;
    double jm = j0, j = (s * inv - c) * inv;
    for (int n = 1; n < l; n++) {
        const double jn = (2 * n + 1) * inv * j - jm;
        jm = j;
        j = jn;
    }
    return j;
}

} // namespace lca

#endif // LCA_SPHBESSEL_H
