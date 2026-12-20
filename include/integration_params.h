/**
 * @file integration_params.h
 * @brief Numerical settings of the radial integrals of the momentum / Wigner distributions.
 *
 * The values used to be literals inside the integrand classes; they are collected here so that they can be recorded in
 * the provenance of the output files (describe()). Changing a value changes the results at the level of the tolerance.
 */
#ifndef LCA_INTEGRATION_PARAMS_H
#define LCA_INTEGRATION_PARAMS_H

#include <cstddef>
#include <sstream>
#include <string>

namespace integration {

/** @brief Settings of one adaptive GSL `gsl_integration_qag` call. */
struct Qag {
    double epsabs;     ///< absolute tolerance
    double epsrel;     ///< relative tolerance
    std::size_t limit; ///< maximum number of subintervals (workspace size)
    int key;           ///< Gauss-Kronrod rule: 1 = 15 points ... 6 = 61 points
};

/** @brief Upper limit of the radial integral over the relative coordinate, in units of 1/sqrt(nu) (integrand classes `density_iso_ob_integrand3`, `wigner_iso_ob_integrand3`). */
const double radial_upper = 10.;
/** @brief Radial integral of the momentum distribution (`density_iso_ob_integrand3`). */
const Qag obmd_radial = {1e-8, 1e-3, 10000, 1};
/** @brief Radial integral of the Wigner distribution (`wigner_iso_ob_integrand3`). */
const Qag obwd_radial = {1e-8, 1e-3, 200000, 6};
/** @brief Hankel-type integrals of the correlation functions (`density_ob_integrand_cf`, upper limit 20 in dimensionless units). */
const Qag cf_hankel = {1e-8, 1e-4, 200000, 6};
/** @brief Upper limit of the `cf_hankel` integrals (dimensionless). */
const double cf_hankel_upper = 20.;

/**
 * @brief One-line description of a setting for the provenance.
 * @param q the settings
 * @return e.g. "gsl qag epsabs 1e-08 epsrel 0.001 limit 10000 key 1"
 */
inline std::string describe(const Qag& q) {
    std::ostringstream s;
    s << "gsl qag epsabs " << q.epsabs << " epsrel " << q.epsrel << " limit " << q.limit << " key " << q.key;
    return s.str();
}

} // namespace integration

#endif // LCA_INTEGRATION_PARAMS_H
