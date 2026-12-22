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
#include <vector>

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

/** @brief Settings of the composite Gauss-Legendre rule used for the Hankel-type correlation-function integrals. */
struct FixedGL {
    double upper;  ///< upper limit of the integral (dimensionless units)
    double panel;  ///< width of one panel
    int order;     ///< Gauss-Legendre points per panel
};
/** @brief Fixed rule of `density_ob_integrand_cf` (replaces the adaptive `cf_hankel` qag, which stays as the reference `calculate_adaptive`).
 *
 * Default upper 14, panel 0.25, order 16 (896 nodes): agrees with a rule 4x finer to 4e-5 of the largest integral, tested in `test_cf_quadrature`.
 * Mutable so that the test can compare rules; set it before constructing the integrand objects. */
extern FixedGL cf_fixed;
/// Relative size below which the tail of the correlation-function Hankel integrand (nodes beyond the last one above cf_tail_cut * max) is dropped in calculate_powers; 0 keeps all nodes
extern double cf_tail_cut;

/**
 * @brief Rule of the radial integrals over the c.m. momentum, X = P/sqrt(nu), of the momentum (`density_iso_ob_integrand3`) and Wigner
 * distribution (`wigner_iso_ob_integrand3`).
 *
 * chi(P) is computed at the nodes of this rule (`density_ob_integrand_cf::get_com_values`), nothing is interpolated. The nodes are the same
 * for every nucleus because X is dimensionless. Accuracy: `test_obmd_quadrature`, `test_wigner_quadrature` (the adaptive `obmd_radial` and
 * `obwd_radial` qag stay as the references). Mutable for these tests; set it before constructing the integrand objects.
 */
extern FixedGL com_fixed;

/**
 * @brief Nodes and weights of a composite Gauss-Legendre rule on [0, rule.upper].
 * @param rule the rule
 * @param nodes [out] nodes in ascending order
 * @param weights [out] weights
 */
void composite_nodes(const FixedGL& rule, std::vector<double>& nodes, std::vector<double>& weights);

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

/** @brief One-line description of a fixed rule, e.g. "composite gauss-legendre upper 20 panel 0.25 order 12". */
inline std::string describe(const FixedGL& g) {
    std::ostringstream s;
    s << "composite gauss-legendre upper " << g.upper << " panel " << g.panel << " order " << g.order;
    return s.str();
}

/** @brief Description of the correlation function integrals: the fixed rule and the relative tail cut, e.g. "composite gauss-legendre upper 12 panel 0.25 order 12, tail cut 1e-13". */
inline std::string describe_cf() {
    std::ostringstream s;
    s << describe(cf_fixed) << ", tail cut " << cf_tail_cut;
    return s.str();
}

} // namespace integration

#endif // LCA_INTEGRATION_PARAMS_H
