#ifndef FORM_FACTORS_H
#define FORM_FACTORS_H
/**
 * @file form_factors.h
 * @brief Electric form factors of the nucleons, for the charge density of a nucleus.
 *
 * Fits of J. J. Kelly, Phys. Rev. C 70, 068202 (2004), with Q^2 = q^2. The Darwin-Foldy factor 1/sqrt(1 + tau) is included. The spin-orbit term and meson-exchange
 * currents are not: the former vanishes if the spin-orbit partners of all shells are filled.
 */
#include <cmath>

namespace lca {

constexpr double NUCLEON_MASS = 938.92 / 197.327; ///< mean mass of the nucleons [fm^-1]

/**
 * @brief Charge form factor of a nucleon in the nucleus, G_E / sqrt(1 + tau) with tau = q^2/(4 M^2).
 * @param proton true: proton, false: neutron
 * @param q [fm^-1] momentum transfer
 * @return the form factor, 1 (proton) and 0 (neutron) for q = 0
 */
inline double charge_form_factor(bool proton, double q) {
    const double tau = q * q / (4. * NUCLEON_MASS * NUCLEON_MASS), foldy = 1. / std::sqrt(1. + tau);
    if (proton) return foldy * (1. - 0.24 * tau) / (1. + tau * (10.98 + tau * (12.82 + tau * 21.97)));
    const double dipole = 1. / (1. + q * q * 0.197327 * 0.197327 / 0.71);
    return foldy * 1.70 * tau / (1. + 3.30 * tau) * dipole * dipole;
}

/**
 * @brief Mean square radius that belongs to charge_form_factor(): -6 times its derivative with respect to q^2 at 0.
 * @param proton true: proton, 0.777 fm^2 (0.744 without the Darwin-Foldy term); false: neutron, -0.113 fm^2
 * @return [fm^2]
 */
inline double charge_radius_squared(bool proton) {
    const double tau = 1. / (4. * NUCLEON_MASS * NUCLEON_MASS); // per q^2
    return 6. * tau * (proton ? 10.98 + 0.24 + 0.5 : -1.70);
}

} // namespace lca
#endif // FORM_FACTORS_H
