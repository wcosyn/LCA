#ifndef PAIR_SEPARATION_H
#define PAIR_SEPARATION_H
/**
 * @file pair_separation.h
 * @brief Part of the relative momentum distribution of a pair that comes from pairs with a separation below a limit (manual, section "Pairs at small separation").
 *
 * The Wigner distribution of the relative motion, W(r, k) = 1/(2 pi)^3 int d^3x exp(i k.x) psi*(r+x/2) psi(r-x/2), gives the momentum distribution when it is integrated over
 * all r. With |r| < a only it is the part of the close pairs. This is how the variational Monte Carlo tables of the Argonne group are divided: a sample has the separation r,
 * the arguments of the two wave functions are r+x/2 and r-x/2.
 */
#include <array>
#include <functional>
#include <vector>

namespace lca {

/// A radial function of the relative motion with its orbital angular momentum
struct SeparationWave {
    int l;                           ///< orbital angular momentum
    std::function<double(double)> f; ///< the function of the relative coordinate, normalised with r^2 dr
};

/**
 * @brief The products F_i(q) F_j(q) of two Bessel transforms, F(q) = sqrt(2/pi) int r^2 dr j_l(qr) f(r), restricted to separations below a limit.
 *
 * Calculates 2/pi int x^2 dx j0(qx) int_0^a r^2 dr 1/2 int dcos(theta) f_i(|r+x/2|) f_j(|r-x/2|) P_l(cos gamma), theta between r and x, gamma between r+x/2 and r-x/2, averaged over
 * i and j interchanged. For a large limit it is F_i(q) F_j(q), its integral over q^2 dq is int_0^a r^2 dr f_i f_j. It can be negative.
 * The angle is replaced by the smaller distance u = |r-x/2|, in which the integrand is smooth; the integral over r is divided at r = x/2, that over x at 2a.
 * @param waves the functions
 * @param pairs numbers i, j of the functions, with the same l
 * @param limit largest separation, in the coordinate of the functions
 * @param range the functions are negligible beyond
 * @param q momenta, conjugate to the coordinate of the functions, ascending
 * @param refine factor for the numbers of nodes
 * @return [pair][q]
 * @throws lca::Error if two functions have different l or the limit is not positive
 */
std::vector<std::vector<double>> close_products(const std::vector<SeparationWave>& waves, const std::vector<std::array<int, 2>>& pairs, double limit, double range, const std::vector<double>& q, int refine = 1);

} // namespace lca
#endif // PAIR_SEPARATION_H
