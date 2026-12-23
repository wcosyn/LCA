#ifndef PAIR_WAVES_H
#define PAIR_WAVES_H
/**
 * @file pair_waves.h
 * @brief Pieces shared by the distributions that are calculated from pair states in momentum space (PairDensity, SpectatorDensity, OneBodyDensity).
 */
#include "options.h"
#include "projected_links.h"
#include "wavefunctionp.h"
#include <array>
#include <vector>

namespace lca {

/// Nodes and weights of an integration rule
struct Nodes {
    std::vector<double> x; ///< nodes
    std::vector<double> w; ///< weights
};

/**
 * @brief Gauss-Legendre rule.
 * @param n number of nodes
 * @param a lower limit
 * @param b upper limit
 * @return the rule
 */
Nodes gauss_legendre( int n, double a, double b );

/**
 * @brief Radial oscillator functions R_nl(r) for n = 0 ... nmax, positive at small r, normalised with r^2 dr.
 * @param nmax largest n
 * @param l orbital angular momentum
 * @param r radius (or momentum)
 * @param nu oscillator parameter, exp(-nu r^2/2)
 * @param[out] out the values
 */
void oscillator(int nmax, int l, double r, double nu, double* out);

/**
 * @brief Gauss rule for integrals over r^2 dr of products of two polynomials in r^2 with exp(-nu r^2/2) each, exact up to degree 2n-1 in r^2.
 *
 * The nodes are the zeros of R_n0; the weights contain exp(nu r^2), so that the rule is used with the functions including their Gaussians.
 * @param n number of nodes
 * @param nu oscillator parameter
 * @return the rule
 */
Nodes oscillator_rule(int n, double nu);

/**
 * @brief Spherical Bessel functions of all orders at the nodes of a rule.
 * @param lmax largest order
 * @param q factor in the argument
 * @param x nodes
 * @param[out] table table[l][i] = j_l(q x_i) for l = 0 ... lmax
 */
void bessel_table( int lmax, double q, const std::vector<double>& x, std::vector<std::vector<double>>& table );

/// Relative wave function of a pair state in one partial wave lp: without and with the correlation operator, for all momenta
struct RelativeWave {
    int lp; ///< orbital angular momentum after the correlation operator
    std::vector<double> bare; ///< without correlation operator, empty if lp is not that of the state
    std::vector<double> full; ///< including the correlation operator
    std::array<std::vector<double>, 3> correlated; ///< full minus bare: the parts of the central, tensor and spin-isospin operator, empty if zero
};

/**
 * @brief The partial waves of a pair state; the correlation operator conserves S, j and T.
 * @param a the state
 * @param wf the radial wave functions
 * @param on correlation operators that are included
 * @param ks [fm^-1] relative momenta k = (k1-k2)/2 (the oscillator momentum is sqrt(2) k)
 * @return the waves that do not vanish
 */
std::vector<RelativeWave> partial_waves( const ProjectedLinks::State& a, const WavefunctionP& wf, const options::Correlations& on, const std::vector<double>& ks );

/**
 * @brief Reduced matrix element of the spherical harmonics C_K = sqrt(4pi/(2K+1)) Y_K.
 * @param l orbital angular momentum of the bra
 * @param K multipole
 * @param lp orbital angular momentum of the ket
 * @return <l||C_K||lp>
 */
double reduced( int l, int K, int lp );

/**
 * @brief Matrix element of P_K(cos theta), theta = angle between the relative and the c.m. momentum, between coupled pair states.
 * @param K multipole
 * @param S spin of both states
 * @param lA relative orbital angular momentum of the bra (after the correlation operator)
 * @param jA lA + S
 * @param LA c.m. orbital angular momentum of the bra
 * @param lB as lA, for the ket
 * @param jB as jA, for the ket
 * @param LB as LA, for the ket
 * @param J total angular momentum
 * @return (2K+1) i^(lA+LA-lB-LB) <((lA S)jA LA)J| P_K(cos theta) |((lB S)jB LB)J>
 */
double angular( int K, int S, int lA, int jA, int LA, int lB, int jB, int LB, int J );

} // namespace lca
#endif // PAIR_WAVES_H
