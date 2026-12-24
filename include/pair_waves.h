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

/**
 * @brief Interpolation of x^(0 or 1) times a polynomial in x^2 times exp(-nu x^2/4), where a polynomial with fewer terms uses fewer nodes.
 *
 * The first n nodes serve the polynomials with n terms. The order (every next node where the Gaussian times the product of the distances is largest,
 * a weighted Leja sequence) keeps the interpolation stable for every n.
 */
class Interpolation {
public:
    typedef std::array<std::vector<std::vector<double>>, 2> Weights; ///< [odd][n-1][node]

    /**
     * @brief Chooses the nodes.
     * @param candidates points from which the nodes are taken
     * @param number number of nodes
     * @param nu parameter of the Gaussian
     */
    Interpolation(std::vector<double> candidates, int number, double nu);
    /// Weights of the values at the nodes for the value at x @param x the point @return the weights
    Weights weights(double x) const;
    std::vector<double> nodes; ///< in the order of their use

private:
    double nu;
};

} // namespace lca
#endif // PAIR_WAVES_H
