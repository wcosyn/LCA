#ifndef WIGNER_DENSITY_H
#define WIGNER_DENSITY_H
/**
 * @file wigner_density.h
 * @brief One-body Wigner distribution as a Fourier integral over two variables, without a sum over multipoles that has to be cut off.
 */
#include "isomatrixelement.h"
#include "options.h"
#include "projected_links.h"
#include "relative_selection.h"
#include <array>
#include <cstddef>
#include <vector>

namespace lca {

/**
 * @brief The Wigner distribution w(p,r) of all isospin channels from the projected links of a nucleus, not normalised.
 *
 * w is the Fourier transform in x (to p) and y (to r) of the expectation value of exp(i(x.p1+y.r1)), a product of a relative and a c.m. operator.
 * Both matrix elements contain products of two oscillator functions shifted by -xi/2 and +xi/2, xi = x/sqrt(2). Such a product is a polynomial times a
 * Gaussian without angular dependence, i.e. a finite sum of oscillator functions with the parameter 2 nu. All sums over the pair states are done in
 * these coefficients, at a few values of x (the coefficients of high degree at fewer of them). What is left for every x is one two-dimensional integral
 * over the relative coordinate for the products f_i(rho_-) f_j(rho_+) of the correlation functions, first over the angle, which does not depend on the
 * radial quantum numbers (manual, section "One-body momentum distribution as a Fourier integral", Wigner part).
 * The functions after the operators are expanded in oscillator functions R_n'l' first, and of the pairs (a,b), (b,a) only one is kept.
 * Nothing is truncated. wigner_iso_ob3::compute() uses it; wigner_iso_ob3::compute_multipoles() is the older independent calculation.
 */
class WignerDensity {
public:
    static constexpr int TERMS = 6; ///< central, tensor, spin-isospin, central-tensor, central-spin-isospin, tensor-spin-isospin (columns of ObDistribution)

    /**
     * @brief Does the whole calculation.
     * @param links projected link strengths of the nucleus
     * @param s central type and correlation switches (the oscillator parameter is given separately, the other settings are not used)
     * @param nu [fm^-2] oscillator parameter
     * @param p [fm^-1] momenta
     * @param r [fm] positions
     * @param selection selection of the pair states before the correlation operator
     * @param refine factor for the numbers of nodes and the limits of the integrals (1: the standard rules; larger to check them)
     * @param A mass number to remove the motion of the centre of mass of the nucleus: w is then the distribution of p1 - P_A/A and r1 - R_A. It holds for
     * oscillator functions and any selection. 0: with this motion
     * @param reference_nu [fm^-2] 0: the exact factor for oscillator functions. Otherwise the factor is lca::bounded_factor() of x and of y for this oscillator parameter, a part of the
     * approximation for other functions (wigner_iso_ob3)
     * @throws lca::Error for A = 1 and 2 (the relative motion of the deuteron alone has no c.m. Gaussian to integrate over)
     */
    WignerDensity(const ProjectedLinks& links, const options::Settings& s, double nu, const std::vector<double>& p, const std::vector<double>& r, const StateSelection& selection = StateSelection(), double refine = 1., int A = 0,
                  double reference_nu = 0.);

    /**
     * @brief Mean field.
     * @param ip index of the momentum
     * @param ir index of the position
     * @return sum over the pairs of the distribution of both nucleons (np: tagged on the proton and on the neutron). Divide by A-1 for the mean field of the nucleus
     */
    const IsoMatrixElement& mean_field(std::size_t ip, std::size_t ir) const { return mf[ip * nr + ir]; }
    /**
     * @brief Correlated part.
     * @param ip index of the momentum
     * @param ir index of the position
     * @return the six terms
     */
    const std::array<IsoMatrixElement, TERMS>& terms(std::size_t ip, std::size_t ir) const { return corr[ip * nr + ir]; }

private:
    std::size_t nr;
    std::vector<IsoMatrixElement> mf;
    std::vector<std::array<IsoMatrixElement, TERMS>> corr;
};

} // namespace lca
#endif // WIGNER_DENSITY_H
