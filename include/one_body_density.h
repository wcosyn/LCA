#ifndef ONE_BODY_DENSITY_H
#define ONE_BODY_DENSITY_H
/**
 * @file one_body_density.h
 * @brief One-body momentum distribution as a Fourier integral over one variable, without a sum over multipoles that has to be cut off.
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
 * @brief The one-body momentum distribution n(p) of all isospin channels from the projected links of a nucleus, not normalised.
 *
 * The operator exp(i x.p1) with p1 = (K+kappa)/sqrt(2) is a product of a relative and a c.m. operator. Averaged over the directions of x its
 * matrix element between two pair states is a finite sum over one multipole u (triangle rules) of D^u(x) E^u(x), two one-dimensional integrals over the
 * relative and the c.m. momentum, and n(p) = (2/pi) int x^2 j0(px) F(x) dx. Nothing is truncated (manual, section "One-body momentum
 * distribution as a Fourier integral"). density_iso_ob3::compute() uses it; density_iso_ob3::compute_multipoles() is the older independent calculation.
 */
class OneBodyDensity {
public:
    static constexpr int TERMS = 6; ///< central, tensor, spin-isospin, central-tensor, central-spin-isospin, tensor-spin-isospin (columns of ObDistribution)

    /**
     * @brief Does the whole calculation.
     * @param links projected link strengths of the nucleus
     * @param s central type and correlation switches (the oscillator parameter is given separately, the other settings are not used)
     * @param nu [fm^-2] oscillator parameter
     * @param p [fm^-1] momenta
     * @param selection selection of the pair states before the correlation operator
     * @param refine factor for the numbers of nodes and the limits of the integrals (1: the standard rules; larger to check them)
     */
    OneBodyDensity(const ProjectedLinks& links, const options::Settings& s, double nu, const std::vector<double>& p, const StateSelection& selection = StateSelection(), double refine = 1.);

    /**
     * @brief Mean field.
     * @param ip index of the momentum
     * @return [fm^3] sum over the pairs of the distribution of both nucleons (np: tagged on the proton and on the neutron). Divide by A-1 for the mean field of the nucleus
     */
    const IsoMatrixElement& mean_field(std::size_t ip) const { return mf[ip]; }
    /**
     * @brief Correlated part.
     * @param ip index of the momentum
     * @return [fm^3] the six terms
     */
    const std::array<IsoMatrixElement, TERMS>& terms(std::size_t ip) const { return corr[ip]; }
    /// @return the largest multipole u that occurs
    int largest_multipole() const { return umax; }

private:
    std::vector<IsoMatrixElement> mf;
    std::vector<std::array<IsoMatrixElement, TERMS>> corr;
    int umax = 0;
};

} // namespace lca
#endif // ONE_BODY_DENSITY_H
