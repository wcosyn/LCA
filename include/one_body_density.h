#ifndef ONE_BODY_DENSITY_H
#define ONE_BODY_DENSITY_H
/**
 * @file one_body_density.h
 * @brief One-body momentum distribution as a Fourier integral over one variable, without a sum over multipoles that has to be cut off.
 */
#include "isomatrixelement.h"
#include "nucleus_iso.h"
#include "options.h"
#include "projected_links.h"
#include "relative_selection.h"
#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace lca {

/// The variable of a one-body distribution
enum class Space {
    Momentum,  ///< n(p)
    Coordinate ///< the density rho(r)
};

/**
 * @brief The one-body momentum distribution n(p) or the density rho(r) of all isospin channels from the projected links of a nucleus, not normalised.
 *
 * The operator exp(i x.p1) with p1 = (K+kappa)/sqrt(2) is a product of a relative and a c.m. operator. Averaged over the directions of x its
 * matrix element between two pair states is a finite sum over one multipole u (triangle rules) of D^u(x) E^u(x), two one-dimensional integrals over the
 * relative and the c.m. momentum, and n(p) = (2/pi) int x^2 j0(px) F(x) dx. Nothing is truncated (manual, section "One-body distributions
 * as a Fourier integral"). density_iso_ob3::compute() uses it; density_iso_ob3::compute_multipoles() is the older independent calculation.
 *
 * D^u is not calculated for every pair of functions. For x along z the relative operator shifts the two functions against each other, and without the correlation
 * functions their product is a finite sum of oscillator functions (shifted_products.h, as in WignerDensity with y = 0). The strengths of all links, times E^u, are
 * added in these coefficients at a few values of x, and one two-dimensional integral with the correlation functions is left for every x.
 *
 * The density rho(r) is the same formula with r1 = (R+rho)/sqrt(2) instead of p1: the radial functions are f(rho) R_nl(rho) instead of their Bessel transforms,
 * and the phases i^l of the momentum space functions are absent. Both functions then have the same argument, and the remaining integral has one dimension.
 */
class OneBodyDensity {
public:
    static constexpr int TERMS = 6; ///< central, tensor, spin-isospin, central-tensor, central-spin-isospin, tensor-spin-isospin (columns of ObDistribution)

    /**
     * @brief Does the whole calculation.
     * @param links projected link strengths of the nucleus
     * @param s central type and correlation switches (the oscillator parameter is given separately, the other settings are not used)
     * @param nu [fm^-2] oscillator parameter
     * @param p [fm^-1] momenta, or [fm] radii
     * @param selection selection of the pair states before the correlation operator
     * @param refine factor for the numbers of nodes and the limits of the integrals (1: the standard rules; larger to check them)
     * @param space momentum distribution or density
     * @param A remove the motion of the centre of mass of a nucleus with this number of nucleons (0: keep it). It multiplies F(x) by exp(-nu x^2/(4A)) (1/nu for the density),
     *          because the c.m. is in a 0s state, see options::Settings::centre_of_mass()
     */
    OneBodyDensity(const ProjectedLinks& links, const options::Settings& s, double nu, const std::vector<double>& p, const StateSelection& selection = StateSelection(), double refine = 1.,
                   Space space = Space::Momentum, int A = 0);

    /**
     * @brief Mean field.
     * @param ip index of the momentum
     * @return [fm^3, density fm^-3] sum over the pairs of the distribution of both nucleons (np: tagged on the proton and on the neutron). Divide by A-1 for the mean field of the nucleus
     */
    const IsoMatrixElement& mean_field(std::size_t ip) const { return mf[ip]; }
    /**
     * @brief Correlated part.
     * @param ip index of the momentum
     * @return [fm^3, density fm^-3] the six terms
     */
    const std::array<IsoMatrixElement, TERMS>& terms(std::size_t ip) const { return corr[ip]; }
    /// @return the largest multipole u that occurs
    int largest_multipole() const { return umax; }

private:
    std::vector<IsoMatrixElement> mf;
    std::vector<std::array<IsoMatrixElement, TERMS>> corr;
    int umax = 0;
};

/**
 * @brief The part of the momentum distribution of one isospin channel that comes from the pairs of two shells.
 *
 * The shells are those of the two nucleons before the correlation operator acts. The numbers have the same normalisation as OneBodyDensity: the mean
 * field still has to be divided by A-1, and everything by the norm of the channel.
 */
struct ShellPart {
    static constexpr int TERMS = OneBodyDensity::TERMS; ///< number of correlated terms

    int channel;  ///< 0-3: pp, nn, np_p (the proton of the np pairs), np_n (the neutron)
    int i1;       ///< index in Shell::shells of the first nucleon, the neutron of an np pair
    int i2;       ///< index in Shell::shells of the second nucleon, the proton of an np pair
    double pairs; ///< number of pairs in these two shells

    /// The mean field and the six correlated terms of one quantity
    struct Terms {
        double mf;                       ///< mean field
        std::array<double, TERMS> terms; ///< correlated terms, in the order of OneBodyDensity::terms()
        /// @return the correlated part
        double corr() const;
        /// @brief Multiplies all terms. @param mean_field factor for the mean field @param correlated factor for the correlated terms
        void scale(double mean_field, double correlated);
    };
    std::vector<Terms> n; ///< [fm^3] n(p) for all momenta
    Terms norm;           ///< integral of p^2 n(p) over all momenta
    Terms high;           ///< integral of p^2 n(p) above a momentum
};

/**
 * @brief The one-body momentum distribution split by pairs of shells, all of them in one calculation.
 *
 * The formula is that of OneBodyDensity, which is linear in the link strengths, and these are sums over the pairs of shells. All radial integrals are shared. For
 * two given radial functions and a multipole the antisymmetry (l+S+T odd) leaves one value of T for each S, so a strength is two numbers per pair of
 * shells; pp, nn and np differ in the occupation only, and interchanging the shells of neutron and proton changes the sign of the T = 0, 1 interference.
 */
class ShellPairDensity {
public:
    /**
     * @brief Does the whole calculation.
     * @param pairs shell_pairs() of the nucleus
     * @param mosh_path directory of the Moshinsky brackets
     * @param s central type and correlation switches
     * @param nu [fm^-2] oscillator parameter
     * @param p [fm^-1] momenta
     * @param cut [fm^-1] lower limit of ShellPart::high
     * @param selection selection of the pair states before the correlation operator
     * @param refine as in OneBodyDensity
     * @param A mass number (at least 3) to remove the motion of the centre of mass of the nucleus, 0: keep it. The pairs of shells are then the states of PairsAtRest,
     * ShellPart::pairs is their number, and the sum of the parts is OneBodyDensity with the same A
     */
    ShellPairDensity(const std::vector<ShellPair>& pairs, const std::string& mosh_path, const options::Settings& s, double nu, const std::vector<double>& p, double cut,
                     const StateSelection& selection = StateSelection(), double refine = 1., int A = 0);

    /**
     * @brief The same for the mean field of the nucleus, with any radial functions (defined in spectator_density.cpp).
     *
     * There are too many links between the states of different oscillator energies to have them for every pair of shells. The correlated part is the direct term of SpectatorDensity
     * without spectator: matrix products of the pair states, with the same radial integrals for all pairs of shells and correlation functions. The mean field
     * comes from the functions of the shells.
     * @param nucleus the nucleus
     * @param s settings the nucleus was made with
     * @param p [fm^-1] momenta
     * @param cut [fm^-1] lower limit of ShellPart::high
     * @param quanta energy of the pair states above two nucleons in the last shell, see SpectatorDensity::Accuracy (negative: the default)
     */
    ShellPairDensity(const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& p, double cut, int quanta = -1);

    /// @return the parts, one per channel and pair of shells with a non-zero number of pairs; the sum of a channel is OneBodyDensity
    const std::vector<ShellPart>& parts() const { return list; }

private:
    std::vector<ShellPart> list;
};

} // namespace lca
#endif // ONE_BODY_DENSITY_H
