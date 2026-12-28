#ifndef DENS_ISO_OB3_H
#define DENS_ISO_OB3_H

#include "density_iso_ob_integrand3.h"
#include "distribution_iso_ob.h"
#include "one_body_density.h"
#include "pair_waves.h"

#include <algorithm>
#include <vector>

/// Parameter of the sums and matrix elements of density_iso_ob3
typedef distribution_ob_params<density_iso_ob_integrand3> dens_ob_params;

/**
 * \brief calculates the one-nucleon momentum distribution n_1(p), outputs all relevant isospin combinations at once
 *
 * - See appendix D3 of PhD Vanhalst for information about the formulas.
 * - Also see the manual, section "One body operators acting on coupled states", for some more derivations/explanation. eq:ob_master is the master formula [the one with missing bits coloured in red]
 * - Matrix elements, sums and output files: distribution_iso_ob
 */
class density_iso_ob3 : public distribution_iso_ob<density_iso_ob_integrand3> {
public:
    /**
     * \brief Constructor from a Settings object: a, b, the central type, the correlation switches, qmax and the grid are taken from it
     * \param nucleus nucleus the operator is evaluated for
     * \param norm normalisation (pair counts) of the isospin channels
     * \param s the settings
     */
    density_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s);

    /**
     * @brief The distributions of all isospin channels on a grid of momenta; write_files() writes these numbers.
     *
     * Calculated by lca::OneBodyDensity: no sum over multipoles is cut off, qmax is not used. With Settings::cm and functions that are not those of the oscillator the motion of the
     * centre of mass is removed approximately, see lca::OscillatorReference; that takes two more calculations.
     * @param k [fm^-1] momenta
     * @param nA selects contributions with HO relative quantum number n of A (bra) (-1 = all); the same for lA, nB, lB
     * @param lA see nA
     * @param nB see nA
     * @param lB see nA
     * @return [fm^3] the values with full precision, every channel divided by its norm
     */
    lca::ObDistribution compute(const std::vector<double>& k, int nA = -1, int lA = -1, int nB = -1, int lB = -1);

    /**
     * @brief The densities rho(r) of all isospin channels, by lca::OneBodyDensity in coordinate space.
     * @param r [fm] distances from the centre of the oscillator potential
     * @return [fm^-3] the values with full precision (r is set, k is empty), every channel divided by its norm; the integral of r^2 rho is the number of nucleons.
     *         The selection of select() applies. With Settings::cm r is the distance from the centre of mass; for functions that are not those of the oscillator see
     *         density_at_rest().
     */
    lca::ObDistribution compute_density(const std::vector<double>& r);

    /**
     * @brief Calculates compute_density() for the radii of the grid (options::Grid::density_r()) and writes a file per channel, like write_files().
     * @param files the seven file names, in the order of layout::channels()
     */
    void write_density_files(const std::vector<std::string>& files);

    /**
     * @brief The same distributions from the master formula (eq:ob_master in the manual) with the sum over multipoles up to qmax. Reference for
     * compute(): other radial integrals and other angular sums, but 10 to 25 times slower.
     * @param k [fm^-1] momenta
     * @param nA see compute(); the same for lA, nB, lB
     * @param lA see nA
     * @param nB see nA
     * @param lB see nA
     * @return see compute()
     */
    lca::ObDistribution compute_multipoles(const std::vector<double>& k, int nA = -1, int lA = -1, int nB = -1, int lB = -1);

    /**
     * @brief Sets how many orders k of the Bessel function with the one-body momentum (l1 in the master formula) compute_multipoles() treats at once. The result
     * does not depend on it. The default 4 is as fast as all at once and needs a quarter of the memory for 108Ag; 1 saves little more.
     * @param width number of orders, at least 1
     */
    void set_slice(int width) { slice_width = std::max(width, 1); }

protected:
    virtual lca::ObDistribution compute_on_grid(int nA, int lA, int nB, int lB) override;

private:
    /// The values from lca::OneBodyDensity, normalised, stored in result
    void one_body(lca::ObDistribution& result, const std::vector<double>& points, lca::Space space, const lca::StateSelection& selected);
    /// Number of orders k that compute_multipoles() treats at once
    int slice_width = 4;
    /// Replaces the values of a result by those without the motion of the centre of mass, from an oscillator (lca::OscillatorReference)
    void correct_centre(lca::ObDistribution& result) const;
    /**
     * @brief Replaces the densities by those relative to the centre of mass, for functions that are not those of the oscillator.
     *
     * A column c with integral w is w times the mean field, plus the rest. The mean field relative to the centre of mass is exact (lca::DensityAtRest). The rest, which has the integral 0,
     * is corrected with the oscillator of lca::OscillatorReference: c_int = w I_int + (h - w' H)_int + D, with I the normalised mean field and h, w', H the same quantities of the oscillator.
     * D is (c - w I) - (h - w' H), its Fourier transform multiplied by exp(l/(1+l/2)), l = q^2/(4 A nu): the factor exp(l) of the oscillator for small q, but bounded, because functions
     * that are not Gaussians would be enhanced without limit. Norms and second moments are not changed by it. Exact without correlations and for the oscillator, columns that add up still do.
     * @param result the densities with the motion, at the radii result.r
     * @param rule integration rule whose nodes are among these radii
     * @param node index in result.r of every node
     */
    void density_at_rest(lca::ObDistribution& result, const lca::Nodes& rule, const std::vector<size_t>& node) const;
    /// The settings; cm: remove the motion of the centre of mass (not in compute_multipoles())
    options::Settings settings;
    /// The correction for the centre of mass comes from an oscillator
    bool approximate;
};

#endif // DENS_ISO_OB3
