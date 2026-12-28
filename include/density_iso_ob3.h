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
     * Calculated by lca::OneBodyDensity: no sum over multipoles is cut off, qmax is not used. With Settings::cm and functions that are not those of the oscillator see
     * at_rest(); that takes two more calculations.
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
     *         at_rest().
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
    /// @param x [fm^-1] momentum or [fm] radius @param space which of them @return mean field of all pair states from the functions of the shells, times (A-1), not normalised
    IsoMatrixElement mean_field_of_shells(double x, lca::Space space) const;
    /// Number of orders k that compute_multipoles() treats at once
    int slice_width = 4;
    /**
     * @brief The distributions relative to the centre of mass, for functions that are not those of the oscillator.
     *
     * Every column is corrected by lca::PartsAtRest, also those of a selection of pair states. Exact for the mean field of all states and for the oscillator, columns and selections that add up still do.
     * @param points [fm^-1] momenta or [fm] radii
     * @param space momentum distribution or density
     * @param selected pair states, if they are not given to select()
     * @return the distributions, k and r are not set
     */
    lca::ObDistribution at_rest(const std::vector<double>& points, lca::Space space, const lca::StateSelection& selected);
    /// The settings; cm: remove the motion of the centre of mass (not in compute_multipoles())
    options::Settings settings;
    /// The correction for the centre of mass comes from an oscillator
    bool approximate;
};

#endif // DENS_ISO_OB3
