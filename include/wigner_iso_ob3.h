#ifndef WIGNER_ISO_OB3_H
#define WIGNER_ISO_OB3_H

#include "distribution_iso_ob.h"
#include "wigner_iso_ob_integrand3.h"

#include <cstddef>
#include <vector>

/// Parameter of the sums and matrix elements of wigner_iso_ob3
typedef distribution_ob_params<wigner_iso_ob_integrand3> wigner_ob_params;

/**
 * \brief calculates the one-nucleon wigner distribution w_1(p,r), outputs all relevant isospin combinations at once
 *
 * - See LCA manual for information about the formulas, appendix D3 of PhD Vanhalst is also relevant since the derivation has many similarities.
 * - compute() uses lca::WignerDensity (a Fourier integral, no sum that is cut off); compute_multipoles() is the older calculation as a sum over the multipoles q
 * - Matrix elements, sums and output files: distribution_iso_ob
 */
class wigner_iso_ob3 : public distribution_iso_ob<wigner_iso_ob_integrand3> {
public:
    /**
     * \brief Constructor from a Settings object: a, b, the central type, the correlation switches, qmax and the grid are taken from it
     * \param nucleus nucleus the operator is evaluated for
     * \param norm normalisation (pair counts) of the isospin channels
     * \param s the settings; with `cm` the distribution of p1 - P_A/A and r1 - R_A, without the motion of the centre of mass of the nucleus (exact for the oscillator; for
     * other functions exact for the mean field, the correlated part with the correction of lca::OscillatorReference)
     * \throws lca::Error for `cm` with A < 3
     */
    wigner_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s);

    /**
     * @brief The distributions of all isospin channels on a grid of momenta and positions; write_files() writes these numbers.
     *
     * @param k [fm^-1] momenta
     * @param r [fm] positions
     * @param nA selects contributions with HO relative quantum number n of A (bra) (-1 = all); the same for lA, nB, lB
     * @param lA see nA
     * @param nB see nA
     * @param lB see nA
     * @return [] the values with full precision; column MF is not divided by the norm, TOTAL is MF/norm + CORR
     */
    lca::ObDistribution compute(const std::vector<double>& k, const std::vector<double>& r, int nA = -1, int lA = -1, int nB = -1, int lB = -1);

    /**
     * @brief The same distributions as a sum over multipoles up to qmax (manual, eq:wigner_master). Reference for compute(): other radial integrals and other
     * angular sums, but slower for all nuclei (208Pb: 10 minutes) and only with the motion of the centre of mass (throws lca::Error for `cm`).
     * @param k [fm^-1] momenta
     * @param r [fm] positions
     * @param nA see compute(); the same for lA, nB, lB
     * @param lA see nA
     * @param nB see nA
     * @param lB see nA
     * @return see compute()
     */
    lca::ObDistribution compute_multipoles(const std::vector<double>& k, const std::vector<double>& r, int nA = -1, int lA = -1, int nB = -1, int lB = -1);

    /**
     * @brief Sets how many multipoles q compute_multipoles() treats at once; the result does not depend on it, memory use and time do.
     * @param width number of multipoles, 0: automatic_slice() (the default)
     */
    void set_slice(int width) { slice_width = width; }
    /**
     * @brief Number of multipoles per slice: all of them for light nuclei, one at a time for A > 100 (108Ag has 13500 links).
     * @param links number of linked pairs of states without projections (lca::ProjectedLinks::links())
     * @return the width, at least 1
     */
    static int automatic_slice(size_t links);

protected:
    virtual lca::ObDistribution compute_on_grid(int nA, int lA, int nB, int lB) override;

private:
    const options::Settings settings; ///< as given to the constructor
    const bool approximate;           ///< with `cm` and a mean field that is not an oscillator
    /**
     * @brief compute() for a mean field that is not an oscillator, without the motion of the centre of mass.
     *
     * A column c with the integral w is c_int = D[c] + w (I_int - D[I]) + (h_int - D[h]) - w' (H_int - D[H]): I is the mean field of its species with the integral 1, h, w', H the
     * same quantities of the oscillator, D multiplies the Fourier transform by lca::bounded_factor() of x and of y. It is linear in c, the whole mean field is I_int, for the
     * oscillator it is exact, and the integrals over r and p are those of lca::PartsAtRest.
     * @param k [fm^-1] momenta
     * @param r [fm] positions
     * @param selected selection of pair states
     * @return see compute()
     */
    lca::ObDistribution at_rest(const std::vector<double>& k, const std::vector<double>& r, const lca::StateSelection& selected);
    /// Number of multipoles that compute_multipoles() treats at once, 0: automatic_slice()
    int slice_width = 0;
};

#endif // WIGNER_ISO_OB3_H
