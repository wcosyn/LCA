#ifndef DISTRIBUTION_ISO_OB_H
#define DISTRIBUTION_ISO_OB_H
/**
 * @file distribution_iso_ob.h
 * @brief Common part of the one-body momentum distribution (density_iso_ob3) and the Wigner distribution (wigner_iso_ob3).
 */
#include "isomatrixelement.h"
#include "isopaircoef.h"
#include "nucleus_iso.h"
#include "ob_distribution.h"
#include "operator_virtual_iso_ob.h"
#include "options.h"
#include "projected_links.h"
#include "relative_selection.h"

#include <memory>
#include <functional>
#include <string>
#include <vector>

/**
 * @brief Parameter of the sums and matrix elements of distribution_iso_ob: the selection and the integrand tables that they fill.
 * @tparam Integrand class of the tables, density_iso_ob_integrand3 or wigner_iso_ob_integrand3
 */
template <class Integrand>
struct distribution_ob_params {
    double p;       ///< [fm^-1] nucleon momentum
    int nA;         ///< selects pairs with this relative n in the bra, -1 for all
    int lA;         ///< selects pairs with this relative OAM in the bra, -1 for all
    int nB;         ///< selects pairs with this relative n in the ket, -1 for all
    int lB;         ///< selects pairs with this relative OAM in the ket, -1 for all
    Integrand* i0;  ///< no correlation
    Integrand* ic;  ///< one side correlated by the central correlation
    Integrand* it;  ///< one side correlated by the tensor correlation
    Integrand* is;  ///< one side correlated by the spin-isospin correlation
    Integrand* icc; ///< both sides correlated: central, central
    Integrand* ict; ///< both sides correlated: central, tensor
    Integrand* itt; ///< both sides correlated: tensor, tensor
    Integrand* iss; ///< both sides correlated: spin-isospin, spin-isospin
    Integrand* ics; ///< both sides correlated: central, spin-isospin
    Integrand* ist; ///< both sides correlated: spin-isospin, tensor
};

/**
 * @brief One-body distribution of all isospin channels at once: everything that n(k) and w(k,r) have in common.
 *
 * Both distributions are the same sum over pair states, multipoles q and orders k (master formula, eq:ob_master in the manual); only the radial
 * integrals that are multiplied with the strengths differ. The base class has the matrix elements, the filling of the integrand tables, the sum
 * over slices and the output files; the derived classes choose the grid, the slices and the factor in front.
 *
 * The differences between the two integrand classes (constructor, q as extra quantum number, r as extra argument) are in a traits class in
 * the .cpp file, where the template is instantiated for the two of them.
 * @tparam Integrand class of the integrand tables, density_iso_ob_integrand3 or wigner_iso_ob_integrand3
 */
template <class Integrand>
class distribution_iso_ob : public operator_virtual_iso_ob<distribution_ob_params<Integrand>> {
public:
    /// Type of the parameter of the sums and matrix elements
    typedef distribution_ob_params<Integrand> Params;

    /**
     * @brief Constructor
     * @param nucleus nucleus the operator is evaluated for
     * @param norm normalisation (pair counts) of the isospin channels
     * @param s the settings: a, b, central type, correlation switches, qmax and grid
     */
    distribution_iso_ob(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s);

    /**
     * @brief Keep only the contributions of these pair states in everything that is calculated afterwards.
     *
     * The quantum numbers are those before the correlation operator, A = bra and B = ket; for A != B the average of both orders is taken. The norms stay as
     * they are. With T = 0 or 1 the interference of both is left out, it is the difference between the proton and the neutron of the np pairs.
     * @param selection the selection; it cannot be combined with the arguments nA, lA, nB, lB of the other functions
     */
    void select(const lca::StateSelection& selection);

    /**
     * @brief Computes the distributions and writes them to seven files with the historical names (`dens_iso_ob5.*`, `wigner_iso_ob2.*`).
     *
     * @param outputdir output directory
     * @param name name of the nucleus, used in the file names
     * @param[out] intmf integral over the mean-field part, all nucleons
     * @param[out] intcorr integral over the correlated part, all nucleons. For n(k) the sum intmf + intcorr is A (up to the grid); for w(k,r) intmf
     * is not divided by the norm
     * @param nA selects pairs with this relative n in the bra, -1 for all
     * @param lA selects pairs with this relative OAM in the bra, -1 for all
     * @param nB selects pairs with this relative n in the ket, -1 for all
     * @param lB selects pairs with this relative OAM in the ket, -1 for all
     */
    void write(const std::string& outputdir, const std::string& name, double& intmf, double& intcorr, int nA = -1, int lA = -1, int nB = -1, int lB = -1);

    /**
     * @brief Same as write(), to explicitly given file names (the layouts of output_layout.h).
     * @param files the seven output files in the order pp, nn, np_p, np_n, all_p, all_n, all (layout::channels())
     * @param[out] intmf see write()
     * @param[out] intcorr see write()
     * @param nA see write(); the same for lA, nB, lB
     * @param lA see nA
     * @param nB see nA
     * @param lB see nA
     */
    void write_files(const std::vector<std::string>& files, double& intmf, double& intcorr, int nA = -1, int lA = -1, int nB = -1, int lB = -1);

    /**
     * @brief returns the factor arising from a one-body operator acting on a coupled state
     * @param a the power in \f$ i^{a}[ 1 + (-1)^{a} ] \f$
     * @return returns 0 if power is odd, -2 if power is multiple of 2 (but not of 4), and 2 if multiple of 4
     */
    int get_me12_factor(const int a) const {
        if (a & 0b01) {
            return 0;
        } else if (a & 0b10) {
            return -2;
        } else {
            return 2;
        }
    }

    // The matrix elements (documented in operator_virtual_iso_ob) store their result in the tables of params and return 0
    virtual double get_me(const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& links) override;
    virtual double get_me_corr_left(const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& links) override;
    virtual double get_me_corr_right(const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& links) override;
    virtual double get_me_corr_both(const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& links) override;

    /**
     * @brief returns the maximum value used for q (multipoles) in the summation of Eq. D.37 PhD Vanhalst (see LCA manual too for comments on that formula)
     */
    int get_qmax() const { return qmax; }

protected:
    /**
     * @brief Opens the files, calculates and writes them: a momentum distribution, a Wigner distribution or a density, depending on the grids of the result.
     * @param names the seven file names @param calculate gives the values @param[out] intmf see write() @param[out] intcorr see write()
     * @param nA see write() @param lA see write() @param nB see write() @param lB see write()
     */
    void write_result(const std::vector<std::string>& names, const std::function<lca::ObDistribution()>& calculate, double& intmf, double& intcorr, int nA, int lA, int nB, int lB);

    // members of the (dependent) base class that are used here and in the derived classes
    using operator_virtual_iso_ob<Params>::nucleus;
    using operator_virtual_iso_ob<Params>::central_type;
    using operator_virtual_iso_ob<Params>::bcentral;
    using operator_virtual_iso_ob<Params>::tensor;
    using operator_virtual_iso_ob<Params>::spinisospin;
    using operator_virtual_iso_ob<Params>::norm;
    using operator_virtual_iso_ob<Params>::A;
    using operator_virtual_iso_ob<Params>::nu;
    using operator_virtual_iso_ob<Params>::get_central_me;
    using operator_virtual_iso_ob<Params>::get_tensor_me;
    using operator_virtual_iso_ob<Params>::get_spinisospin_me;

    /**
     * @brief Fills the integrand tables with the sums over the projections (mj, ML) of the pair states done first.
     *
     * The distribution averaged over the directions is a sum of products of scalars: the link strengths are projected on J (lca::ProjectedLinks)
     * and the angular part is evaluated once per set of quantum numbers without projections (lca::OrbitalTable), manual section "Sums over the
     * projections". The tables are those of fill_direct() up to rounding, for any occupation of the shells.
     * @param dop the tables (all of them must be set) and the selection nA, lA, nB, lB
     * @param first smallest number of the slice: order k of the Bessel function with the one-body momentum (l1 in the master formula) for n(k),
     * multipole q for w(k,r)
     * @param last largest number of the slice
     */
    void fill_projected(Params& dop, int first, int last);
    /// The whole sum in one slice
    void fill_projected(Params& dop);
    /**
     * @brief Reference for fill_projected(): the sum over all linked pair states with get_me(), get_me_corr_left/right/both().
     * @param dop as in fill_projected()
     */
    void fill_direct(Params& dop);

    /**
     * @brief The distributions on a grid, as a sum over slices: only the strengths of one slice are in memory.
     * @param momenta [fm^-1] momenta
     * @param positions [fm] positions, empty for n(k)
     * @param nA selection, as in write(); the same for lA, nB, lB
     * @param lA see nA
     * @param nB see nA
     * @param lB see nA
     * @param largest largest number that is treated in slices, see fill_projected()
     * @param width numbers per slice
     * @param factor factor in front of all sums
     * @param normalised_mf divide the column MF by the norm; the column TOTAL always has it with the norm
     * @return the values
     */
    lca::ObDistribution sum_slices(const std::vector<double>& momenta, const std::vector<double>& positions, int nA, int lA, int nB, int lB, int largest, int width,
                                   double factor, bool normalised_mf);

    /**
     * @brief The distribution on the grid of the settings, for the output files.
     * @param nA selection, as in write(); the same for lA, nB, lB
     * @param lA see nA
     * @param nB see nA
     * @param lB see nA
     * @return the values
     */
    virtual lca::ObDistribution compute_on_grid(int nA, int lA, int nB, int lB) = 0;

    /// @return the link strengths of the selected states
    const lca::ProjectedLinks& links() const { return selected_links ? *selected_links : nucleus->projected_links(); }

    /**
     * @brief Refuse a second selection (both would take the average over the orders of bra and ket).
     * @param nA see write(); the same for lA, nB, lB
     * @param lA see nA
     * @param nB see nA
     * @param lB see nA
     * @throws lca::Error if select() and one of the arguments select something
     */
    void check_selection(int nA, int lA, int nB, int lB) const;

    lca::StateSelection selection;                              ///< see select()
    std::shared_ptr<const lca::ProjectedLinks> selected_links; ///< empty without a selection

    /// Maximum value of the sum over multipoles q, see the formulas in appendix D3 (Eq. D.37) of PhD Vanhalst and the LCA manual
    int qmax;
    options::Grid grid; ///< grid of the output files
};

#endif // DISTRIBUTION_ISO_OB_H
