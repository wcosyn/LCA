#ifndef WIGNER_ISO_OB3_H
#define WIGNER_ISO_OB3_H

#include "nucleus_iso.h"
#include "wigner_iso_ob_integrand3.h"
#include "isopaircoef.h"
#include "operator_virtual_iso_ob.h"
#include "isomatrixelement.h"
#include "ob_distribution.h"

#include <string>
#include <vector>

/**
 * \brief calculates the one-nucleon wigner distribution w_1(p,r), outputs all relevant isospin combinations at once
 *
 * - See LCA manual for information about the formulas, appendix D3 of PhD Vanhalst is also relevant since the derivation has many similarieties .  
 * - Everywhere a void* pointer appears in the virtual functions a wigner_iso_ob3::dens_ob_params pointer is expected!
 */
class wigner_iso_ob3 : public operator_virtual_iso_ob
{
public:
    /**
     * \brief Constructor.
     *
     * @param[in] nucleus contains all uncoupled pairs and/or coupled states + linkstrengths
     * @param hard  1=hard central corr, 0=VMC central corr
     * @param central turn on/off the central correlations.
     * @param tensor turn on/off the tensor correlations .
     * @param isospin turn on/off the spin-isospin correlations .
     * @param norm the renormalization factor needed to renormalize .
     * @param qmax max q for summation .
     * @param a hbaromega parameter a
     * @param b hbaromega parameter b
     */
    wigner_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement &norm, double a, double b, bool hard, bool central= true, bool tensor=true, bool isospin=false, int qmax= 7);
    /**
     * \brief Constructor from a Settings object: a, b, the central type and the correlation switches (and qmax where the class has it) are taken from it
     * \param nucleus nucleus the operator is evaluated for
     * \param norm normalisation (pair counts) of the isospin channels
     * \param s the settings
     */
    wigner_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement &norm, const options::Settings& s)
        : wigner_iso_ob3(nucleus, norm, s.a, s.b, s.hard(), s.corr.central, s.corr.tensor, s.corr.spinisospin, s.qmax) {}

    /**
     * \brief Destructor
     */
    virtual ~wigner_iso_ob3();

    /**
     * \brief Write OBWD to a file.  And computes them of course.  Iterating over coupled states is used in the calculations.
     *
     * @param outputdir outputdir.
     * @param name name of the nucleus, is used in the filename, so be specific enough to avoid overwritein (A,Z).
     * @param nA Selects pairs with certain relative n qn for the bra. -1 if you want all.
     * @param lA Selects pairs with certain relative OAM qn for the bra. -1 if you want all.
     * @param nB Selects pairs with certain relative n qn for the ket. -1 if you want all.
     * @param lB Selects pairs with certain relative OAM qn for the ket. -1 if you want all.
     * @param[out] intmf return integral over mf part of the momentum distribution. 
     * The normalisation will depend on the wigner_iso_ob3::norm value, but in general for the total momentum distribution the sum of intmf + intcorr divided
     * by the total correlated norm for all nucleons will yield something ~A (within algorithm limitations)
     * @param[out] intcorr return integral over corr part of the momentum distribution.
     * The normalisation will depend on the wigner_iso_ob3::norm value, but in general for the total momentum distribution the sum of intmf + intcorr divided
     * by the total correlated norm for all nucleons will yield something ~A (within algorithm limitations)
     */
    void write( const std::string& outputdir , const std::string& name, double& intmf, double& intcorr, int nA= -1, int lA=-1, int nB=-1, int lB=-1);

    /**
     * @brief Same as write(), to explicitly given file names (the layouts of output_layout.h).
     * @param files the seven output files in the order pp, nn, np_p, np_n, all_p, all_n, all (layout::channels())
     * @param intmf mean-field integral (output)
     * @param intcorr correlated integral (output)
     * @param nA shell quantum numbers of the pair restriction, -1 for all (also nB, lA, lB)
     * @param lA see nA
     * @param nB see nA
     * @param lB see nA
     */
    void write_files( const std::vector<std::string>& files, double& intmf, double& intcorr, int nA= -1, int lA=-1, int nB=-1, int lB=-1);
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
    lca::ObDistribution compute( const std::vector<double>& k, const std::vector<double>& r, int nA= -1, int lA=-1, int nB=-1, int lB=-1 );
    /// @return [fm^-1] the momenta of the output files (0 to 4.9 in steps of 0.1)
    static std::vector<double> standard_k();
    /**
     * @param A mass number
     * @return [fm] the 50 positions of the output files (steps of 2.5 A^(1/3)/50, from 0)
     */
    static std::vector<double> standard_r( int A );
    /**
     * @brief returns the factor arising from a one-body operator acting on a coupled state
     * @param a the power in \f$ i^{a}[ 1 + (-1)^{a} ] \f$
     * @return returns 0 if power is odd, -2 if power is multiple of 2 (but not of 4), and 2 if multiple of 4
     */
    int get_me12_factor(const int a) const{ 
        if (a & 0b01) { return 0; } else if (a & 0b10) { return -2; } else { return 2; } 
        }

    //commented in base class operator_virtual_iso_ob
    virtual double get_me( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& links) override;
    virtual double get_me_corr_left( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& links) override;
    virtual double get_me_corr_right( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& links) override;
    virtual double get_me_corr_both( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& links) override;

    /**
     * @brief returns the maximum value used for q (multipoles) in the summation of Eq. D.37 PhD Vanhalst (see LCA manual too for comments on that formula)
     */
    int get_qmax() const{
        return qmax;
    };

private:
    /**
     * \brief Maximum value for sum over multipoles.
     *
     * For more information over q, see the formulas in appendix D3 (Eq. D.37) and LCA manual
     */
    int qmax;

protected:
    /**
     * @struct dens_ob_params
     * \brief Structure used by the wigner_iso_ob3 class, used where the base class functions have void* pointers as arguments.
     *
     * @var dens_ob_params::p
     * \brief [fm^-1] nucleon momentum.
     * @var dens_ob_params::nA
     * \brief Selects pairs with certain relative n qn for the bra. -1 if you want all.
     * @var dens_ob_params::lA
     * \brief Selects pairs with certain relative OAM qn for the bra. -1 if you want all.
     * @var dens_ob_params::nB
     * \brief Selects pairs with certain relative n qn for the ket. -1 if you want all.
     * @var dens_ob_params::lB
     * \brief Selects pairs with certain relative OAM qn for the ket. -1 if you want all.
     * @var dens_ob_params::i0
     * \brief integral for uncorrelated system. [used for output]
     * @var dens_ob_params::ic
     * \brief integral for system with one pair correlated by central correlation. [used for output]
     * @var dens_ob_params::it
     * \brief integral for system with one pair correlated by tensor correlation. [used for output]
     * @var dens_ob_params::is
     * \brief integral for system with one pair correlated by spin-isospin correlation. [used for output]
     * @var dens_ob_params::icc
     * \brief integral for system with both pairs correlated by central correlation. [used for output]
     * @var dens_ob_params::itt
     * \brief integral for system with both pairs correlated by tensor correlation. [used for output]
     * @var dens_ob_params::iss
     * \brief integral for system with both pairs correlated by spin-isospin correlation. [used for output]
     * @var dens_ob_params::ict
     * \brief integral for system with one pair correlated by central, and one by tensor correlations. [used for output]
     * @var dens_ob_params::ics
     * \brief integral for system with one pair correlated by central, and one by spin-isospin correlations. [used for output]
     * @var dens_ob_params::ist
     * \brief integral for system with one pair correlated by tensor, and one by spin-isospin correlations. [used for output]
     */
    struct wigner_ob_params {
        double p;
        int nA;
        int lA;
        int nB;
        int lB;
        wigner_iso_ob_integrand3* i0;
        wigner_iso_ob_integrand3* ic;
        wigner_iso_ob_integrand3* it;
        wigner_iso_ob_integrand3* is;
        wigner_iso_ob_integrand3* icc;
        wigner_iso_ob_integrand3* ict;
        wigner_iso_ob_integrand3* itt;
        wigner_iso_ob_integrand3* iss;
        wigner_iso_ob_integrand3* ics;
        wigner_iso_ob_integrand3* ist;
    };

    /**
     * @brief Fills the integrand tables with the sums over the projections (mj, ML) of the pair states done first.
     *
     * The Wigner distribution depends on the angle between r and k, but the one averaged over the directions is a sum over the multipoles q
     * of products of scalars, so the method of density_iso_ob3::fill_projected() holds for every q (manual section "Sums over the projections").
     * The tables are those of fill_direct() up to rounding, for any occupation of the shells.
     * @param dop the tables (all of them must be set) and the selection nA, lA, nB, lB
     */
    void fill_projected( wigner_ob_params& dop );
    /**
     * @brief Reference for fill_projected(): the sum over all linked pair states with get_me(), get_me_corr_left/right/both().
     * @param dop as in fill_projected()
     */
    void fill_direct( wigner_ob_params& dop );

};

#endif // WIGNER_ISO_OB3
