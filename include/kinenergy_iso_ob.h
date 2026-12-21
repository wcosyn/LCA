#ifndef KINENERGY_ISO_OB_H
#define KINENERGY_ISO_OB_H
/**
 * @file kinenergy_iso_ob.h
 * @brief One-body kinetic energy in the LCA, isospin resolved (pp, nn, np) in a single pass.
 */
#include "nucleus_iso.h"
#include "operator_virtual_iso_ob.h"

/**
 * @brief Expectation value of the one-body kinetic energy \f$ \sum_i p_i^2/2m \f$ in the LCA wave function,
 * with all isospin pair channels (pp, nn, np) from one pass over the coupled pair states of a NucleusIso.
 *
 * This is the isospin-resolved version of kinenergy_ob (which works on Pair objects and only distinguishes
 * "all", "protons" and "neutrons"). It follows the structure of rms_iso_ob: the pair states are expanded in relative
 * \f$(n,l)\f$ and centre-of-mass \f$(N,L)\f$ harmonic oscillator states (Moshinsky brackets), the pair kinetic energy is
 * \f$ T_1+T_2 = T_{cm} + T_{rel} \f$, and the correlated expectation value contains the terms with one correlation operator
 * acting to the left (get_me_corr_left), to the right (get_me_corr_right) and on both sides (get_me_corr_both).
 * Central, tensor and spin-isospin correlation operators are implemented, with the same matrix elements
 * and signs as norm_iso_ob and rms_iso_ob. The radial integrals are those of kinenergy_ob (Maarten Vanhalst's analytic
 * expressions: the kinetic energy is integrated over all momenta, \f$ k \to \infty \f$, there is no cut-off at the
 * non-relativistic limit as one has when integrating the momentum distribution on the finite grid written by the drivers).
 *
 * <b>Units and normalisation.</b> The results are in units of \f$ \hbar^2/2m \f$ [fm^-2]; multiply by 20.7498 MeV fm^2
 * (the value used throughout the code, \f$ \hbar^2/2m \f$ for \f$ m=938 \f$ MeV) to get MeV. The result of sum_me_coefs()
 * and sum_me_corr() are the same quantities as kinenergy_ob::sum_me_pairs / sum_me_corr_pairs split in channels, divided by the
 * IsoMatrixElement `norm` passed to the constructor: with `norm` = (1,1,1,1) the sum pp+nn+np_p+np_n of the mean-field part is the
 * total kinetic energy of all A nucleons \f$ \nu \sum (2n+l+3/2) \f$ and the sum of the correlated parts is
 * the correlated part of the total kinetic energy. To get the kinetic energy per nucleon of the correlated nucleus
 * divide (mean field + correlated) by the total norm of the same set of correlations (norm_iso_ob) and by A.
 * Per-channel values: pp (nn) is the kinetic energy carried by the pp (nn) pairs, np_p (np_n) the kinetic energy of the proton
 * (neutron) of the np pairs.
 *
 * <b>Proton versus neutron in np pairs.</b> The kinetic energy of the proton of an np pair differs from that of the neutron by
 * \f$ \langle \mathbf{P}\cdot\mathbf{p} \rangle \f$ (the analogue of the \f$ 2\mathbf{R}\cdot\mathbf{r} \f$ term in
 * rms_iso_ob), which couples isospin T=0 and T=1 pair states. It is implemented (cross_me(), for the mean field and for the left, right and
 * both correlated terms with central, tensor and spin-isospin correlations), so np_p != np_n for N != Z; for N = Z the two are equal. Checks
 * (test_kinenergy_iso): for the mean field protons pp + np_p = \f$ \nu\sum_Z (2n+l+3/2) \f$ and neutrons nn + np_n likewise (exact, also
 * for N != Z), and for 9Be the per-channel T of the correlated part agrees with \f$ \int k^4 n(k) / \int k^2 n(k) \f$ of the channel
 * momentum distributions (density_iso_ob3) up to the tail beyond the k = 14.9 fm^-1 grid used for the check.
 *
 * @see kinenergy_ob legacy pair based implementation, used to validate this class
 * @see rms_iso_ob similar operator
 */
class kinenergy_iso_ob : public operator_virtual_iso_ob
{
public:
    /**
     * @brief Constructor
     *
     * @param nucleus pointer to NucleusIso that holds all paircoefs and link strengths
     * @param norm denominator of the matrix elements: (1,1,1,1) gives absolute kinetic energies, see the class description
     * @param nu1 [MeV] coefficient a of \f$ \hbar\omega = a A^{-1/3} - b A^{-2/3} \f$ (default 45)
     * @param nu2 [MeV] coefficient b of \f$ \hbar\omega = a A^{-1/3} - b A^{-2/3} \f$ (default 25)
     * @param hard true: hard-core central correlation function, false: soft (VMC) central correlation
     * @param central enable the central correlation
     * @param tensor enable the tensor correlation
     * @param isospin enable the spin-isospin correlation
     */
    kinenergy_iso_ob(NucleusIso* nucleus, const IsoMatrixElement &norm, double nu1, double nu2, bool hard, bool central= true, bool tensor=true, bool isospin=true);
    /**
     * \brief Constructor from a Settings object: a, b, the central type and the correlation switches (and qmax where the class has it) are taken from it
     * \param nucleus nucleus the operator is evaluated for
     * \param norm normalisation (pair counts) of the isospin channels
     * \param s the settings
     */
    kinenergy_iso_ob(NucleusIso* nucleus, const IsoMatrixElement &norm, const options::Settings& s)
        : kinenergy_iso_ob(nucleus, norm, s.a, s.b, s.hard(), s.corr.central, s.corr.tensor, s.corr.spinisospin) {}

    /// destructor
    virtual ~kinenergy_iso_ob() {};

    /**
     * @brief Selection of coefficients with specific relative quantum numbers; -1 means no selection
     */
    struct kin_ob_params {
        int nA; ///< relative n of the left paircoef
        int lA; ///< relative l of the left paircoef
        int nB; ///< relative n of the right paircoef
        int lB; ///< relative l of the right paircoef
    };

    /**
     * @brief Mean-field matrix element \f$\langle pc_1 | T_1+T_2 | pc_2 \rangle\f$ of two (linked) pair coefficients
     *
     * Non-zero for equal S, T, j, m_j, L, M_L and l: the cm kinetic energy for equal relative (n,l), plus the relative
     * kinetic energy for equal (N,L). Both are tridiagonal in the radial quantum number (HO ladder).
     * @param pc1 left pair coefficient
     * @param pc2 right pair coefficient
     * @param params pointer to a kin_ob_params
     * @param link link strength between the two paircoefs (not used here: applied in the sum_me functions)
     * @return [fm^-2] matrix element in units of \f$\hbar^2/2m\f$; for different isospin T only the P.p term (see cross_me())
     */
    virtual double get_me( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& link) override;
    /**
     * @brief Correlated matrix element with one correlation operator acting on the bra (left):
     * \f$\langle pc_1 | l^\dagger (T_1+T_2) | pc_2 \rangle\f$, equal to get_me_corr_right with the roles of the two paircoefs exchanged
     * @param pc1 left pair coefficient
     * @param pc2 right pair coefficient
     * @param params pointer to a kin_ob_params
     * @param link link strength between the two paircoefs (not used here)
     * @return [fm^-2] in units of \f$\hbar^2/2m\f$
     */
    virtual double get_me_corr_left( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& link) override;
    /**
     * @brief Correlated matrix element with one correlation operator acting on the ket (right):
     * \f$\langle pc_1 | (T_1+T_2)\, l | pc_2 \rangle\f$. Radial integrals as in kinenergy_ob::get_me_corr_right
     * @param pc1 left pair coefficient
     * @param pc2 right pair coefficient (the one carrying the correlation function)
     * @param params pointer to a kin_ob_params
     * @param link link strength between the two paircoefs (not used here)
     * @return [fm^-2] in units of \f$\hbar^2/2m\f$
     */
    virtual double get_me_corr_right( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& link) override;
    /**
     * @brief Correlated matrix element with a correlation operator on both sides:
     * \f$\langle pc_1 | l^\dagger (T_1+T_2)\, l | pc_2 \rangle\f$, including the interference terms between the central, tensor
     * and spin-isospin correlation functions (signs as in norm_iso_ob). Radial integrals as in kinenergy_ob::get_me_corr_both
     * @param pc1 left pair coefficient
     * @param pc2 right pair coefficient
     * @param params pointer to a kin_ob_params
     * @param link link strength between the two paircoefs (not used here)
     * @return [fm^-2] in units of \f$\hbar^2/2m\f$
     */
    virtual double get_me_corr_both( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& link) override;

    /**
     * @brief Reset the oscillator parameter, the normalisation and the tabulated correlation function coefficients
     * (the correlation function type, hard or soft, is the one currently set with setHard()).
     * @param nu1 [MeV] new a in \f$ \hbar\omega = a A^{-1/3} - b A^{-2/3} \f$
     * @param nu2 [MeV] new b
     * @param newnorm new denominator of the matrix elements
     */
    virtual void nunorm(double nu1, double nu2, IsoMatrixElement newnorm);

    /**
     * @brief Tridiagonal HO matrix element of the kinetic energy of one oscillator coordinate between radial states n1 and n2
     *
     * \f$ \langle n_1 l | p^2/2m | n_2 l \rangle = \nu\,[(2n+l+3/2)\delta_{n_1 n_2} + \sqrt{n_>(n_<+l+3/2)}\,\delta_{|n_1-n_2|,1}] \f$
     * with \f$ n_> = \max(n_1,n_2) \f$ (phase convention of laguerre_coeff(): radial functions positive at the origin).
     * Used for both the relative (n,l) and the centre-of-mass (N,L) motion.
     * @param n1 radial quantum number, bra
     * @param n2 radial quantum number, ket
     * @param l orbital angular momentum (equal in bra and ket)
     * @return [fm^-2] matrix element in units of \f$\hbar^2/2m\f$, 0 if |n1-n2|>1
     */
    double ho_kinetic(int n1, int n2, int l) const;

protected:
    /**
     * @brief Isospin-changing (T = 0 <-> 1) matrix element of the proton-neutron kinetic energy difference of an np pair
     *
     * With \f$ \mathbf{p}_{1,2} = (\mathbf{P} \pm \mathbf{p})/\sqrt{2} \f$ the kinetic energy of particle 1 (the proton, as in
     * rms_iso_ob) is \f$ \tfrac12 (T_1+T_2) + u\,\mathbf{P}\cdot\mathbf{p} \f$ with \f$ u=\hbar^2/2m \f$, and
     * \f$ \mathbf{P}\cdot\mathbf{p} = -\nabla_R\cdot\nabla_r \f$. The returned value is \f$ 2\,u\,\mathbf{P}\cdot\mathbf{p}
     * = -2\nu\,\nabla_X\cdot\nabla_x \f$ in oscillator units; the framework (sum_me_coefs / sum_me_corr) multiplies it
     * with the factors \f$ \pm\tfrac12 \f$ that give the proton (+) and neutron (\f$(-1)^{\Delta T}\f$) parts, exactly as for the
     * \f$ 2\mathbf{R}\cdot\mathbf{r} \f$ term of rms_iso_ob. The angular algebra is that of rms_iso_ob (each gradient is a rank-1
     * tensor \f$ C^1 \f$ times a radial operator \f$ D_+ = d/dx - l/x \f$ for \f$ l\to l+1 \f$ and \f$ D_- = d/dx + (l+1)/x \f$ for
     * \f$ l\to l-1 \f$ acting on the ket, in the correlated case on \f$ f(x) R_{nl}(x) \f$ with the expansion of the correlation
     * functions; the correlation operators act at the intermediate angular momentum k = j-1, j, j+1).
     * @param pc1 left pair coefficient
     * @param pc2 right pair coefficient (different T)
     * @param corr_bra a correlation operator acts on the bra (<pc1| l^dagger ...)
     * @param corr_ket a correlation operator acts on the ket (... l |pc2>)
     * @return [fm^-2] matrix element in units of \f$ \hbar^2/2m \f$, 0 for forbidden angular momentum couplings
     */
    double cross_me( const IsoPaircoef& pc1, const IsoPaircoef& pc2, bool corr_bra, bool corr_ket );
    /**
     * @brief Angular-spin factor of \f$ C^1_R \cdot C^1_r \f$ between two pair coefficients for intermediate relative angular momenta kA, kB
     * (identical to the angular part of the \f$ \mathbf{R}\cdot\mathbf{r} \f$ branch of rms_iso_ob)
     * @param pc1 left pair coefficient (quantum numbers j, m_j, L, M_L, S)
     * @param pc2 right pair coefficient
     * @param kA relative orbital angular momentum of the bra after the correlation operator
     * @param kB relative orbital angular momentum of the ket after the correlation operator
     * @return dimensionless angular factor
     */
    double cross_angular( const IsoPaircoef& pc1, const IsoPaircoef& pc2, int kA, int kB );
    /**
     * @brief Radial matrix element \f$ \langle N_A L_A | D | N_B L_B \rangle \f$ of the gradient between cm oscillator states
     * (dimensionless coordinate, \f$ |L_A-L_B|=1 \f$), including the HO normalisation factors
     * @param NA bra radial quantum number
     * @param LA bra orbital angular momentum
     * @param NB ket radial quantum number
     * @param LB ket orbital angular momentum
     * @return radial matrix element, 0 if |LA-LB| != 1
     */
    double cross_cm_radial( int NA, int LA, int NB, int LB ) const;

    /// recompute the tabulated expansion coefficients and exponents (after a change of nu or hard)
    void init_tables();

    /**
     * @brief Radial integral of one correlation function acting to the right, \f$\langle \phi_1 | T\, f \phi_2\rangle\f$,
     * summed over the expansion \f$ f(r) = \sum_\lambda a_\lambda r^\lambda e^{-b r^2} \f$ (kinenergy_ob, Eq. D.19-D.37 of the thesis)
     *
     * Contains the centre-of-mass kinetic energy term (cm kinetic energy times the overlap) and, for equal N, the relative
     * kinetic energy term. The correlation function, matrix element and sign are applied by the caller.
     * @param n1 relative n of the bra
     * @param l1 relative l of the bra
     * @param n2 relative n of the ket (carries the correlation function)
     * @param l2 relative l of the ket
     * @param equalN true if the cm radial quantum numbers of bra and ket are equal (the relative kinetic term only contributes then)
     * @param kin_cm [fm^-2] centre-of-mass kinetic energy matrix element between the cm states of bra and ket
     * @param powers array of 11 normalised expansion coefficients \f$ a_\lambda / \nu^{\lambda/2} \f$ of the correlation function
     * @param nlambda number of terms of the expansion to use
     * @param expo dimensionless exponent \f$ b/\nu \f$ of the correlation function
     * @return [fm^-2] sum including the HO normalisation factors
     */
    double one_sided_radial(int n1, int l1, int n2, int l2, bool equalN, double kin_cm, const double* powers, int nlambda, double expo) const;

    /// tabulated \f$ a_\lambda/\nu^{\lambda/2}\f$ of the central correlation function
    double central_pow_norm[11];
    /// tabulated \f$ a_\lambda/\nu^{\lambda/2}\f$ of the tensor correlation function
    double tensor_pow_norm[11];
    /// tabulated \f$ a_\lambda/\nu^{\lambda/2}\f$ of the spin-isospin correlation function
    double spinisospin_pow_norm[11];
    /// dimensionless exponent \f$ b_c/\nu \f$ of the central correlation function
    double exp_c;
    /// dimensionless exponent \f$ b_t/\nu \f$ of the tensor correlation function
    double exp_t;
    /// dimensionless exponent \f$ b_s/\nu \f$ of the spin-isospin correlation function
    double exp_s;
};

#endif // KINENERGY_ISO_OB_H
