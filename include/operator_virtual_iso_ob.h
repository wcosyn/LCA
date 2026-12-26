#ifndef OPERATOR_OB_ISO_V_H
#define OPERATOR_OB_ISO_V_H
#include "nucleus_iso.h"
#include "isomatrixelement.h"
#include "options.h"
#include <gsl/gsl_vector.h>

/**
 * \brief Virtual parent class for one-body operators that does all possible isospin combinations of interest in one go
 *
 * Contains the virtual functions needed to calculate the EV of
 * one-body operators
 * @see operator_virtual Similar class for two-body operators
 * @see operator_virtual Similar class for two-body operators
 *
 * @tparam Params type of the parameter that the sums hand to the matrix elements (selection of pair states, integrand tables, ...).
 *   The sums are compiled in the .cpp file: a new type needs an explicit instantiation there.
 */
template <class Params>
class operator_virtual_iso_ob
{
public:
    /**
     * \brief Constructor
     * \param nucleus nucleus the operator is evaluated for
     * \param norm normalisation (pair counts) of the isospin channels
     * \param s the settings: a, b (nu), type of the central correlation, correlations switched on
     */
    operator_virtual_iso_ob( NucleusIso* nucleus, const IsoMatrixElement &norm, const options::Settings& s );

    /** \brief Virtual destructor: the operators are used and deleted through base class pointers */
    virtual ~operator_virtual_iso_ob() {}

    /**
     * \brief Gives the two-body operator EV of the mean field part, using sum over coupled states in NucleusIso::isopaircoefs map
     *
     * @param params parameter specific to child class.
     * @return IsoMatrixElement holds nn,pp,np(p),np(n) results
     */
    IsoMatrixElement sum_me_coefs( const Params& params );
    /**
     * \brief Gives the two-body operator EV of the two-body part, using sum over over coupled states in NucleusIso::isopaircoefs map
     *
     *  In general, for the two-body part the sum over paircoefs is faster
     *  than the sum over pairs
     * @param params parameter specific to child class
     * @return IsoMatrixElement holds nn,pp,np(p),np(n) results
     */
    IsoMatrixElement sum_me_corr( const Params& params );

    /**
     * \brief As sum_me_coefs(), always with one matrix element per pair of linked states (reference for the sum over the projected links)
     * @param params parameter specific to child class
     * @return IsoMatrixElement holds nn,pp,np(p),np(n) results
     */
    IsoMatrixElement sum_me_coefs_direct( const Params& params );
    /**
     * \brief As sum_me_corr(), always with one matrix element per pair of linked states (reference for the sum over the projected links)
     * @param params parameter specific to child class
     * @return IsoMatrixElement holds nn,pp,np(p),np(n) results
     */
    IsoMatrixElement sum_me_corr_direct( const Params& params );


    /*
     * THE FOLLOWING FUNCTIONS ARE VIRTUAL FUNCTIONS WHICH ARE CALLED BY
     * THE ABOVE SUM FUNCTIONS.
     */

    /**
     * \brief Calculates the mean-field; EV of a paircoefs combination (not necessarily diagonal!!), 
     * does not care about isospin MT, that is taken care of higher up.
     *
     * Called by the sum_me_* function, where also all the isospin specific stuff happens
     * @param pcA The left paircoef
     * @param pcB The right paircoef
     * @param params Parameter specific to the child class
     * @param link Isolinkstrength object that contains the link strength between the two paircoefs split according to originating pairs (pp,nn,np)
     * @return value of the matrix element, dimension depends on operator.
     */
    virtual double get_me( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& link) =0;
    /**
     * \brief Calculates the correlated EV of a paircoefs combination (not necessarily diagonal!!)
     * with correlation operator working to the left.
     *
     * e.g. \f$\left< A \right| \hat{l}^\dagger (1,2)
     * \left(\widehat{\Omega}(1)+ \widehat{\Omega}(2)\right)  \left| B \right>\f$.
     * Function is used by the corresponding sum_me_* function, where also all the isospin specific stuff happens
     *
     * @param pcA The left paircoef
     * @param pcB The right paircoef
     * @param params Parameter specific to the child class
     * @param link Isolinkstrength object that contains the link strength between the two paircoefs split according to originating pairs (pp,nn,np)
     * @return value of the matrix element, dimension depends on operator.
     */
    virtual double get_me_corr_left( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& link) =0;
    /**
     * \brief Calculates the correlated EV of a paircoefs combination
     * with a correlation operator working to the left and a correlation
     * operator working to the right
     *
     * e.g. \f$\left< A \right| \hat{l}^\dagger (1,2)
     * \left(\widehat{\Omega}(1)+ \widehat{\Omega}(2)\right)  \hat{l}(1,2)\left| B \right>\f$.
     * Function is used by the corresponding sum_me_* function, where also all the isospin specific stuff happens
     *
     * @param pcA The left paircoef
     * @param pcB The right paircoef
     * @param params Parameter specific to the child class
     * @param link Isolinkstrength object that contains the link strength between the two paircoefs split according to originating pairs (pp,nn,np)
     * @return value of the matrix element, dimension depends on operator.
     */
    virtual double get_me_corr_both( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& link) =0;
    /**
     * \brief Calculates the correlated EV of a paircoefs combination
     * with a correlation operator working to the right.
     *
     * e.g. \f$\left< A \right|
     * \left(\widehat{\Omega}(1)+ \widehat{\Omega}(2)\right)  \hat{l}(1,2)\left| B \right>\f$.
     * Function is used by the corresponding sum_me_* function, where also all the isospin specific stuff happens
     *
     * @param pcA The left paircoef
     * @param pcB The right paircoef
     * @param params Parameter specific to the child class
     * @param link Isolinkstrength object that contains the link strength between the two paircoefs split according to originating pairs (pp,nn,np)
     * @return value of the matrix element, dimension depends on operator.
     */
    virtual double get_me_corr_right( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& link) =0;

 


protected:

    /**
     * \brief Tells if sum_me_coefs() and sum_me_corr() may do the sums over the projections of the pair states first (lca::ProjectedLinks).
     *
     * Only for operators that return the matrix element (and do not store anything in params, nor use the link strength) and are, for equal T, the
     * unit operator in j, m_j, L, M_L and, for different T, zero or a scalar product of a relative and a c.m. vector (R.r, P.p).
     * @return false unless overridden
     */
    virtual bool projects_on_J() const { return false; }
    /**
     * @brief The c.m. part of a scalar operator with projects_on_J(), for equal T.
     *
     * The matrix elements between states with the relative parts a, b and the c.m. parts N L, N' L are X(a,b) delta_NN' + Y(a,b) centre_scalar(N, N', L).
     * sum_projected() finds X and Y from two matrix elements and does not calculate the relative integrals again for every N, N', L.
     * @param NA c.m. quantum number of the bra
     * @param NB c.m. quantum number of the ket
     * @param L c.m. orbital momentum of both
     * @return the c.m. matrix element, 0 if the operator does not act on the c.m. (then Y is not used); any constant factor
     */
    virtual double centre_scalar( int /*NA*/, int /*NB*/, int /*L*/ ) const { return 0.; }
    /**
     * @brief The radial c.m. matrix element of an operator T^1(rel).T^1(cm) between T = 0 and 1, see projects_on_J(). The angular part of T^1(cm) is the one of the unit
     * vector, lca::VectorCoupling::unit_vector(); the matrix elements between the same relative states are proportional to the product of both.
     * @param NA c.m. quantum number of the bra
     * @param LA c.m. orbital momentum of the bra
     * @param NB c.m. quantum number of the ket
     * @param LB c.m. orbital momentum of the ket
     * @return the c.m. matrix element, not zero for NA = NB = 0 and |LA-LB| = 1; any constant factor that does not depend on LA, LB
     */
    virtual double centre_vector( int /*NA*/, int /*LA*/, int /*NB*/, int /*LB*/ ) const { return 0.; }

    /**
     * @brief The mean-field value of the operator for one nucleon, in the units of get_me() (which has the operator of both nucleons of a pair).
     *
     * sum_me_coefs() uses it instead of the links if NucleusIso::mean_field_from_functions().
     * @param c radial function, expanded in oscillator functions with the parameter nu
     * @param l orbital angular momentum
     * @param[out] value the expectation value
     * @return false if the operator does not have it
     */
    virtual bool one_nucleon( const lca::MeanField::Expansion& /*c*/, int /*l*/, double& /*value*/ ) const { return false; }

    /// The considered nucleus, contains all the information on pairs and coupled states + linkstrengths
    NucleusIso* nucleus;

    options::Central central_type; ///< central correlation function (hard core or VMC)

    /// Indicates if central correlation in used
    bool bcentral;
    /// Indicates if tensor correlation in used
    bool tensor;
    /// Indicates if spin-isospin correlation in used
    bool spinisospin;
    /// Normalization factor
    IsoMatrixElement norm;

    /// Nucleus mass number
    int A;
    /// [fm^-2] Nucleus HO parameter
    double nu;

    /**
     * @brief Central correlation operator matrix element, relative angular-spin-isospin part
     * 
     * @param lp relative OAM initial state
     * @param l relative OAM final state
     * @param[out] result value of the relative angular-spin-isospin part of the matrix element, basically 1 if lp==l, 0 otherwise
     * @return int returns 0 if matrix element is zero, 1 otherwise
     */
    int get_central_me( int lp, int l, double& result );
    /**
     * @brief tensor correlation operator matrix element, relative angular-spin-isospin part
     * 
     * @param lp relative OAM initial state
     * @param l relative OAM final state
     * @param S total spin (diagonal), has to equal 1
     * @param J total angular momentum (l+S) [diagonal]
     * @param T total isospin (diagonal)
     * @param[out] result value of the relative angular-spin-isospin part of the matrix element, 
     *  see Table D.1 PhD Vanhalst for spin-rel angular part, isospin part is 4*T-3
     * @return int returns 0 if matrix element is zero, 1 otherwise
     */
    int get_tensor_me( int lp, int l, int S, int J, int T, double& result );
    /**
     * @brief Central correlation operator matrix element, relative angular-spin-isospin part
     * 
     * @param lp relative OAM initial state
     * @param l relative OAM final state
     * @param S total spin (diagonal), not used here
     * @param T total isospin (diagonal), not used here
     * @param[out] result value of the relative-angular+spin+isospin part of the matrix element, (4T-3)*(4S-3)
     * @return int returns 0 if matrix element is zero, 1 otherwise
     */
    int get_spinisospin_me( int lp, int l, int S, int T, double& result );

    /**
     * \brief Mean-field value of the pp (nn) channel of a nucleus with one proton (neutron), which has no such pairs.
     * \return 0; the norm returns 1 as a placeholder, because the other operators are divided by it
     */
    virtual double channel_without_pairs() const { return 0.; }

private:
    /// <pcA|O|pcB>: the mean-field matrix element, or (corr) the sum of the three correlated ones
    double get_me_part( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& link, bool corr );
    /// sum over all linked pair states, not normalised
    IsoMatrixElement sum_direct( const Params& params, bool corr );
    /// the same sum with one matrix element per pair of states without projections, see projects_on_J()
    IsoMatrixElement sum_projected( const Params& params, bool corr );
    /// division by the norm (and A-1 for the mean field); channels without pairs: channel_without_pairs()
    IsoMatrixElement normalised( const IsoMatrixElement& sum, bool corr ) const;
};


#endif // OPERATOR_OB_ISO_V_H
