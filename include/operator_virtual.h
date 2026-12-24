#ifndef OPERATOR_V_H
#define OPERATOR_V_H
#include "nucleus.h"
#include "options.h"
#include "tensor_me.h"
#include "wavefunctionp.h"
#include <algorithm>



/**
 * \brief Virtual parent class for two-body operators
 *
 * Contains the virtual functions needed to calculate the EV of
 * two-body operators
 * @see operator_virtual_iso_ob Similar class for one-body operators
 *
 * @tparam Params type of the parameter that the sums hand to the matrix elements (selection of pair states, integrand tables, ...).
 *   The sums are compiled in the .cpp file: a new type needs an explicit instantiation there.
 */
template <class Params>
class operator_virtual
{
public:
    /**
     * \brief  Constructor
     *
     * @param nucleus has all the pairs or paircoefs to compute matrix elements
     * @param s central correlation function, correlations switched on, a and b of the HO parameter
     * @param norm the renormalization factor needed to renormalize .
     */
    operator_virtual( Nucleus* nucleus, const options::Settings& s, double norm );
    /**
     * \brief destructor
     */
    virtual ~operator_virtual();



    /**
     * \brief Gives the two-body operator EV of the mean field part
     *
     * @param params parameter specific to child class
     */
    double sum_me( const Params& params );
    /**
     * \brief Gives the two-body operator EV of the two-body part, using sum over pairs
     *
     * @param params parameter specific to child class.
     * @see sum_me_corr_coefs Similar function but uses sum over coefpairs.
     */
    double sum_me_corr( const Params& params );
    /**
     * \brief Gives the two-body operator EV of the two-body part, using sum over pairs
     *
     * @param params parameter specific to child class
     * @see sum_me_corr Similar function but uses sum over pairs
     */
    double sum_me_corr_coefs( const Params& params );
    /**
     * \brief Gives the two-body operator EV of the three-body part, using sum over pairs
     *
     * @param params parameter specific to child class.
     * @see sum_me_3b_corr_coefs Similar function but uses sum over coefpairs.
     */
    double sum_me_3b_corr( const Params& params );
    /**
     * \brief Gives the two-body operator EV of the thee-body part, using sum over pairs
     *
     * @param params parameter specific to child class
     * @see sum_me_3b_corr Similar function but uses sum over pairs
     */
    double sum_me_3b_corr_coefs( const Params& params );

    /********************************************************************
     * THE FOLLOWING FUNCTIONS ARE VIRTUAL FUNCTIONS WHICH ARE CALLED BY
     * THE ABOVE SUM FUNCTIONS.
     *********************************************************************/

    /**
     * \brief Calculates the mf EV of a particle pair
     *
     * Called by the sum_me_* function
     * @param pair The considered pair
     * @param params Parameter specific to the child class
     */
    virtual double get_me( Pair* pair, const Params& params) =0;
    /**
     * \brief Calculates the correlated EV of a particle pair
     * correlation operator working to the left.
     *
     * e.g. \f$\left< \alpha_1 \alpha_2 \right| \hat{l}^\dagger (1,2)
     * \widehat{\Omega}(1,2)  \left| \alpha_1 \alpha_2 \right>\f$.
     * Function is used by the corresponding sum_me_* function.
     *
     * @param pair The considered pair
     * @param params Parameter specific to the child class
     */
    virtual double get_me_corr_left( Pair* pair, const Params& params ) =0;
    /**
     * \brief Calculates the correlated EV of a particle pair
     * correlation operator working to the right
     *
     * e.g. \f$\left< \alpha_1 \alpha_2 \right|
     * \widehat{\Omega}(1,2) \hat{l}(1,2) \left| \alpha_1 \alpha_2 \right>\f$.
     * Function is used by the corresponding sum_me_* function.
     *
     * @param pair The considered pair
     * @param params Parameter specific to the child class
     */
    virtual double get_me_corr_right( Pair* pair, const Params& params ) =0;
    /**
     * \brief Calculates the correlated EV of a particle pair
     * correlation operator working to the left and right.
     *
     * e.g. \f$\left< \alpha_1 \alpha_2 \right| \hat{l}^\dagger (1,2)
     * \widehat{\Omega}(1,2) \hat{l}(1,2) \left| \alpha_1 \alpha_2 \right>\f$.
     * Function is used by the corresponding sum_me_* function.
     *
     * @param pair The considered pair
     * @param params Parameter specific to the child class
     */
    virtual double get_me_corr_both( Pair* pair, const Params& params ) =0;
    /**
     * \brief Calculates the correlated 3-body EV of a nucleon triplet
     * with correlation operator acting to the left
     *
     * This function is adapted to also include the equivalent function with
     * correlation operator acting to the right.
     */
    virtual double get_me_3b_corr_left( Triplet* triplet, const Params& params )= 0;
//        virtual double get_me_3b_corr_right( Triplet* triplet, const Params& params )= 0;
    /**
     * \brief Calculates the correlated 3-body EV of a nucleon triplet
     * with correlation operator acting to the left and right
     *
     */
    virtual double get_me_3b_corr_both( Triplet* triplet, const Params& params )= 0;



    virtual double get_me_corr_left( Paircoef* pc1, Paircoef* pc2, const Params& params, double val= 1) =0;
    /**
     * \brief Calculates the correlated 2-body EV of a paircoefs combination
     * with a correlation operator working to the right.
     *
     * e.g. \f$\left< A \right|
     * \widehat{\Omega}(1,2)  \hat{l}(1,2)\left| B \right>\f$.
     * Function is used by the corresponding sum_me_* function.
     *
     * @param pc1 The left paircoef
     * @param pc2 The right paircoef
     * @param params Parameter specific to the child class
     * @param val The strength of the paircoef combination pc1 - pc2
     */
    virtual double get_me_corr_right( Paircoef* pc1, Paircoef* pc2, const Params& params, double val= 1) =0;
    /**
     * \brief Calculates the correlated 2-body EV of a paircoefs combination
     * with a correlation operator working to the left and right
     *
     * e.g. \f$\left< A \right| \hat{l}^\dagger(1,2)
     * \widehat{\Omega}(1,2)  \hat{l}(1,2)\left| B \right>\f$.
     * Function is used by the corresponding sum_me_* function.
     *
     * @param pc1 The left paircoef
     * @param pc2 The right paircoef
     * @param params Parameter specific to the child class
     * @param val The strength of the paircoef combination pc1 - pc2
     */
    virtual double get_me_corr_both( Paircoef* pc1, Paircoef* pc2, const Params& params, double val= 1) =0;
    /**
     * \brief Calculates the correlated 3-body EV of a tripletcoef
     * combination with correlation operator acting to the left
     *
     * This function is adapted to also include the equivalent function with
     * correlation operator acting to the right.
     *
     * @param tc1 The left tripletcoefs
     * @param tc2 The right tripletcoefs
     * @param params Parameter specific to the child class
     * @param val The strength of the paircoef combination pc1 - pc2
     */
    virtual double get_me_3b_corr_left( Tripletcoef* tc1, Tripletcoef* tc2, const Params& params, double val= 1) =0;
    /**
     * \brief Calculates the correlated 3-body EV of a tripletcoef
     * combination with correlation operator acting to the left and right
     *
     * This function is adapted to also include the equivalent function with
     * correlation operator acting to the right.
     *
     * @param tc1 The left tripletcoefs
     * @param tc2 The right tripletcoefs
     * @param params Parameter specific to the child class
     * @param val The strength of the paircoef combination pc1 - pc2
     */
    virtual double get_me_3b_corr_both( Tripletcoef* tc1, Tripletcoef* tc2, const Params& params, double val= 1) =0;




protected:
    /// The considere nucleus
    Nucleus* nucleus;
    options::Settings settings; ///< settings of the constructor (the correlation switches in use are the members below)
    options::Central central_type; ///< central correlation function (hard core or VMC)
    ///Indicates if central correlations are used
    bool central;
    ///Indicates if tensor correlations are used
    bool tensor;
    ///Indicates if spin-isospin correlations are used
    bool spinisospin;
    /// Normalization factor
    double norm;

    /// Nucleus mass number
    int A;
    /// Nucleus HO parameter
    double nu;

    /// The three correlation operators
    enum Correlation { CENTRAL, TENSOR, SPINISOSPIN, CORRELATIONS };

    /**
     * @brief Matrix element of a correlation operator between partial waves, without the radial function.
     *
     * @param c which operator
     * @param lp orbital momentum after the operator
     * @param l orbital momentum before the operator
     * @param S spin of the pair
     * @param j total angular momentum of the relative motion
     * @param T isospin of the pair
     * @return [] the matrix element, 0 if the operator is switched off
     */
    double correlation_me( int c, int lp, int l, int S, int j, int T ) const
    {
        switch( c ) {
        case CENTRAL:
            return central && lp == l;
        case TENSOR: {
            double me= 0.;
            if( tensor ) lca::tensor_me( lp, l, S, j, T, me );
            return me;
        }
        default:
            return spinisospin && lp == l ? ( 4*S-3 )*( 4*T-3 ) : 0.;
        }
    }

    /**
     * @brief Relative wave function in momentum space after the correlation operator (all operators that are switched on), partial wave lp.
     *
     * @param wf wave functions per correlation function
     * @param state relative state (n, l, S, j, T) before the operator
     * @param lp orbital momentum after the operator
     * @param p [fm^-1] momentum
     * @return [fm^{3/2}] the wave function
     */
    template <class State> double correlated_wave( const WavefunctionP& wf, const State& state, int lp, double p ) const
    {
        const MapWavefunctionP* const radial[CORRELATIONS]= { &wf.central, &wf.tensor, &wf.spinisospin };
        double sum= 0.;
        for( int c= 0; c < CORRELATIONS; c++ ) {
            const double me= correlation_me( c, lp, state.getl(), state.getS(), state.getj(), state.getT() );
            if( me != 0. ) sum+= me*radial[c]->get( state.getn(), state.getl(), lp, p );
        }
        return sum;
    }

    /// Sum over the partial waves of the product of two correlated wave functions with the same S, j, T: correlation operators on both sides
    template <class State> double correlated_product( const WavefunctionP& wf, const State& a, const State& b, double p ) const
    {
        double sum= 0.;
        for( int lp= std::max( 0, a.getj()-1 ); lp <= a.getj()+1; lp++ ) {
            const double wave= correlated_wave( wf, a, lp, p );
            if( wave != 0. ) sum+= wave*correlated_wave( wf, b, lp, p );
        }
        return sum;
    }

};


#endif // OPERATOR_V_H
