#ifndef DENS_OB_INT_CF_H
#define DENS_OB_INT_CF_H
#include "flat_key_map.h"
#include "radial_memo.h"
#include "integration_params.h"
#include <deque>
#include "correlation_functions.h"

#include <gsl/gsl_integration.h>
#include <vector>
#include <map>

#include "speedy.h"


/**
 * \brief Containts the result of  \f$ \chi(P) = \int dr r^{i+2} j_l(\frac{rP}{\sqrt{\nu}}) 
 *  j_k(\frac{r p\sqrt{2}}{\sqrt{\nu}} )  f(\frac{r}{\sqrt{\nu}})  e^{\frac{-r^2}{2}} \f$.  Eq. (eq:chi) of the manual.
 *
 * where \f$P\f$ is cm momentum [fm^-1].
 *\f$ f\f$ is the correlation function and \f$p\f$ is a fixed parameter (e.g. the ONMD momentum in [fm^-1] ).
 * So a different density_ob_integrand_cf object is needed for every \f$p\f$.
 * Used by different operators.
 * See thesis appendix D3 - one nucleon momentum distribution for more
 * information about the integral
 */
class density_ob_integrand_cf
{
public:
    /**
     * \brief Constructor
     *
     * @param A mass number
     * @param p [fm^-1] ONMD momentum
     * @param f correlation function
     * @param pstep [fm^-1] step of the grid in P of the interpolating get_value( ..., double P )
     * @param nu [fm^-2] Nucleus HO parameter
     */
    density_ob_integrand_cf( int A, double p, double (*f)(double), double nu, double pstep = 0.10 );
    ~density_ob_integrand_cf();
    /**
     * @brief calculated chi(P) for certain parameter values at calculated grid points used for interpolation.
     * 
     * @param k index spherical Bessel function with the one-body momentum p
     * @param l index spherical Bessel function with com momentum (la or lb)
     * @param nA radial wave function HO quantum number n
     * @param lA radial wave function HO quantum number l
     * @param intp index of com momentum value (index*0.1 fm^-1)
     * @return double [fm^{3/2}] result of the chi integral
     */
    double get_value( int k, int l, int nA, int lA, int intp );
    /**
     * @brief calculated chi(P) for certain parameter values. Linear interpolation of values calculated at fixed steps of \f$ P \f$;
     * only used by the three-body part of density_rel (density_rel_integrand2).
     * 
     * @param k index spherical Bessel function with the one-body momentum p
     * @param l index spherical Bessel function with com momentum (la or lb)
     * @param nA radial wave function HO quantum number n
     * @param lA radial wave function HO quantum number l
     * @param P [fm^-1] com momentum value
     * @return double [fm^{3/2}] result of the chi integral
     */
    double get_value( int k, int l, int nA, int lA, double P );

    /**
     * @brief chi at the nodes of the rule for the integral over the c.m. momentum, P = X_m sqrt(nu) (cached).
     *
     * @param k index spherical Bessel function with the one-body momentum p
     * @param l index spherical Bessel function with com momentum (la or lb)
     * @param nA radial wave function HO quantum number n
     * @param lA radial wave function HO quantum number l
     * @return [fm^{3/2}] the chi integral at com_nodes() (reference valid for the lifetime of this object)
     */
    const std::vector<double>& get_com_values( int k, int l, int nA, int lA );
    /// @return [] nodes X_m = P_m/sqrt(nu) of the rule com_rule()
    const std::vector<double>& com_nodes() const { return com_x; }
    /// @return [] weights belonging to com_nodes()
    const std::vector<double>& com_weights() const { return com_w; }
    /// @return the rule integration::com_fixed at the time this object was made
    const integration::FixedGL& com_rule() const { return com; }
    /**
     * @brief chi(P) at any P, computed directly (no interpolation, the result is not cached); for the adaptive reference integrals.
     *
     * @param k index spherical Bessel function with the one-body momentum p
     * @param l index spherical Bessel function with com momentum (la or lb)
     * @param nA radial wave function HO quantum number n
     * @param lA radial wave function HO quantum number l
     * @param P [fm^-1] com momentum
     * @return [fm^{3/2}] the chi integral
     */
    double evaluate( int k, int l, int nA, int lA, double P );
    /**
     * @brief Memo of the radial integrals that were computed from this object's com values at the current r (see wigner_iso_ob_integrand3::get).
     *
     * The table is emptied when r or nu differ from the previous call, so the values of one r are shared by all the
     * integrals and integrand objects that use this correlation-function object. Not thread safe (like the object itself).
     * @param r_dimless [] r sqrt(nu)
     * @param nu [fm^-2] HO parameter
     * @return the table
     */
    lca::RadialMemo& radial_memo( double r_dimless, double nu ) {
        if( !memo_valid || r_dimless != memo_r || nu != memo_nu ) {
            memo.reset();
            memo_r= r_dimless; memo_nu= nu; memo_valid= true;
        }
        return memo;
    }
    /**
     * @brief Reference version of calculate(): adaptive GSL qag (the former implementation), slow.
     *
     * @param k index spherical Bessel function with the one-body momentum p
     * @param l index spherical Bessel function with com momentum (la or lb)
     * @param i power of r^i in the integral
     * @param P [fm^-1] com momentum
     * @return [] dimensionless integral, same quantity as calculate()
     */
    double calculate_adaptive( int k, int l, uint i, double P );
    /**
     * @brief Fixed-rule version (integration::cf_fixed): several powers at once.
     *
     * The table of j_l(r P/sqrt(nu)) is computed once and shared by all powers.
     * @param k index spherical Bessel function with the one-body momentum p
     * @param l index spherical Bessel function with com momentum (la or lb)
     * @param powers powers i of r^i in the integral
     * @param P [fm^-1] com momentum
     * @return [] dimensionless integrals, one per power
     */
    std::vector<double> calculate_powers( int k, int l, const std::vector<uint>& powers, double P );



private:
    /// Mass number
    int A;
    /// [fm^-1] stepsize for parameter P
    double pstep;
    /// [fm^-1] fixed parameter p, e.g. the ONMD momentum
    double p;
    /// [fm^-1] maximum value for parameter P
    double pmax;
    /// grid size needed to accomodate value of pmax
    int max;
    /// [fm^-2] HO parameter
    double nu;
    /// [fm^{-3/2}] HO parameter nu^0.75
    double nu75;
    /**
     * @brief correlation function
     * 
     * \param r [fm] distance
     * \return [] value of the correlation function at r
     */
    double(*f)(double r);

    /** containers that tracks if a integral is already calculated.
     *
     *  The key field contains the two bessel function orders: stored as 100k+l
     *
     *  The value field contains a two dimensional array (vector)
     *  powers of \f$ r \f$ along the first dimension (index)
     *  values for \f$ P \f$ along the second dimension (index) */
    std::map < int, std::vector < std::vector< bool> > > mapbools;
    /** container of the calculated (and not yet calculated) integrals.
     *
     *  The key field contains the two bessel function orders: stored as 100k+l
     *
     *  The value field contains a two dimensional  array (vector)
     *  powers of \f$ r \f$ along the first dimension (index)
     *  values for \f$ P \f$ along the second dimension (index) */
    std::map < int, std::vector < std::vector< double> > > mapintegrals;

    /// Integration workspace
    gsl_integration_workspace* w;
    /// Quadrature nodes r_n (dimensionless) of the fixed rule
    std::vector<double> nodes;
    /// Quadrature weights of the fixed rule
    std::vector<double> weights;
    lca::RadialMemo memo; ///< see radial_memo()
    bool memo_valid = false; ///< memo has been set up for (memo_r, memo_nu)
    double memo_r = 0., memo_nu = 0.; ///< arguments the memo is valid for
    integration::FixedGL com;   ///< rule of the integral over the com momentum
    std::vector<double> com_x;  ///< [] nodes of com
    std::vector<double> com_w;  ///< [] weights of com
    /// key 100k+l, then the power i: integrals of calculate_powers() at com_nodes(), empty = not computed yet
    std::map< int, std::vector< std::vector<double> > > com_integrals;
    /// cached tables of get_com_values(), key (k, l, nA, lA) packed
    lca::FlatKeyMap<size_t> com_index; ///< key (k, l, nA, lA) packed -> index into com_store
    std::deque< std::vector<double> > com_store; ///< the tables (a deque: references stay valid when more are added)
    /// per k and power i: w_n r_n^(i+2) f exp(-r_n^2/2) j_k(p r_n ...) (the base times r_n^i)
    std::map< int, std::vector< std::vector<double> > > base_pow;
    /// per order k and power: number of leading nodes that matter in calculate_powers (the tail of base_pow is below integration::cf_tail_cut of its maximum)
    std::map< int, std::vector<size_t> > base_cut;

    /**
     * @brief The integrand \f$ r^{i+2} j_l(\frac{rP}{\sqrt{\nu}})  j_k(\frac{r p\sqrt{2}}{\sqrt{\nu}} )  f(\frac{r}{\sqrt{\nu}})  e^{\frac{-r^2}{2}} \f$
     * 
     * @param r [] distance, dimensionless!!!!
     * @param params pointer to a struct of the form density_ob_integrand::params_doic that has all the parameters needed to compute the integral
     * @return [] double integrand value at distance r, dimensionless part [HO normalisation factor + dimensionfactor w nu taken out]
     */
    static double integrand( double r, void* params );
    /**
     * @struct params_doic
     * \brief integrand(double r, void* params) parameters @see integrand( double r, void* params ).
     */
    struct params_doic {
        int k; /**< This is the order of the bessel function with the ob momentum */
        int l; /**< This is the order of the bessel function with the c.m. momentum */
        uint i;/**< This is the power in \f$ r^i \f$ in the integral */
        double sqrtnu;/**< [fm^-1] sqrt of HO-potential parameter */
        double P; /**< [fm] Center of mass momentum */
        double p; /**< [fm] One-body momentum */
        double(*f)(double); /**< [] Correlation function */
    };
};
#endif //DENS_OB_INT_CF_H

