#ifndef DENS_ISO_OB_INT3_H
#define DENS_ISO_OB_INT3_H

#include "density_ob_integrand_cf.h"
#include <map>
#include <string>
#include <vector>
#include <mutex>
#include <atomic>
#include "isomatrixelement.h"
#include "flat_key_map.h"
#include "sharded_key_map.h"

/**
 * \brief Collection of integrals used for the calculations in density_iso_ob3.
 *
 * Class that calculates integral over cm momentum P_12 or P for density_iso_ob3 using
 * the density_ob_integrand_cf objects which contains 1D integrals
 * over the correlation functions.
 * The density_ob_integrand_cf are functions of one-nucleon momentum k and cm momentum P.
 * k [fm^-1] is the argument of the density_ob momentum: n1(k).
 * A different object of density_iso_ob_integrand3 is needed for every correlation function combination
 * e.g. central-central, central-tensor, nothing-central, ...
 * See the manual, section "C.M. momentum integral" (ssec:cm_mom_integral)
 */
class density_iso_ob_integrand3
{
public:
    /**
     * \brief Constructor.
     *
     * @param nu [fm^-2] Nucleus HO parameter
     */
    density_iso_ob_integrand3( double nu );
    ~density_iso_ob_integrand3();

    /**
     * \brief Add an new integral or extra strength to existing integral.  
     * 
     * Integrals itself are not calculated yet, happens later.  
     * Method is called in all the density_iso_ob3::get_me_xxx methods.
     * Thread safe: the integrals live in one sharded container (`lca::ShardedKeyMap`, a mutex per shard), moved into the final map by the
     * first get(). Do not call add() concurrently with get().
     *
     * @param nA parameter of the integral, n in the master formula
     * @param lA parameter of the integral, l (not lp: the l of R_nl) in the master formula
     * @param NA parameter of the integral, N in the master formula
     * @param LA parameter of the integral, L in the master formula
     * @param nB parameter of the integral, n' in the master formula
     * @param lB parameter of the integral, l' (not l'q) in the master formula
     * @param NB parameter of the integral, N' in the master formula
     * @param LB parameter of the integral, L' in the master formula
     * @param lb parameter of the integral, k' in the master formula
     * @param la parameter of the integral, k in the master formula
     * @param k parameter of the integral, l1 in the master formula
     * @param val [] strength (or prefactor) of the integral, all the prefactors before the integral in the master formula, dimensionless
     */
    void add( int nA, int lA, int NA, int LA, int nB, int lB, int NB, int LB, int lb, int la, int k, const IsoMatrixElement& val );

    /**
     * \brief Calculate all the integrals.
     *
     * The density_ob_integrand_cf depends on momentum k and a correlation function.
     * Another instance of density_ob_integrand_cf is needed for every k.
     * Advantage is that every density_ob_integrand_cf can be reused for different
     * correlation function combinations.
     * Remember: the density_ob_integrand_cf are functions of one-nucleon
     * momentum k [fm^-1] and cm momentum P.
     * \param doicA object of density_ob_integrand_cf for A (bra)
     * \param doicB object of density_ob_integrand_cf for B (ket)
     * \return [fm^3] double sum of all the integrals
     */
    IsoMatrixElement get( density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB );

    /**
     * @brief Reference version of one radial integral over P (adaptive GSL qag, slow): see calculate().
     * 
     * @param nA parameter of the integral, n in the master formula
     * @param lA parameter of the integral, l (not lp: the l of R_nl) in the master formula
     * @param la parameter of the integral, k in the master formula
     * @param nB parameter of the integral, n' in the master formula
     * @param lB parameter of the integral, l' (not l'q) in the master formula
     * @param lb parameter of the integral, k' in the master formula
     * @param k parameter of the integral, l1 in the master formula
     * @param index power of com momentum P (Laguerre polynomials were expanded!): L+L'+2i+2j
     * @param doicA object that holds value of a chi integral Eq. (eq:chi) of the manual (left correlation operator)
     * @param doicB object that holds value of a chi integral Eq. (eq:chi) of the manual (right correlation operator)
     * @return [fm^3] double result of the CM integral with power index of P
     */
    double calculate_adaptive( int nA, int lA, int la, int nB, int lB, int lb, int k, uint index , density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB );
    /**
     * @brief Same integral as calculate_adaptive(), with a Gauss-Legendre rule per cell of the P grid (integration::obmd_fixed).
     *
     * Both chi(P) are linear in a cell, so the integral is a quadratic form in the grid values of the two chi tables
     * (density_ob_integrand_cf::get_grid()) whose coefficients only depend on the power (cached per thread).
     * Parameters as in calculate_adaptive().
     */
    double calculate( int nA, int lA, int la, int nB, int lB, int lb, int k, uint index , density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB );

    /**
     * @brief Copy of the accumulated strengths (to compare tables, used by the tests).
     * @return key (nA, lA, la, nB, lB, lb, k packed in 6 bits each, k lowest) -> strength per power of P
     */
    std::map< unsigned long long, std::vector<IsoMatrixElement> > strengths();

private:
    /// Mass number
    //int A;
    /// HO parameter
    double nu;


    /**
     * @brief The integrand of the integral over cm momentum P.
     * 
     * @param x [] dimensionless integration variable x=P/sqrt(nu), with P com momentum
     * @param params has to be of density_iso_ob_integrand3::params_int2 type, contains all the parameters needed to compute integral
     * @return //[fm^{3}] double 
     */
    static double integrand( double X, void* params );

    /**
     * @struct params_int2
     * \brief 
     */
    /**
     * @brief Parameters for the integral in calculate(), passed to the void* argument of density_iso_ob_integrand3::integrand
     * 
     */
    struct params_int2 {
        int nA; ///< parameter of the integral, n in the master formula
        int lA; ///< parameter of the integral, l (not lp: the l of R_nl) in the master formula
        int la; ///< parameter of the integral, k in the master formula
        int nB; ///< parameter of the integral, n' in the master formula
        int lB; ///< parameter of the integral, l' (not l'q) in the master formula
        int lb; ///< parameter of the integral, k' in the master formula
        int k; ///< parameter of the integral, l1 in the master formula
        uint index; ///< power of com momentum P (Laguerre polynomials were expanded!)
        double sqrtnu; ///< Sqrt of HO parameter
        density_ob_integrand_cf* doicA; ///< object that holds value of a chi integral Eq. (eq:chi) of the manual (left correlation operator)
        density_ob_integrand_cf* doicB; ///< object that holds value of a chi integral Eq. (eq:chi) of the manual (right correlation operator)
    };

    /**
     * @struct doi3_struct
     * \brief Structure which contains all information of an integral.
     */
    struct doi3_struct {
        int nA; ///< parameter of the integral, n in the master formula
        int lA; ///< parameter of the integral, l (not lp: the l of R_nl) in the master formula
        int la; ///< parameter of the integral, k in the master formula
        int nB; ///< parameter of the integral, n' in the master formula
        int lB; ///< parameter of the integral, l' (not l'q) in the master formula
        int lb; ///< parameter of the integral, k' in the master formula
        int k; ///< parameter of the integral, l1 in the master formula
        std::vector< IsoMatrixElement > pow_values; ///< integral values for different powers of P/sqrt(nu)
    };
    /// Key of an integral: nA, lA, la, nB, lB, lb, k (each < 64) packed in 6 bits each
    typedef unsigned long long Key;
    /// Containers of the integrals
    typedef lca::FlatKeyMap< doi3_struct > IntegralMap;

    /// Move the shards into mapintegrals (idempotent, thread safe)
    void merge();

    ///Map containing the com integrals (merged result), key packed from nA.lA.la.nB.lB.lb.k
    IntegralMap mapintegrals;
    /// The integrals that add() accumulates into (one container for all threads, a mutex per shard); emptied by merge()
    lca::ShardedKeyMap< doi3_struct > shards;
    /// false while the shards hold data not yet merged
    std::atomic<bool> merged;
    /// protects merge()
    std::mutex merge_mutex;

};


#endif // DENS_ISO_OB_INT3_H

