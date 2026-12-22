#ifndef WIGNER_ISO_OB_INT3_H
#define WIGNER_ISO_OB_INT3_H

#include "flat_key_map.h"
#include "sharded_key_map.h"
#include "wavefunctionp.h"
#include "density_ob_integrand_cf.h"
#include <cstdint>
#include <map>
#include <string>
#include <vector>
#include <mutex>
#include <atomic>
#include "isomatrixelement.h"

/**
 * \brief Collection of integrals used for the calculations in wigner_iso_ob3.
 *
 * Class that calculates integral over cm momentum P_12 and P'_12 for wigner_iso_ob3 using
 * the density_ob_integrand_cf objects which contains 1D integrals
 * over the correlation functions.
 * The density_ob_integrand_cf are functions of one-nucleon momentum k and cm momentum P.
 * k [fm^-1] is the argument of the density_ob momentum: n1(k).
 * A different object of density_ob_integrand3 is needed for every correlation function combination
 * e.g. central-central, central-tensor, nothing-central, ...
 * See Sec.
 */
class wigner_iso_ob_integrand3
{
public:
    /**
     * \brief Constructor.
     *
     * @param A mass number needed for HO wave function parametrization
     * @param nu [fm^-2] Nucleus HO parameter
     */
    wigner_iso_ob_integrand3( const int A, double nu );
    ~wigner_iso_ob_integrand3();

    /**
     * \brief Add an new integral or extra strength to existing integral.  
     * 
     * Integrals itself are not calculated yet, happens later.  
     * Method is called in all the wigner_iso_ob3::get_me_xxx methods.
     * Thread safe: the integrals live in one sharded container (`lca::ShardedKeyMap`, a mutex per shard), moved into the final map by the first get().
     * Do not call add() concurrently with get().
     * @param nA parameter of the integral, n in master formula (56) of LCA manual
     * @param lA parameter of the integral, lp in master formula (56) of LCA manual
     * @param NA parameter of the integral, N in master formula (56) of LCA manual
     * @param LA parameter of the integral, L in master formula (56) of LCA manual
     * @param nB parameter of the integral, n' in master formula (56) of LCA manual
     * @param lB parameter of the integral, l'q in master formula (56) of LCA manual
     * @param NB parameter of the integral, N' in master formula (56) of LCA manual
     * @param LB parameter of the integral, L' in master formula (56) of LCA manual
     * @param l parameter of the integral, k' in master formula (56) of LCA manual
     * @param la parameter of the integral, k in master formula (56) of LCA manual
     * @param k parameter of the integral, l1 in master formula (56) of LCA manual
     * @param q parameter of the integral, q in master formula (56) of LCA manual
     * @param val [] strength (or prefactor) of the integral, all the prefactors before the integral in Eq (56) LCA manual, dimensionless
     */
    void add( int nA, int lA, int NA, int LA, int nB, int lB, int NB, int LB, int l, int la, int k, int q, const IsoMatrixElement& val );

    /**
     * \brief Calculate all the integrals.
     *
     * The density_ob_integrand_cf depends on momentum k and a correlation function.
     * Another instance of density_ob_integrand_cf is needed for every k.
     * Advantage is that every density_ob_integrand_cf can be reused for different
     * correlation function combinations.
     * Remember: the density_ob_integrand_cf are functions of one-nucleon
     * momentum k [fm^-1] and cm momentum P [fm^-1].
     * 
     * The integral of every strength is the product of two radial integrals, one per side, so the sum is a bilinear form
     * \f$ \sum_{ij} L_i V_{ij} R_j \f$ with a sparse matrix V that does not depend on k and r (built once by merge()). Every different
     * radial integral is computed once per r (also shared between the integrand objects, density_ob_integrand_cf::radial_memo()).
     *
     * \param r [fm] coordinate argument Wigner function
     * \param doic1 object of density_ob_integrand_cf for left pair
     * \param doic2 object of density_ob_integrand_cf for right pair
     * \return [] double sum of all the integrals
     */
    IsoMatrixElement get( const double r, density_ob_integrand_cf& doic1, density_ob_integrand_cf& doic2 );



    /**
     * @brief Reference version of one of the two factorised radial integrals (adaptive GSL qag, slow).
     *
     * \f$ \int dX X^{index+2} \chi(X) e^{-X^2/2} j_q(\sqrt{2} r X) \f$ with the linearly interpolated \f$ \chi(P=X\sqrt{\nu}) \f$. The Wigner
     * integral of one pair coefficient is the product of two of these (one per side, with the parameters of that side only).
     * @param r_dimless [] distance argument of Wigner distribution, r/\sqrt{nu} made dimensionless
     * @param n radial quantum number of the chi integral
     * @param l angular momentum of the chi integral
     * @param la order of the Bessel function with the com momentum in the chi integral
     * @param k order of the Bessel function with the one-body momentum in the chi integral
     * @param q order of the Bessel function with r
     * @param index power of the com momentum
     * @param doic object that holds the chi integral
     * @return [fm^{3/2}] integral value
     */
    double radial_adaptive( double r_dimless, int n, int l, int la, int k, int q, uint index, density_ob_integrand_cf& doic );
    /**
     * @brief Same integral as radial_adaptive(), as a dot product (integration::wigner_fixed).
     *
     * The Gauss-Legendre rule per cell of the P grid gives coefficients c_i(r, index, q) (cached per thread, shared by all pair
     * coefficients and both sides); the integral is sum_i c_i chi(P_i) with the grid values of density_ob_integrand_cf::get_grid().
     * Parameters as in radial_adaptive().
     */
    double radial_fixed( double r_dimless, int n, int l, int la, int k, int q, uint index, density_ob_integrand_cf& doic );

    /**
     * @brief Copy of the accumulated strengths (to compare tables, used by the tests).
     * @return key (nA, lA, la, nB, lB, l, k, q packed in 6 bits each, q lowest) -> strengths, the one of powers i and j of P at position 32*i+j
     */
    std::map< unsigned long long, std::vector<IsoMatrixElement> > strengths();

private:
    /// Mass number
    int A;
    /// HO parameter [fm^-2]
    double nu; 


    /**
     * @brief The integrand of the integral over cm momentum P.
     * 
     * @param x [] dimensionless integration variable x=P/sqrt(nu), with P com momentum
     * @param params has to be of density_ob_integrand3::params_int2 type, contains all the parameters needed to compute integral
     * @return //[fm^{3}] double 
     */
    static double integrand( double X, void* params );

    /**
     * @struct params_int2
     * \brief 
     */
    /**
     * @brief Parameters for the integral in calculate(), passed to the void* argument of density_ob_integrand3::integrand
     * 
     */
    struct params_int2 {
        int nA; ///< parameter of the integral, n in master formula (56) of LCA manual
        int lA; ///< parameter of the integral, lp in master formula (56) of LCA manual
        int la; ///< parameter of the integral, k in master formula (56) of LCA manual
        int k; ///< parameter of the integral, l1 in master formula (56) of LCA manual
        int q; ///< parameter of the integral, q in master formula (56) of LCA manual
        uint index; ///< power of com momentum P (Laguerre polynomials were expanded!)
        double sqrtnu; ///< [fm^-1] Sqrt of HO parameter
        double r_dimless; ///< [] argument of wigner function, made dimensionless
        density_ob_integrand_cf* doic; ///< object that holds value of a chi integral Eq(55) LCA manual
    };

    /**
     * @struct doi3_struct
     * \brief Structure which contains all information of an integral.
     */
    struct doi3_struct {
        int n1; ///< parameter of the integral, n in master formula (56) of LCA manual
        int l1; ///< parameter of the integral, lp in master formula (56) of LCA manual
        int k1; ///< parameter of the integral, k in master formula (56) of LCA manual
        int n2; ///< parameter of the integral, n' in master formula (56) of LCA manual
        int l2; ///< parameter of the integral, l'q in master formula (56) of LCA manual
        int k2; ///< parameter of the integral, k' in master formula (56) of LCA manual
        int k; ///< parameter of the integral, l1 in master formula (56) of LCA manual
        int q; ///< parameter of the integral, q in master formula (56) of LCA manual
        std::vector< std::vector<IsoMatrixElement> > pow_values; ///< integral values for different powers of P/sqrt(nu)
    };

    /// Key of an integral: nA, lA, la, nB, lB, l, k, q (each < 64) packed in 6 bits each
    typedef unsigned long long Key;
    /// Containers of the integrals
    typedef lca::FlatKeyMap< doi3_struct > IntegralMap;

    /// One radial integral (see radial_fixed()); several integrals of the map share it
    struct Radial {
        int n; ///< radial quantum number of the chi integral
        int l; ///< angular momentum of the chi integral
        int la; ///< order of the Bessel function with the com momentum
        int k; ///< order of the Bessel function with the one-body momentum
        int q; ///< order of the Bessel function with r
        unsigned index; ///< power of the com momentum
        uint64_t key; ///< the six numbers packed, key of lca::RadialMemo
    };
    /// Strength between a radial integral of the B side (the row) and one of the A side
    struct Entry {
        double v[4]; ///< pp, nn, np_p, np_n
        size_t right; ///< position in rights
    };
    /// Position of a radial integral in the list, which is extended if it is new
    static size_t radial_position( std::vector<Radial>& list, std::map<uint64_t, size_t>& positions, int n, int l, int la, int k, int q, size_t index );
    /// Values of the radial integrals of the list, from the memo of the correlation-function object where it has them
    void evaluate( const std::vector<Radial>& list, double r_dimless, density_ob_integrand_cf& doic, std::vector<double>& values );

    std::vector<Radial> lefts; ///< the different radial integrals of the B side (filled by merge())
    std::vector<Radial> rights; ///< the different radial integrals of the A side (filled by merge())
    std::vector<Entry> entries; ///< all non-zero strengths, ordered by left integral (filled by merge())
    std::vector<size_t> row_start; ///< the strengths of left integral i are entries[row_start[i]] ... entries[row_start[i+1]-1]

    /// Move the shards into mapintegrals and build the lists for get() (idempotent, thread safe)
    void merge();

    ///Map containing the com integrals (merged result), key packed from nA.lA.la.nB.lB.l.k.q
    IntegralMap mapintegrals;
    /// The integrals that add() accumulates into (one container for all threads, a mutex per shard); emptied by merge()
    lca::ShardedKeyMap< doi3_struct > shards;
    /// false while the shards hold data not yet merged
    std::atomic<bool> merged;
    /// protects merge()
    std::mutex merge_mutex;


};


#endif // WIGNER_ISO_OB_INT3_H

