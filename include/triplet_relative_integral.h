/**
 * @file triplet_relative_integral.h
 * @brief Radial integrals over the momentum of the third nucleon for the three-body part of TripletRelativeDensity.
 */
#ifndef TRIPLET_RELATIVE_INTEGRAL_H
#define TRIPLET_RELATIVE_INTEGRAL_H

#include "density_ob_integrand_cf.h"
#include "sharded_key_map.h"
#include <vector>

namespace lca {

/**
 * @brief The integrals of the three-body part of TripletRelativeDensity for one combination of correlation functions, with their strengths.
 *
 * One integral is \f$ \int dP\, P^2\, \chi^A_{k,l_a}(\sqrt3 P)\, \chi^B_{k,l}(\sqrt3 P)\, \phi_{N_AL_A}(P)\,\phi_{N_BL_B}(P) \f$ with \f$\phi_{NL}\f$ the
 * oscillator functions of nucleon 3 relative to the pair (n123, l123) and \f$\chi\f$ from density_ob_integrand_cf, taken at the momentum 2k (the
 * factors 2 and sqrt(3) come from the Jacobi coordinates, thesis Eq. (D.34) against (D.66)). The oscillator functions are expanded in powers of
 * P, so the number of integrals does not depend on N and L. chi is calculated at the nodes of integration::com_fixed, nothing is interpolated.
 *
 * Use: add() from any number of threads, then prepare(), then get() from any number of threads.
 */
class TripletRelativeIntegral
{
public:
    /**
     * @brief Constructor.
     * @param nu [fm^-2] HO parameter
     */
    explicit TripletRelativeIntegral( double nu );

    /**
     * @brief Add a strength to an integral. Thread safe; not together with prepare() or get().
     *
     * @param nA, lA oscillator quantum numbers of the pair in state A
     * @param NA, LA oscillator quantum numbers of nucleon 3 relative to the pair in A
     * @param nB, lB, NB, LB the same for state B
     * @param l order of the Bessel function with P for state B
     * @param la order of the Bessel function with P for state A
     * @param k order of the Bessel function with the measured momentum
     * @param val [] strength
     */
    void add( int nA, int lA, int NA, int LA, int nB, int lB, int NB, int LB, int l, int la, int k, double val );

    /// Sort the strengths by integral; to be called once after the last add() and before get(), serially
    void prepare();

    /**
     * @brief Sum of all integrals times their strengths. Thread safe if every thread has its own doicA, doicB.
     * @param doicA chi for state A: (measured momentum, correlation function acting on A)
     * @param doicB the same for state B
     * @return [fm^3] the sum
     * @throws lca::Error if prepare() was not called after the last add()
     */
    double get( density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB ) const;

    /**
     * @brief Same as get() with an adaptive integration and chi calculated at every point it asks for; slow, reference for the test.
     * @param doicA chi for state A
     * @param doicB chi for state B
     * @return [fm^3] the sum
     */
    double get_adaptive( density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB ) const;

private:
    typedef lca::FlatKeyMap<double> StrengthMap;
    typedef StrengthMap::Key Key; ///< nA lA la nB lB l k (power of P), 6 bits each

    double nu;                               ///< [fm^-2] HO parameter
    ShardedKeyMap<double> shards;       ///< filled by add()
    std::vector<StrengthMap::Entry> entries; ///< after prepare(): sorted by key, the powers of one integral next to each other
    bool prepared;                           ///< entries are up to date
};

} // namespace lca

#endif // TRIPLET_RELATIVE_INTEGRAL_H
