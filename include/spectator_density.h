/**
 * @file spectator_density.h
 * @brief Three-body part of the two-nucleon momentum distribution n2(k, P, theta) (manual, section "Three-body part: correlated pair and spectator").
 *
 * The measured pair shares one nucleon with the correlated pair. No three-nucleon states are used: nucleons 1 and 2 are the correlated pair, 3 is the
 * spectator, and 2 and 3 are measured. For nucleon 2 with momentum p2 and nucleon 3 with momentum p3
 *   n(p2, p3) = sum_lambda P_lambda(cos theta_23) sum_{alpha gamma} F^lambda_{alpha gamma}(p2) R_alpha(p3) R_gamma(p3) ,
 * with the oscillator functions R of the occupied shells. F contains the direct term (lambda = 0, alpha = gamma) and the exchange terms. The momenta
 * follow from k = (p2 - p3)/2 and P = p2 + p3.
 */
#ifndef SPECTATOR_DENSITY_H
#define SPECTATOR_DENSITY_H

#include "nucleus_iso.h"
#include "options.h"
#include "pair_density.h"
#include "wavefunctionp.h"
#include <array>
#include <vector>

namespace lca {

/// Three-body part of n2(k, P, theta) of one nucleus, for pp, nn and np pairs, closed and open shells
class SpectatorDensity
{
public:
    /// Limits and step of the numerical integrals; the defaults are accurate to about 1e-9 of the maximum
    struct Accuracy {
        double nodes = 1.; ///< factor for the number of nodes of all integrals
        double range = 1.; ///< factor for the upper limit of the Fourier variable x
        double step = 0.02; ///< [fm^-1] step of the table of F(p2)
    };
    /**
     * @brief Calculates the functions F.
     * @param nucleus the nucleus (A, Z and the directory of the Moshinsky brackets are used)
     * @param s central correlation function, correlations switched on, a and b
     * @param pmax [fm^-1] largest momentum of a nucleon that will be asked for: largest k + P/2
     * @param accuracy numerical settings
     */
    SpectatorDensity( const NucleusIso& nucleus, const options::Settings& s, double pmax, const Accuracy& accuracy );
    /// With the default accuracy
    SpectatorDensity( const NucleusIso& nucleus, const options::Settings& s, double pmax ) : SpectatorDensity( nucleus, s, pmax, Accuracy() ) {}

    /**
     * @brief n2(k, P, theta), symmetrised in theta -> pi - theta: pairs per k^2 dk P^2 dP dcos(theta), not divided by a norm.
     * @param type pp, nn, np or all pairs
     * @param k [fm^-1] relative momentum
     * @param P [fm^-1] pair momentum
     * @param costheta cosine of the angle between k and P
     * @return [fm^6]
     * @throws lca::Error if a nucleon momentum is larger than pmax
     */
    double at_angle( PairDensity::Type type, double k, double P, double costheta ) const;
    /**
     * @brief The multipoles n_K(k, P) = (2K+1) int dcos(theta) P_K(cos theta) n2(k, P, theta), K = 0, 2, ..., Kmax. They do not end at a certain K.
     * @param k [fm^-1] relative momentum
     * @param P [fm^-1] pair momentum
     * @param Kmax largest multipole, even
     * @return [fm^6] for every K the values for pp, nn, np
     * @throws lca::Error if a nucleon momentum is larger than pmax, or for a negative or odd Kmax
     */
    std::vector< std::array<double, 3> > multipoles( double k, double P, int Kmax ) const;
    /**
     * @brief Integral of the distribution over k and P.
     * @param type pp, nn, np or all pairs
     * @return the norm of the three-body part
     */
    double norm( PairDensity::Type type ) const;

private:
    /// One term of the sum; the function of p2 for every pair type
    struct Term {
        int lambda; ///< multipole of the angle between p2 and p3
        int alpha, gamma; ///< shells of the spectator functions, alpha <= gamma
        std::array<double, 3> norm; ///< integral over p2 (pp, nn, np), before the integral over p3
        std::array<std::vector<double>, 3> table; ///< F at p2 = 0, step, 2 step, ...; empty if zero
    };
    /// n(p2, p3) for pp, nn, np, times 8 pi^2 (not symmetrised)
    std::array<double, 3> density( double p2, double p3, double cos23 ) const;

    double nu; ///< [fm^-2] oscillator parameter
    double pmax; ///< [fm^-1] largest nucleon momentum
    double step; ///< [fm^-1] step of the tables
    double range3; ///< [fm^-1] the spectator functions vanish above
    MapWavefunctionP bare; ///< oscillator functions in momentum space
    std::vector<std::array<int, 2>> functions; ///< the different (n, l) of the shells
    std::vector<size_t> function; ///< [shell]: index in functions
    std::vector<Term> terms;
};

}
#endif
