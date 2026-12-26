#ifndef TWO_HOLE_DENSITY_H
#define TWO_HOLE_DENSITY_H

#include "mean_field.h"
#include "options.h"
#include "projected_links.h"

#include <string>
#include <vector>

/**
 * @file two_hole_density.h
 * @brief The two-hole part of the momentum distribution with the momentum of the second nucleon: second step of the spectral function.
 */

namespace lca {

/// The nucleons at momentum p whose partner stays in its shell: one hole. The same numbers as HolePart, without the expansion in oscillator functions
struct OneHole {
    int hole;                   ///< index in Shell::shells of the empty shell, of the species of the measured nucleon
    int partner;                ///< index in Shell::shells of the shell of the other nucleon; -1: another shell than those of the pair (only without the motion of the centre of mass)
    std::vector<double> mf;     ///< [fm^3] [ip] mean field, still to be divided by A-1
    std::vector<double> linear; ///< [fm^3] [ip] terms with one correlation operator
    std::vector<double> bound;  ///< [fm^3] [ip] terms with two correlation operators
};

/**
 * @brief Two holes of one pair of shells, as a function of the momentum of the measured nucleon and that of the second one.
 *
 * Normalisation as ShellPart: per nucleon of the nucleus in p^2 dp q^2 dq, still to be divided by the norm of the channel.
 */
struct TwoHolePart {
    int channel;              ///< 0-3: pp, nn, np_p (the proton of the np pairs is measured), np_n (the neutron)
    int hole1;                ///< index in Shell::shells: i1 of the ShellPair, the neutron of an np pair
    int hole2;                ///< index in Shell::shells: i2 of the ShellPair, the proton of an np pair
    std::vector<double> n;    ///< [fm^6] [ip*(number of q)+iq]
    std::vector<OneHole> one; ///< the one-hole parts of the same pairs: what the projection takes out, and its interference with the mean field; two of them for like nucleons in different shells
};

/**
 * @brief Two-hole part of n(p) differential in the momentum q of the second nucleon relative to the A-2 other ones.
 *
 * The correlated pair state l|h1 h2; J M> is calculated at the momenta p (measured nucleon) and h (second nucleon) as a product of relative and c.m. functions. The projection of
 * the second nucleon on its shell (for like nucleons on both shells of the pair) is subtracted from the amplitude; this is the state with two holes, and its square is positive.
 * With the A-1 other nucleons moving with -p, the momentum of the second one relative to the A-2 system is q = h + p/(A-1), and the kinetic energy in the (A-1) system is
 * q^2/(2 mu), mu = M (A-2)/(A-1). It does not contain any single-particle energy.
 *
 * The integral over q^2 dq is the two-hole part of ShellPairDensity and HoleStrength (correlated minus linear minus bound). Together with the parts OneHole it is the complete
 * momentum distribution.
 *
 * With Settings::cm the motion of the centre of mass of the nucleus is taken out, and the sum of all parts is OneBodyDensity with the same correction. The pair states are those of
 * PairsAtRest, with p and q as the independent variables, and the second nucleon is projected on functions of q with nu (A-2)/(A-1). Such a pair also contains products in which the first nucleon
 * has fewer quanta than in its shell and the second one more: these are holes in a deeper shell. The mean field and the linear terms are therefore sorted by the function of the first nucleon,
 * R_h(p) with nu (1-1/A), and have entries for shells that are not in the pair. `bound` and the two-hole part belong to the shells of the pair (manual, app:sf_cm).
 */
class TwoHoleDensity {
public:
    /// Which pair state is squared
    enum State {
        TWO_HOLES,    ///< l|h1 h2> without the second nucleon in the shells of the pair
        COMPLETE_PAIR ///< (1+l)|h1 h2>, nothing is taken out: the pair density n2, a reference for the tests
    };
    /**
     * @brief Does the whole calculation.
     * @param pairs shell_pairs() of the nucleus
     * @param mosh_path directory of the Moshinsky brackets
     * @param s central type, correlation switches, and cm: without the motion of the centre of mass of the nucleus (needs A > 2)
     * @param nu [fm^-2] oscillator parameter
     * @param A mass number in q = h + p/(A-1); 0: q = h, the momentum of the second nucleon itself
     * @param p [fm^-1] momenta of the measured nucleon
     * @param q [fm^-1] momenta of the second nucleon
     * @param state which pair state
     * @param angles number of nodes for the angle between p and q
     * @param field functions of the shells, expanded in oscillator functions with nu; they may depend on the species
     * @param cut with a field: components of a pair state whose size after the correlation operator is smaller are left out
     * @throws lca::Error for A = 1, or A = 2 (there is no A-2 system), and for s.cm with A = 0 or a field
     */
    TwoHoleDensity(const std::vector<ShellPair>& pairs, const std::string& mosh_path, const options::Settings& s, double nu, int A, const std::vector<double>& p, const std::vector<double>& q,
                   State state = TWO_HOLES, int angles = 48, const MeanField& field = MeanField(), double cut = 1e-4);

    /// @return the parts, one per channel and pair of shells with a non-zero number of pairs
    const std::vector<TwoHolePart>& parts() const { return list; }

private:
    std::vector<TwoHolePart> list;
};

} // namespace lca
#endif // TWO_HOLE_DENSITY_H
