#ifndef PAIRS_AT_REST_H
#define PAIRS_AT_REST_H

#include "projected_links.h"

#include <array>
#include <string>
#include <vector>

/**
 * @file pairs_at_rest.h
 * @brief The pairs of nucleons in the shells of a nucleus without the motion of its centre of mass (oscillator mean field).
 */

namespace lca {

/**
 * @brief Pair states relative to the centre of mass of the nucleus.
 *
 * The c.m. of the nucleus is in the state 0s, and the pair takes the part 2/A of its motion. Taking it out changes the state of the c.m. of the pair only, so it commutes with
 * the correlation operators. With t = (A-2)/A, lambda = 2/(A-2), b the vector operator that lowers the c.m. motion of the pair and N its number of quanta, the density matrix is
 *
 *     rho(rest) = t^(-N/2) W t^(-N/2),   W = sum_k (-lambda)^k/k! b^k rho (b^dagger)^k,
 *
 * in oscillator functions with nu t for the c.m. (manual, sec. app:sf_cm). W is again a matrix in the pairs of occupied shells: strength moves from the pairs with many quanta to those
 * with fewer ones, and pairs with the same number of quanta mix. It is positive, and the pair of shells ab is given the state sum_cd (W^1/2)_ab,cd |cd>. These states are
 * closest to the original ones, and the sum of their squares is rho(rest).
 */
class PairsAtRest {
public:
    /// The pairs of nucleons
    enum Type {
        PP,
        NN,
        NP, ///< the first nucleon is the neutron
        TYPES
    };
    /**
     * @brief Does the whole calculation.
     * @param pairs shell_pairs() of the nucleus
     * @param A mass number, at least 3
     * @param mosh_path directory of the Moshinsky brackets
     * @throws lca::Error for A < 3, or if the c.m. of the nucleus is not in the state 0s in these shells
     */
    PairsAtRest(const std::vector<ShellPair>& pairs, int A, const std::string& mosh_path);

    /**
     * @brief State of a pair of shells, including the square root of the weight.
     * @param type kind of nucleons
     * @param ipair index in the list of pairs
     * @return the overlaps as pair_overlaps(), for an oscillator function of the c.m. with nu t; empty if there is no such pair. They contain the factor sqrt(weight) t^(-N/2)
     */
    const std::vector<double>& overlaps(Type type, std::size_t ipair) const { return result[type][ipair]; }
    /**
     * @brief Number of pairs that are left in a pair of shells.
     * @param type kind of nucleons
     * @param ipair index in the list of pairs
     * @return sum of (2J+1) W^J_ab,ab, before the factors t^(-N/2)
     */
    double weight(Type type, std::size_t ipair) const { return weights[type][ipair]; }

private:
    std::array<std::vector<std::vector<double>>, TYPES> result;
    std::array<std::vector<double>, TYPES> weights;
};

} // namespace lca
#endif // PAIRS_AT_REST_H
