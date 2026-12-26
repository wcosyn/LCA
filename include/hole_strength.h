#ifndef HOLE_STRENGTH_H
#define HOLE_STRENGTH_H

#include "options.h"
#include "projected_links.h"

#include <string>
#include <vector>

/**
 * @file hole_strength.h
 * @brief The part of the momentum distribution for which the nucleus is left with one hole: first step of the spectral function.
 */

namespace lca {

/**
 * @brief The momentum distribution of the nucleons whose partner in the pair stays in a given shell, for one pair of shells before the correlation operator.
 *
 * With the pair state |h c> and the correlation operator l, the amplitude for a nucleon with momentum p and a partner in shell c is phi_h(p) + X(p), X from l|h c>.
 * The square has the mean field, a part linear in l and a quadratic one. Normalisation as ShellPart: the mean field still has to be divided by A-1, everything by the
 * norm of the channel.
 */
struct HolePart {
    int channel;                ///< 0-3: pp, nn, np_p (the proton of the np pairs), np_n (the neutron)
    int hole;                   ///< index in Shell::shells of the shell that is left empty, of the species of the measured nucleon
    int partner;                ///< index in Shell::shells of the shell of the other nucleon, before and after the correlation operator
    std::vector<double> mf;     ///< [fm^3] mean field
    std::vector<double> linear; ///< [fm^3] terms with one correlation operator; the other nucleon is always in its shell in them
    std::vector<double> bound;  ///< [fm^3] terms with two correlation operators, the other nucleon in its shell
    /// [fm^3] terms with two correlation operators, the other nucleon in a shell occupied by nucleons outside the pair; part of the two-hole part. Zero without an Occupation. It has
    /// two holes, for like nucleons it is therefore given once per pair of shells, in the part with hole = i1, partner = i2 of the ShellPair.
    std::vector<double> blocked;

    /** @brief Integrals of p^2 n(p) over all momenta. */
    struct Norm {
        double mf;      ///< mean field
        double linear;  ///< one correlation operator
        double bound;   ///< two correlation operators
        double blocked; ///< two correlation operators, the other nucleon in another occupied shell
    } norm;             ///< integrals over all momenta
};

/// Occupied fraction (0 to 1) of the shells of Shell::shells, per species
struct Occupation {
    std::vector<double> protons;  ///< by index in Shell::shells; shells beyond the end are empty
    std::vector<double> neutrons; ///< the same for the neutrons
};

/**
 * @brief The occupation that belongs to shell_pairs().
 * @param A mass number
 * @param Z number of protons
 * @return occupied fraction of every shell
 */
Occupation shell_occupation(int A, int Z);

/**
 * @brief Splits the correlated momentum distribution in the part with one hole (partner still in its shell) and the rest (two holes and a nucleon in the continuum).
 *
 * The matrix elements of l between two-nucleon states coupled to J are sums over the pair states |n l S j, N L; J>, in which l does not change N, L, S, j, T. The nucleon with
 * momentum p is expanded in oscillator functions; the partner has only the momenta of its shell, so the sum converges like a Gaussian. The terms with one correlation operator
 * have the mean-field function on the other side and are therefore complete here. The remaining quadratic part is ShellPairDensity minus linear and bound.
 * With an Occupation, the part of it with the other nucleon in a shell of the spectators is calculated too (HolePart::blocked). The exchange terms with a third nucleon, which the LCA
 * leaves out, would remove it.
 */
class HoleStrength {
public:
    /**
     * @brief Does the whole calculation, for the oscillator mean field.
     * @param pairs shell_pairs() of the nucleus
     * @param mosh_path directory of the Moshinsky brackets
     * @param s central type and correlation switches
     * @param nu [fm^-2] oscillator parameter
     * @param p [fm^-1] momenta
     * @param quanta oscillator quanta of the pair states above the energy of the pair; the only cut (norms converge with 12, the two-hole part at p = 0 to 0.3% with 32)
     * @param occupied shells of the spectators for HolePart::blocked; empty: not calculated. The time grows with the number of shells.
     */
    HoleStrength(const std::vector<ShellPair>& pairs, const std::string& mosh_path, const options::Settings& s, double nu, const std::vector<double>& p, int quanta = 32,
                 const Occupation& occupied = {});

    /// @return the parts, one per channel, hole and partner with a non-zero number of pairs
    const std::vector<HolePart>& parts() const { return list; }

private:
    std::vector<HolePart> list;
};

} // namespace lca
#endif // HOLE_STRENGTH_H
