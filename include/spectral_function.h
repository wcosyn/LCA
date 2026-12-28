#ifndef SPECTRAL_FUNCTION_H
#define SPECTRAL_FUNCTION_H

#include "hole_energies.h"
#include "isomatrixelement.h"
#include "nucleus_iso.h"
#include "options.h"

#include <array>
#include <vector>

/**
 * @file spectral_function.h
 * @brief The spectral function P(p, E) of a nucleus: one-hole and two-hole parts of the momentum distribution with their energies.
 */

namespace lca {

/**
 * @brief P(p, E) of protons and neutrons.
 *
 *   P(p, E) = sum_h n_h(p) S_h(E - S) + sum_hh' int q^2 dq n_hh'(p, q) S_hh'(E - E2 - q^2/(2 mu))
 *
 * n_h, n_hh': TwoHoleDensity; S_h: HoleEnergies::excitation(); S_hh' is the folding of S_h and S_h'; S and E2: separation energies of one and of two nucleons. The energy distributions are
 * normalised to 1, so the integral over E is the momentum distribution of `obmd`, every channel divided by its own norm: int p^2 dp dE P = Z or N.
 * The one-hole functions are those of the mean field of the nucleus, oscillator or Woods-Saxon. With Settings::cm the motion of the centre of mass of the nucleus is taken out (exactly for the oscillator, see TwoHoleDensity;
 * otherwise spectral_parts_at_rest()), and the integral over E is `obmd` with cm=yes.
 */
class SpectralFunction {
public:
    static constexpr double EXCITATION = 100.; ///< [MeV] largest excitation energy of one hole, S_h is normalised in this range; Breit-Wigner shapes go to zero there (tail_factor())

    /// The nucleons of one species. All values are averages over the bin of E, [fm^3/MeV], position ip*(number of energies)+iE
    struct Species {
        std::vector<std::vector<double>> one; ///< one hole, by shell (index in Shell::shells)
        std::array<std::vector<double>, 2> two; ///< two holes, the second nucleon of the same (pp, nn) and of the other species (np)
        std::vector<double> n; ///< [fm^3] [ip] the momentum distribution, all energies
        /// @param ip index of the momentum @param iE index of the energy @param energies number of energies @return one-hole part
        double one_hole(size_t ip, size_t iE, size_t energies) const;
        /// @param ip index of the momentum @param iE index of the energy @param energies number of energies @return two-hole part
        double two_holes(size_t ip, size_t iE, size_t energies) const { return two[0][ip * energies + iE] + two[1][ip * energies + iE]; }
    };

    /**
     * @brief Does the whole calculation.
     * @param nucleus the nucleus with its mean field, at least three nucleons
     * @param s settings the nucleus was made with (central type, correlations, a, b, mean field, cm)
     * @param norms norm of every channel, driver::Norms::total
     * @param energies energies of the holes
     * @param p [fm^-1] momenta
     * @param step [MeV] width of the bins of E
     * @param bins number of bins, from E = 0
     * @throws lca::Error for settings that do not belong to the nucleus, or fewer than three nucleons
     */
    SpectralFunction(const NucleusIso& nucleus, const options::Settings& s, const IsoMatrixElement& norms, const HoleEnergies& energies, const std::vector<double>& p, double step, int bins);

    /// @return [fm^-1] the momenta
    const std::vector<double>& p() const { return momenta; }
    /// @return [MeV] the centres of the bins of E
    const std::vector<double>& E() const { return centres; }
    /// @return [MeV] the width of the bins
    double step() const { return width; }
    /// @param t 0 protons, 1 neutrons @return the results
    const Species& species(int t) const { return result[t]; }
    /// @param t 0 protons, 1 neutrons @param ip index of the momentum @return [fm^3] sum over the bins times their width; less than n by what is above the last bin
    double integral(int t, size_t ip) const;

private:
    std::vector<double> momenta, centres;
    double width;
    std::array<Species, 2> result;
};

} // namespace lca
#endif // SPECTRAL_FUNCTION_H
