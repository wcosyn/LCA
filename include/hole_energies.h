#ifndef HOLE_ENERGIES_H
#define HOLE_ENERGIES_H

#include "mean_field.h"

#include <array>
#include <string>
#include <vector>

/**
 * @file hole_energies.h
 * @brief The energies of the holes for the spectral function: position, width and shape per shell, and the measured thresholds.
 */

namespace lca {

/// Energy distribution of a hole in one shell
struct HoleEnergy {
    /// Form of the distribution
    enum Shape {
        AUTO,         ///< Breit-Wigner with the half width W(x) = 9 x^4/(x^4+13.27^4) MeV, x = excitation energy (Jeukenne and Mahaux, as in PRC 49, 2704).
                      ///< W grows with x, so there is a background above the peak: for a hole at x = 0 a line with 84% and 16% up to 100 MeV, see tail_factor()
        BREIT_WIGNER, ///< Breit-Wigner with a fixed width
        GAUSS         ///< Gaussian
    };
    double mean = 0.;   ///< [MeV] removal energy: excitation energy of the nucleus with one nucleon less plus the separation energy
    double width = 0.;  ///< [MeV] full width at half maximum, not used for AUTO; 0 is a line
    Shape shape = AUTO; ///< form
};

/// @param x [MeV] excitation energy of the nucleus with a hole @return [MeV] half width of a hole state
double spreading_width(double x);

/**
 * @brief Smooth end of the Breit-Wigner distributions, whose tails decrease only as 1/x^2: 1 up to 60 MeV, cos^2(pi (x-60)/80) from 60 to 100 MeV, 0 above.
 * @param x [MeV] excitation energy of the nucleus with a hole
 * @return the factor
 */
double tail_factor(double x);

/**
 * @brief The energies of all holes of a nucleus.
 *
 * E is the removal (missing) energy with the recoil of the residual nucleus taken out: E = separation energy + excitation energy.
 */
struct HoleEnergies {
    std::array<double, 2> separation; ///< [MeV] of a proton, a neutron: B(A) - B(A-1)
    std::array<double, 3> threshold;  ///< [MeV] of two protons, two neutrons, a proton and a neutron: B(A) - B(A-2)
    std::array<std::vector<HoleEnergy>, 2> shells; ///< protons, neutrons, by index in Shell::shells, the occupied ones

    /**
     * @brief The defaults: thresholds from the measured masses (AME2020), eigenvalues of the Woods-Saxon potential shifted per species so that the least bound occupied shell is at the
     * separation energy, shape AUTO.
     * @param A mass number
     * @param Z number of protons
     * @param nu [fm^-2] oscillator parameter of the diagonalisation, the energies do not depend on it
     * @param file name of a file with changes, empty for none. One change per line, # starts a comment:
     *        `separation p 15.957`, `separation n ...`, `threshold pp|nn|np ...` [MeV], and per shell `0s1/2 p [mean=38] [width=8] [shape=auto|bw|gauss]`.
     *        A shell with a width and no shape is a Gaussian. The shift of the other shells uses the separation energies of the file.
     * @param w the potential
     * @return the energies
     * @throws lca::Error if the masses are not in the table and not in the file, for A < 3, or for a line that cannot be read
     */
    static HoleEnergies standard(int A, int Z, double nu, const std::string& file = "", const WoodsSaxon& w = WoodsSaxon());

    /**
     * @brief The same with the changes as text instead of a file.
     * @param A mass number @param Z number of protons @param nu [fm^-2] oscillator parameter of the diagonalisation
     * @param changes the lines, as in the file of standard()
     * @param origin where they come from, for the messages of the errors
     * @param w the potential
     * @return the energies
     * @throws lca::Error as standard()
     */
    static HoleEnergies from_text(int A, int Z, double nu, const std::string& changes, const std::string& origin = "the energies", const WoodsSaxon& w = WoodsSaxon());

    /**
     * @brief Distribution of the excitation energy x of one hole, x = E - separation energy, in bins. The Breit-Wigner shapes are multiplied by tail_factor().
     * @param species 0 proton, 1 neutron
     * @param shell index in Shell::shells
     * @param step [MeV] width of a bin
     * @param bins number of bins, from x = 0; what is outside is left out and the rest normalised to 1
     * @return the probabilities, their sum is 1
     */
    std::vector<double> excitation(int species, int shell, double step, int bins) const;

    /// @return the table as text, in the format of the file, every line starts with first @param first start of the lines
    std::string table(const std::string& first = "") const;
};

} // namespace lca
#endif // HOLE_ENERGIES_H
