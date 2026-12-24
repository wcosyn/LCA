#ifndef MEAN_FIELD_H
#define MEAN_FIELD_H

#include <array>
#include <string>
#include <vector>

namespace lca {

/// The species of a nucleon, index in the tables of MeanField
enum class Species { Proton = 0, Neutron = 1 };

/**
 * @brief Parameters of the Woods-Saxon potential for one nucleon: central, spin-orbit and Coulomb part.
 *
 * V(r) = -V0 f(r; R) + (lambda V/2) (hbar/(mu c))^2 (1/r) df(r; R_so)/dr l.s + V_C(r), with f(r; R) = 1/(1+exp((r-R)/a)); see woods_saxon_potential() and the manual, section
 * "Woods-Saxon mean field". The defaults are the ones of WSWF (Schwierz, Wiedenhoever, Volya, arXiv:0709.3525).
 */
struct WoodsSaxon {
    double V = 52.06;       ///< [MeV] depth for N = Z without the isospin term
    double kappa = 0.639;   ///< strength of the isospin term t.T
    double radius = 1.26;   ///< [fm] R = radius A^(1/3), also of the Coulomb potential of a charged sphere
    double a = 0.662;       ///< [fm] diffuseness of the central and the spin-orbit part
    double lambda = 24.1;   ///< strength of the spin-orbit part in units of V
    double radius_so = 1.16; ///< [fm] radius of the spin-orbit part, divided by A^(1/3)
};

/**
 * @brief The Woods-Saxon potential of a nucleon in a nucleus, without the centrifugal term.
 * @param w the parameters
 * @param A mass number of the nucleus
 * @param Z number of protons
 * @param species proton or neutron
 * @param l orbital angular momentum
 * @param two_j 2j
 * @param r [fm] distance
 * @return [MeV]
 */
double woods_saxon_potential( const WoodsSaxon& w, int A, int Z, Species species, int l, int two_j, double r );

/**
 * @brief The single-nucleon wave functions of a nucleus: radial functions of the shells, expanded in oscillator functions with the same l and j.
 *
 * R(r) = sum_n c_n R_nl(r) with the oscillator functions of parameter nu (positive at the origin). Protons and neutrons have their own functions. The shells and their order
 * are those of Shell::shells; how many nucleons are in them is not part of this class. The default object is the oscillator mean field: c_n = 1 for the n of the shell.
 */
class MeanField
{
public:
    /// Expansion coefficients c_n of a radial function, n = 0, 1, ...
    typedef std::vector<double> Expansion;

    /// The oscillator mean field
    MeanField() = default;
    /**
     * @brief A mean field with given functions.
     * @param functions [species][shell, order of Shell::shells] the expansions; functions with the same l and j must be orthonormal
     * @param nu [fm^-2] parameter of the oscillator functions
     * @param name for the output, not "oscillator"
     * @throws lca::Error if they are not orthonormal (1e-9)
     */
    MeanField( const std::array<std::vector<Expansion>, 2>& functions, double nu, const std::string& name );
    /**
     * @brief The eigenfunctions of a Woods-Saxon potential, from the diagonalisation of the Hamiltonian in the oscillator functions with 2n+l <= quanta.
     * @param A mass number
     * @param Z number of protons
     * @param nu [fm^-2] parameter of the oscillator functions
     * @param quanta largest number of oscillator quanta of the functions; the result does not depend on it and on nu if it is large enough
     * @param w parameters of the potential
     * @return the functions of all shells with nucleons
     * @throws lca::Error if one of them is not bound or has more than quanta quanta itself
     */
    static MeanField woods_saxon( int A, int Z, double nu, int quanta, const WoodsSaxon& w = WoodsSaxon() );

    /// @return true for the oscillator mean field
    bool oscillator() const { return functions[0].empty() && functions[1].empty(); }
    /// @return [fm^-2] parameter of the oscillator functions of the expansion; 0 for the oscillator mean field, which has the one of the settings
    double nu() const { return oscillator_nu; }
    /// @return "oscillator" or the name of the functions
    const std::string& name() const { return label; }
    /**
     * @brief The expansion of a shell.
     * @param species proton or neutron
     * @param shell index in Shell::shells
     * @return the coefficients
     * @throws lca::Error if the shell has no function
     */
    Expansion expansion( Species species, int shell ) const;
    /**
     * @brief The energy of a shell.
     * @param species proton or neutron
     * @param shell index in Shell::shells
     * @return [MeV] the eigenvalue, NaN if the functions do not come from a potential
     */
    double energy( Species species, int shell ) const;

private:
    std::array<std::vector<Expansion>, 2> functions; ///< empty: oscillator
    std::array<std::vector<double>, 2> energies;     ///< of the functions, may be empty
    double oscillator_nu = 0.;                       ///< see nu()
    std::string label = "oscillator";
};

}

#endif // MEAN_FIELD_H
