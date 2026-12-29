#ifndef MEAN_FIELD_H
#define MEAN_FIELD_H

#include "isomatrixelement.h"

#include <array>
#include <functional>
#include <string>
#include <vector>

namespace lca {

/// The species of a nucleon, index in the tables of MeanField
enum class Species { Proton = 0, Neutron = 1 };

/**
 * @brief Parameters of the Woods-Saxon potential for one nucleon: central, spin-orbit and Coulomb part.
 *
 * V(r) = -V0 f(r; R) + (lambda V/2) (hbar/(mu c))^2 (1/r) df(r; R_so)/dr l.s + V_C(r), with f(r; R) = 1/(1+exp((r-R)/a)); see woods_saxon_potential() and the manual, section
 * "Woods-Saxon mean field". The defaults are the ones of WSWF (Schwierz, Wiedenhoever, Volya, arXiv:0709.3525), fitted to single-nucleon spectra without correlations; see also fitted().
 */
struct WoodsSaxon {
    double V = 52.06;       ///< [MeV] depth for N = Z without the isospin term and without V_surface
    double kappa = 0.639;   ///< strength of the isospin term t.T
    double radius = 1.26;   ///< [fm] R = radius A^(1/3) + offset, also of the Coulomb potential of a charged sphere
    double a = 0.662;       ///< [fm] diffuseness of the central and the spin-orbit part
    double lambda = 24.1;   ///< strength of the spin-orbit part in units of V
    double radius_so = 1.16; ///< [fm] radius of the spin-orbit part, divided by A^(1/3)
    double offset = 0.;     ///< [fm] part of the radius of the central potential that does not depend on A
    double V_surface = 0.;  ///< [MeV] the depth of the central potential is V + V_surface A^(-1/3); the spin-orbit part does not have it

    /**
     * @brief The radius of the central and of the Coulomb potential.
     * @param A mass number
     * @return [fm]
     */
    double R( int A ) const;
    /**
     * @brief The depth of the central potential without the isospin term.
     * @param A mass number
     * @return [MeV]
     */
    double depth( int A ) const;
    /**
     * @brief Parameters for calculations with correlations (`meanfield=wsfit`).
     *
     * Fitted with tools/fit/fit_woods_saxon.py to charge densities, charge radii and separation energies of 12C to 208Pb. The calculated densities contain all correlations and
     * no motion of the centre of mass (`cm=yes`), so the parameters are for such calculations. The spin-orbit part (lambda V, radius_so) is the one of the default.
     * @param hard hard-core (true) or VMC central correlation function; the parameters are different
     * @return the parameters
     */
    static WoodsSaxon fitted( bool hard );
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
     * @param name of the mean field, see name()
     * @return the functions of all shells with nucleons
     * @throws lca::Error if one of them is not bound or has more than quanta quanta itself
     */
    static MeanField woods_saxon( int A, int Z, double nu, int quanta, const WoodsSaxon& w = WoodsSaxon(), const std::string& name = "woods-saxon" );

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
    /**
     * @brief The mean-field value of a one-body operator, from the occupied functions: no links between pair states, so nothing is left out.
     *
     * Every nucleon is in the same number of pairs, and the exchange terms vanish because the functions are orthogonal. With S the sum of the values of all nucleons of a species the channels
     * are pp = (Z-1) S_p, nn = (N-1) S_n, np_p = N S_p, np_n = Z S_n (manual, section "Woods-Saxon mean field").
     * @param A mass number
     * @param Z number of protons
     * @param value the expectation value for one nucleon: function(expansion, l)
     * @return the sum over the pairs of the operator of both nucleons, as OneBodyDensity::mean_field(): divide by A-1 for the value of the nucleus
     */
    IsoMatrixElement sum_over_pairs( int A, int Z, const std::function<double( const Expansion&, int )>& value ) const;
    /// What the motion of the centre of mass adds to the mean square radius or momentum of a nucleon, see centre_of_mass()
    struct Centre {
        double all; ///< average over all nucleons
        double p;   ///< protons, 0 without protons
        double n;   ///< neutrons, 0 without neutrons
    };
    /**
     * @brief The motion of the centre of mass in the Slater determinant: <r^2> - <(r-R)^2> per nucleon, or <p^2> - <(p-P/A)^2>.
     *
     * With X_t = <(sum of r over the nucleons of species t)^2> = sum <r^2> - exchange terms it is <R^2> = (X_p + X_n)/A^2 for all nucleons and 2 X_p/(ZA) - <R^2> for the protons. The
     * exchange terms are dipole matrix elements between shells of different parity; partially filled shells are averaged over the projections. For the oscillator all three are
     * 3/(2A) (manual, section "Woods-Saxon mean field").
     * @param A mass number
     * @param Z number of protons
     * @param sign -1 for r, +1 for p, as in mean_square()
     * @return nu <...> for r, <...>/nu for p
     */
    Centre centre_of_mass( int A, int Z, int sign ) const;

private:
    std::array<std::vector<Expansion>, 2> functions; ///< empty: oscillator
    std::array<std::vector<double>, 2> energies;     ///< of the functions, may be empty
    double oscillator_nu = 0.;                       ///< see nu()
    std::string label = "oscillator";
};

/**
 * @brief Radial function of an expansion.
 * @param c the coefficients
 * @param l orbital angular momentum
 * @param nu [fm^-2] parameter of the oscillator functions
 * @param r [fm] distance
 * @return [fm^-3/2] normalised with r^2 dr, positive at the origin for a single oscillator function
 */
double radial_function( const MeanField::Expansion& c, int l, double nu, double r );
/**
 * @brief Radial function in momentum space.
 * @param c the coefficients
 * @param l orbital angular momentum
 * @param nu [fm^-2] parameter of the oscillator functions
 * @param p [fm^-1] momentum
 * @return [fm^3/2] normalised with p^2 dp, without the phase (-i)^l
 */
double momentum_function( const MeanField::Expansion& c, int l, double nu, double p );
/**
 * @brief Expectation value of r^2 (sign = -1) or p^2 (sign = +1) in units of the oscillator.
 * @param c the coefficients
 * @param l orbital angular momentum
 * @param sign of the matrix elements between n and n+1
 * @return nu <r^2> or <p^2>/nu
 */
double mean_square( const MeanField::Expansion& c, int l, int sign );
/**
 * @brief Radial matrix element of r (sign = -1) or p (sign = +1) between functions with l and l+1, in units of the oscillator.
 * @param c the coefficients of the function with l
 * @param l orbital angular momentum of the first function
 * @param d the coefficients of the function with l+1
 * @param sign as in mean_square()
 * @return sqrt(nu) times the integral of r^3 R_c R_d, or the one in momentum space divided by sqrt(nu)
 */
double dipole( const MeanField::Expansion& c, int l, const MeanField::Expansion& d, int sign );

}

#endif // MEAN_FIELD_H
