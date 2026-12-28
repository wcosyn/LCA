#ifndef OPTIONS_H
#define OPTIONS_H
/**
 * @file options.h
 * @brief Named (enum) versions of the integer/boolean switches used by the drivers and output headers.
 *
 * The command line also accepts the historical numbers (1 = hard core, 0 = VMC, ...); the library takes these types. The names are used so that command lines, provenance headers and output headers say what was run.
 * Parsing accepts the names and, for backward compatibility, the old numeric forms.
 */
#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>
#include "lca_error.h"
#include "mean_field.h"

namespace options {

/** @brief Central correlation function: standard hard-core (legacy `hard=1`) or VMC (`hard=0`). */
enum class Central { HardCore, VMC };
/** @brief Layout of the output files of obmd / obwd: one directory per run (default), or the historical file names (see output_layout.h). */
enum class Layout { Legacy, Tree };
/** @brief Nucleon species an observable refers to; the value is the legacy isospin projection t. */
enum class Nucleon { Neutron = -1, All = 0, Proton = 1 };
/** @brief Which pairs of nucleons contribute (Iso = all isospin channels in one pass). */
enum class Pairs { PP, NN, NP, All, Iso };

/** @brief Radial functions of the single-nucleon states: the harmonic oscillator, a Woods-Saxon potential fitted to spectra without correlations, or one fitted to densities with them (lca::WoodsSaxon). */
enum class MeanField { Oscillator, WoodsSaxon, WoodsSaxonFit };

/** @brief Which correlation operators are switched on (central needs to be on for tensor). */
struct Correlations {
    bool central;     ///< central correlation
    bool tensor;      ///< tensor correlation
    bool spinisospin; ///< spin-isospin correlation
    /** @param c central  @param t tensor  @param s spin-isospin */
    Correlations(bool c = true, bool t = true, bool s = true) : central(c), tensor(t), spinisospin(s) {}
};

/**
 * @brief Grids of the output of `obmd` (momentum k) and `obwd` (k and radius r). Both start at 0 and have equal steps.
 *
 * The limits are the range in which the fixed integration rules were checked (`test_custom_grid`): the error for k <= 20 fm^-1 is below 1e-13 of the
 * largest n(k), for r <= 20 fm below 1e-13 of the largest W; it grows fast for larger r.
 */
struct Grid {
    static constexpr double K_LIMIT = 20.;            ///< largest momentum that is accepted [fm^-1]
    static constexpr double R_LIMIT = 20.;            ///< largest radius that is accepted [fm]
    static constexpr std::size_t MAX_POINTS = 2001;   ///< largest number of points of one grid
    static constexpr std::size_t MAX_WIGNER = 250000; ///< largest number of points (k, r)
    double kmax = 4.9; ///< largest momentum [fm^-1] (rounded down to a multiple of kstep)
    double kstep = 0.1; ///< step of the momentum [fm^-1]
    double rmax = 0.;  ///< largest radius [fm], 0: 49/50 of 2.5 A^(1/3)
    double rstep = 0.; ///< step of the radius [fm], 0: 2.5 A^(1/3)/50

    /** @brief The momenta. @return [fm^-1] values from 0 to kmax @throws std::invalid_argument for a value out of range or too many points */
    std::vector<double> k() const;
    /**
     * @brief The radii.
     * @param A mass number
     * @return [fm] values from 0 to rmax
     * @throws std::invalid_argument for a value out of range or too many points (also of the two grids together)
     */
    std::vector<double> r(int A) const;
    /**
     * @brief The radii of the density (`obdens`); the default is 0 to 15 fm in steps of 0.1 fm for every nucleus.
     * @return [fm] values from 0 to rmax
     * @throws std::invalid_argument for a value out of range or too many points
     */
    std::vector<double> density_r() const;
    /** @brief Whether the radii are those of the default. @return true if neither rmax nor rstep is set */
    bool default_r() const { return rmax == 0. && rstep == 0.; }
    /** @brief The settings that differ from the default, for directory names, e.g. "_kmax15_kstep0.05"; empty for the default grids. @return the text */
    std::string tag() const;
};

/** @brief Grids of the output of `tbmd_td`: relative momentum k = |k1 - k2|/2 and pair momentum P = |k1 + k2|. Both start at 0 and have equal steps. */
struct PairGrid {
    static constexpr double LIMIT = 20.;              ///< largest momentum that is accepted [fm^-1]
    static constexpr std::size_t MAX_POINTS = 250000; ///< largest number of points (P, k)
    double kmax = 4.95;  ///< largest k [fm^-1] (rounded down to a multiple of kstep)
    double kstep = 0.05; ///< step of k [fm^-1]
    double Pmax = 4.95;  ///< largest P [fm^-1] (rounded down to a multiple of Pstep)
    double Pstep = 0.05; ///< step of P [fm^-1]

    /** @brief The relative momenta. @return [fm^-1] values from 0 to kmax @throws std::invalid_argument for a value out of range or too many points */
    std::vector<double> k() const;
    /** @brief The pair momenta. @return [fm^-1] values from 0 to Pmax @throws std::invalid_argument for a value out of range or too many points (also of the two grids together) */
    std::vector<double> P() const;
    /** @brief The settings that differ from the default, e.g. "_Pmax2"; empty for the default grids. @return the text */
    std::string tag() const;
};

/**
 * @brief Digits after the point that are needed to write a grid in scientific notation.
 * @param values the grid, equal steps
 * @return at least 3 (the format of the files), more if neighbouring values need it: every value is then written to 1e-3 of the step
 */
int grid_precision(const std::vector<double>& values);

/**
 * @brief All settings that define a calculation besides the nucleus: one object that is built by the driver and passed on.
 *
 * It replaces the (a, b, hard, central, tensor, spinisospin, qmax) argument lists of the operator classes and of the drivers:
 * the library constructors taking a Settings (operator_virtual_iso_ob and the iso operators), the provenance block
 * (provenance::set_settings) and the command-line parser (cli::parse_run_options) all use it, so they cannot disagree.
 * Defaults are the driver defaults.
 */
struct Settings {
    Central central = Central::HardCore; ///< central correlation function
    Correlations corr;                   ///< correlation operators switched on
    double a = 45.;                      ///< HO-parameter fit constant a [MeV]: hbar omega = a A^(-1/3) - b A^(-2/3)
    double b = 25.;                      ///< HO-parameter fit constant b [MeV], may be negative
    int qmax = 18;                       ///< largest multipole q (manual, thesis Eq. D.37), only for compute_multipoles() of `density_iso_ob3` / `wigner_iso_ob3`, the reference calculations
    Layout layout = Layout::Tree;        ///< output file naming (only used by the drivers, not part of the physics: not in tag())
    Grid grid = Grid();                  ///< grids of `obmd` / `obwd`; in tag() if they are not the default

    MeanField mean_field = MeanField::Oscillator; ///< radial functions of the mean field
    int quanta = 0;                      ///< Woods-Saxon: largest number of oscillator quanta in the expansion of its functions; 0: largest_quanta() chooses
    std::shared_ptr<const lca::WoodsSaxon> potential = nullptr; ///< own parameters of the potential, for `mean_field` = WoodsSaxon; empty: the ones that belong to `mean_field`

    bool cm = false;                     ///< remove the motion of the centre of mass of the nucleus: exact for the oscillator, see centre_of_mass(); radii, kinetic energy, `obmd`, `obdens`, `obwd`, `tbmd_td` and `spectral`; Woods-Saxon: radii and kinetic energy with lca::MeanField::centre_of_mass, `obmd` and `obdens` with lca::DensityAtRest and `obwd` with lca::WignerAtRest for the mean field, `tbmd_td` and the division of `spectral` over shells and energies approximately with lca::OscillatorReference

    /**
     * @brief Mean square of one coordinate of the c.m. of the nucleus, which is in the state 0s of an oscillator with A times the mass.
     *
     * The shells are filled in the order of the oscillator energy, so nothing else is possible, and the correlation operators depend on relative coordinates only.
     * The distances from the c.m. are therefore independent of its position: mean square radii are smaller by 3 times this number, <p^2> of a nucleon by 3 nu^2 times it.
     * @param A mass number
     * @return 1/(2 A nu) [fm^2], 0 without the correction
     */
    double centre_of_mass(int A) const { return cm ? 0.5 / (A * nu(A)) : 0.; }

    /** @brief The legacy `hard` flag. @return true for the hard-core central correlation */
    bool hard() const { return central == Central::HardCore; }
    /**
     * @brief HO parameter nu of a nucleus, nu = 938 hbar omega / (197.327)^2 [fm^-2].
     * @param A mass number
     * @return nu in fm^-2
     * @throws lca::Error if hbar omega is not positive for this nucleus (b may be negative)
     */
    double nu(int A) const {
        const double hbaromega = a * std::pow(double(A), -1. / 3.) - b * std::pow(double(A), -2. / 3.); // MeV
        if (!(hbaromega > 0.))
            throw lca::Error("hbar omega = a A^(-1/3) - b A^(-2/3) = " + std::to_string(hbaromega) + " MeV for A = " + std::to_string(A) + ", it must be positive");
        return 938. * hbaromega / 197.327 / 197.327;
    }
    /**
     * @brief Number of quanta of the expansion of the Woods-Saxon functions (the parameter nu(A) of the oscillator functions hardly matters then).
     * @param A mass number
     * @param Z number of protons
     * @return `quanta`, or if that is 0 the quanta of the last shell with nucleons + 10 (16O: norm, radius and kinetic energy to 1e-4, see the manual)
     */
    int largest_quanta(int A, int Z) const;
    /**
     * @brief The parameters of the Woods-Saxon potential: `potential`, the default ones, or lca::WoodsSaxon::fitted() for the central correlation function.
     * @return the parameters
     * @throws lca::Error for the oscillator
     */
    lca::WoodsSaxon woods_saxon() const;
    /** @brief Name of the functions that belong to these settings, lca::MeanField::name(). @return "oscillator", "woods-saxon", "woods-saxon fit hardcore", ... */
    std::string field_name() const;
    /**
     * @brief Short text for file and directory names, e.g. "hardcore_all_a45_b25" (correlations: all, or the letters c, t, s; "_ws" or "_wsfit" and Grid::tag() are appended; qmax is not in it, it has no effect on these results).
     * @return the tag, no spaces or separators other than '_' and '.'
     */
    std::string tag() const;
    /**
     * @brief The settings that differ from others, e.g. "_vmc_a46_q12_kmax8", for the names of the two-body files (the correlation switches are left out,
     *        these names have them already).
     * @param standard the settings to compare with
     * @return the text, empty if nothing differs
     */
    std::string difference(const Settings& standard) const;
};

/**
 * @brief Ending of a file name from the settings that are not the default.
 * @param differences from Settings::difference(), Grid::tag(), ...: empty or starting with '_'
 * @return empty, or the text with '.' instead of the first '_'
 */
inline std::string file_suffix(const std::string& differences) { return differences.empty() ? "" : "." + differences.substr(1); }

/** @brief Readable name of a central correlation ("hardcore" or "vmc"). @param c the enum value @return static string */
inline const char* name(Central c) { return c == Central::HardCore ? "hardcore" : "vmc"; }
/** @brief Short name of a mean field ("ho", "ws" or "wsfit"). @param m the enum value @return static string */
inline const char* name(MeanField m) { return m == MeanField::Oscillator ? "ho" : m == MeanField::WoodsSaxon ? "ws" : "wsfit"; }
/** @brief Readable name of a nucleon type ("n", "p" or "all"). @param n the enum value @return static string */
inline const char* name(Nucleon n) { return n == Nucleon::Neutron ? "n" : n == Nucleon::Proton ? "p" : "all"; }
/** @brief Readable name of a pair selection ("pp", "nn", "np", "all" or "iso"). @param p the enum value @return static string */
inline const char* name(Pairs p) {
    switch (p) { case Pairs::PP: return "pp"; case Pairs::NN: return "nn"; case Pairs::NP: return "np"; case Pairs::All: return "all"; default: return "iso"; }
}
/** @brief Convert to the legacy `hard` flag. @param c the enum value @return true for the hard-core correlation */
inline bool is_hard(Central c) { return c == Central::HardCore; }

/**
 * @brief Text description of a correlation selection, e.g. "central,tensor,spinisospin".
 * @param c the selection
 * @param central_type if non-empty, written after the central entry, e.g. "central(hardcore),..."
 * @return the description
 */
std::string describe(const Correlations& c, const std::string& central_type = "");

/**
 * @brief Parse "all" or a comma separated subset of central,tensor,spinisospin.
 * @param s text to parse
 * @return the selection
 * @throws std::invalid_argument on an unknown or malformed entry
 */
Correlations parse_correlations(const std::string& s);

/**
 * @brief Parse a central correlation type.
 * @param s hardcore|hard|1 or vmc|soft|0
 * @return the enum value
 * @throws std::invalid_argument if s is not accepted
 */
Central parse_central(const std::string& s);
/**
 * @brief Parse an output layout.
 * @param s legacy or tree
 * @return the enum value
 * @throws std::invalid_argument if s is not accepted
 */
Layout parse_layout(const std::string& s);
/**
 * @brief Parse a mean field.
 * @param s ho, ws or wsfit
 * @return the enum value
 * @throws std::invalid_argument if s is not accepted
 */
MeanField parse_mean_field(const std::string& s);
/** @brief Readable name of an output layout ("legacy" or "tree"). @param l the enum value @return static string */
inline const char* name(Layout l) { return l == Layout::Tree ? "tree" : "legacy"; }
/**
 * @brief Parse a nucleon type.
 * @param s p|n|all (the legacy numbers 1|-1|0 are not accepted, it was always text)
 * @return the enum value
 * @throws std::invalid_argument if s is not accepted
 */
Nucleon parse_nucleon(const std::string& s);
/**
 * @brief Parse a pair selection.
 * @param s pp|nn|np|pn|all|iso (pn is the same as np)
 * @return the enum value
 * @throws std::invalid_argument if s is not accepted
 */
Pairs parse_pairs(const std::string& s);

}
#endif
