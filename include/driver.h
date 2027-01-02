#ifndef DRIVER_H
#define DRIVER_H
/**
 * @file driver.h
 * @brief Pieces shared by the single-nucleus drivers (`obmd`, `obwd`, `kinenergy`, `rms_iso`, `rms_calc`, ...).
 *
 * Every driver used to repeat the same few steps: parse A, Z and the name, build the pair weights of the isospin channels,
 * run the norm operator, and record the nucleus and the settings in the provenance block. They live here once, so that the
 * drivers cannot drift apart (the weights of a nucleus with Z = 1 or N = 1 were handled differently in two of them).
 */
#include "cliargs.h"
#include "isomatrixelement.h"
#include "nucleus.h"
#include "nucleus_iso.h"
#include "options.h"
#include "pair_density.h"
#include "relative_selection.h"
#include <array>
#include <memory>
#include <string>
#include <vector>

namespace driver {

/**
 * @brief First step of every `main()`: handle `--version` (prints the baked-in code version and exits) and strip `-v/--verbose/-q/--quiet`
 *        from the arguments (`lca::logger::init`), so that the argument parsing only sees the real arguments.
 * @param argc argument count (reduced by the logger flags)
 * @param argv argument vector
 */
void start(int& argc, char** argv);

/**
 * @brief Run the argument parsing of a driver; a `cli::Error` thrown by it prints `[Error] <message>` and the usage and exits with status 2.
 *
 * Replaces the `try { ... } catch (cli::Error& e) { cli::fail(e, usage); }` of every driver. The callable assigns to
 * variables of `main()` by reference.
 * @param usage usage text shown after the error
 * @param parse the parsing code, may throw `cli::Error`
 */
template <class F>
void parse_or_fail(const std::string& usage, F&& parse) {
    try {
        parse();
    } catch (cli::Error& e) {
        cli::fail(e, usage);
    }
}

/** @brief The nucleus a driver works on, as given on the command line. */
struct NucleusSpec {
    int A = 0;         ///< mass number
    int Z = 0;         ///< proton number
    std::string name;  ///< name used in output file names (no path separators or whitespace)
};

/**
 * @brief Parse and check `A Z name` at `argv[first .. first+2]`.
 * @param argv command-line argument vector
 * @param first index of A
 * @return the nucleus
 * @throws cli::Error if A, Z or the name are invalid (A in 1..300, 0 <= Z <= A, name without '/' or whitespace)
 */
NucleusSpec parse_nucleus(char** argv, int first);

/**
 * @brief Pair weights of the four isospin channels (pp, nn, np_p, np_n): Z(Z-1)/(A(A-1)), N(N-1)/(A(A-1)), NZ/(A(A-1)), NZ/(A(A-1)).
 *
 * This is the `norm` argument that the norm operator is built with, and the weight by which a channel contributes to a per-nucleon
 * result (e.g. the kinetic energy per nucleon).
 * @param A mass number
 * @param Z proton number
 * @param placeholder if true a nucleus with Z = 1 (N = 1) gets the weight 1 in the pp (nn) channel instead of 0 (it has no such pairs, the operators
 *        set a placeholder norm for that channel, see operator_virtual_iso_ob::sum_me_coefs); the tables of `normob_iso` use false
 * @return the weights
 */
IsoMatrixElement pair_weights(int A, int Z, bool placeholder = true);

/**
 * @brief Normalisation of the one-body operators: mean-field plus correlated norm of every isospin channel (`norm_iso_ob`).
 * @param nuc the nucleus
 * @param s the settings (central type, a, b, correlation set)
 * @return mean field + correlated norm, per channel
 */
IsoMatrixElement total_norm(NucleusIso& nuc, const options::Settings& s);

/**
 * @brief Build the nucleus of a driver; the Moshinsky brackets are cached in `paths::cache_dir()` (call `paths::setup()` first).
 * For a Woods-Saxon mean field the number of quanta and the energies of the shells are recorded in the provenance block.
 * @param spec A and Z
 * @param s the settings: the mean field, and with Woods-Saxon also a, b and the number of quanta
 * @return the nucleus (pairs are made lazily)
 * @throws lca::Error if a shell with nucleons is not bound in the Woods-Saxon potential
 */
std::unique_ptr<NucleusIso> make_nucleus(const NucleusSpec& spec, const options::Settings& s);

/**
 * @brief Record the nucleus and the settings in the provenance block (`A`, `Z`, `name` and `provenance::set_settings`).
 * @param spec the nucleus
 * @param s the settings
 */
void record_run(const NucleusSpec& spec, const options::Settings& s);

/**
 * @brief After a successful parse: start the provenance block (`provenance::init`), set up the data locations (`paths::setup`, they are
 *        recorded in the provenance) and record the nucleus and the settings (`record_run`). The order matters for the header.
 * @param argc argument count (as left by start())
 * @param argv argument vector
 * @param spec the nucleus
 * @param s the settings
 */
void begin_run(int argc, char** argv, const NucleusSpec& spec, const options::Settings& s);

/**
 * @brief Selection of pairs of the two-body drivers, -1 = all: n, l, S, T of the correlated pair in `tbmd_rel` and `tbmd_td`; in `tbmd_rel_triplets` S and T are those of
 *        the measured pair (the same thing except in the three-body part).
 */
struct PairSelection : lca::StateSelection {
    std::string pairs = "all"; ///< pp, nn, np or all; each (only if PairRun::each_allowed, then instead of all): the three types, a file for each
};

/** @brief What a two-body driver (`tbmd_rel`, `tbmd_td`, `normtb`) calculates, from its command line. */
struct PairRun {
    PairSelection sel;           ///< selection of pairs
    lca::MeasuredPair measured;  ///< total spin and isospin of the measured pair (`measured_S=`, `measured_T=`; `tbmd_rel`, `tbmd_td`)
    bool each_S = false;         ///< `measured_S=each`: S = 0 and S = 1, in files of their own (measured.S is not used)
    bool each_T = false;         ///< `measured_T=each`: the same for T
    options::Settings settings;  ///< central correlation, correlations, a, b, qmax, grid of `tbmd_rel`
    options::PairGrid grid;      ///< grids of `tbmd_td`
    bool normalised = false;     ///< divide by pair_norm()
    int Kmax = 0;                ///< largest multipole of the angle in `tbmd_td`, even unless odd is set
    bool odd = false;            ///< np pairs in `tbmd_td`: also the odd multipoles, k = (k_n - k_p)/2 (`odd=yes`)
    std::vector<double> angles;  ///< angles between k and P in `tbmd_td` [degrees], ascending
    double separation = 0.;      ///< `tbmd_td`: also the part of the pairs with |r1-r2| below this value [fm] (`separation=`), 0: no
    bool two_body = true;        ///< mean field and two-body part (`parts=2b` or `all`)
    bool three_body = true;      ///< three-body part (`parts=3b` or `all`)
    bool each_allowed = false;   ///< set by the driver before parsing: it accepts `pairs=each` and not `pairs=all`
    bool triplets = true;        ///< three-body part split by correlated pair and spectator (`triplets=no`: not split)
    bool terms = true;           ///< columns per correlation function (`terms=yes|no`; on by default)
    bool relative = false;       ///< `tbmd_td` also writes the files of `tbmd_rel` (`relative=yes`)
    /// @return the selections of the measured pair that each_S and each_T stand for, in the order (S, T) = (0, 0), (0, 1), (1, 0), (1, 1); otherwise only measured
    std::vector<lca::MeasuredPair> measured_pairs() const;
};

/**
 * @brief Parse the options of a two-body driver.
 * @param argv argument vector
 * @param first index of the first option
 * @param argc argument count
 * @param keys the options that the driver has: some of `pairs nA lA nB lB S T measured_S measured_T central a b correlations qmax normalised kmax kstep Pmax Pstep Kmax odd angles separation parts triplets terms relative`
 *             (with `measured_S` and `measured_T` also their former names `mS` and `mT`, which the file names and headers still have)
 * @param run defaults (a driver may have its own qmax); the grids kmax, kstep are put into both `settings.grid` and `grid`
 * @return the run
 * @throws cli::Error for an unknown key or a bad value (check the grids separately)
 */
PairRun parse_pair_run(char** argv, int first, int argc, const std::vector<std::string>& keys, PairRun run = PairRun());

/**
 * @brief Norm of the two-body distributions per pair: 1 + (2A - 3) c, c = correlated two-body norm of a pair (`lca::TwoBodyNorm`); divided by it, the sum of the
 *        mean-field, two-body and three-body part of all pairs integrates to A(A-1)/2.
 *
 * Calculated from `norm_iso_ob`: c = (its correlated norm)/(A - 1), and the three-body part is 2(A - 2) c (exact relations, `test_norm_tb`). It is the norm of
 * all pairs of the nucleus, also if a selection of them is calculated.
 * @param spec A and Z
 * @param s the settings
 * @return the norm, 1 without correlations
 * @throws lca::Error for A < 2
 */
double pair_norm(const NucleusSpec& spec, const options::Settings& s);

/** @brief Numbers of pairs and norms of the correlated parts per type of the measured pair; index 0 pp, 1 nn, 2 np. */
struct PairNorms {
    std::array<double, 3> pairs;      ///< number of pairs = norm of the mean field
    std::array<double, 3> two_body;   ///< two-body part: the measured pair is the correlated one
    std::array<double, 3> three_body; ///< three-body part: the measured pair shares one nucleon with the correlated one
    std::array<double, 8> channels;   ///< three-body part per lca::SpectatorChannel (charges of the correlated pair and the spectator)
    /// share of the mean field and the two-body part per charge of the third nucleon (0 proton, 1 neutron): the possible third nucleons of this charge / (A-2)
    std::array<std::array<double, 2>, 3> fraction;
    /// norm per triplet [type][charge of the third nucleon]: (mean field + two-body)*fraction + the channels with this unmeasured nucleon, divided by (mean field)*fraction; 1 if there are none
    std::array<std::array<double, 2>, 3> triplet;
    /** @brief (mean field + two-body + three-body)/(number of pairs). @param type 0 pp, 1 nn, 2 np @return the norm, 1 if there are no pairs */
    double relative(int type) const { return pairs[type] > 0. ? (pairs[type] + two_body[type] + three_body[type]) / pairs[type] : 1.; }
};

/**
 * @brief The norms of the two-body distributions per type of the measured pair (manual, eq:tbs_norms), from the correlated norms of `norm_iso_ob`.
 *
 * With C the norm of the correlated two-body part, the three-body parts are pp: 2(Z-2) C_pp + (Z-1) C_np, nn: 2(N-2) C_nn + (N-1) C_np,
 * np: 2N C_pp + 2Z C_nn + (A-2) C_np. In every channel it is (number of possible spectators) times 2 C_pp, 2 C_nn (each of the two nucleons can be the measured one) or C_np. They add up to 2(A-2)(C_pp + C_nn + C_np), as in pair_norm().
 * @param spec A and Z
 * @param s the settings
 * @return the norms
 * @throws lca::Error for A < 2
 */
PairNorms pair_norms(const NucleusSpec& spec, const options::Settings& s);
/** @brief As above for a nucleus that is there already. @param nuc the nucleus @param s its settings @return the norms @throws lca::Error for A < 2 or if s does not belong to nuc */
PairNorms pair_norms(const NucleusIso& nuc, const options::Settings& s);

/**
 * @brief The integrals of the distributions with a selection of the states of the correlated pair; the relations of pair_norms() hold for every selection.
 *        (Not for a selection of the measured pair: then the three-body integrals come from lca::SpectatorDensity.)
 * @param spec A and Z
 * @param s the settings
 * @param selection the selection
 * @return pairs = integral of the mean field, two_body, three_body, channels. They are not normalised by relative() but by that of the whole nucleus; fraction and
 *         triplet are not set
 * @throws lca::Error for A < 2
 */
PairNorms selected_integrals(const NucleusSpec& spec, const options::Settings& s, const lca::StateSelection& selection);
/** @brief As above for a nucleus that is there already. @param nuc the nucleus @param s its settings @param selection the selection @return the integrals @throws lca::Error for A < 2 or if s does not belong to nuc */
PairNorms selected_integrals(const NucleusIso& nuc, const options::Settings& s, const lca::StateSelection& selection);

/**
 * @brief Prints the integrals of the parts of one pair type, after the division by out.norm.
 * @param driver name of the driver for the label
 * @param norms the integrals (of the selection)
 * @param out what is written: type, norm, triplets
 * @param three_body the three-body part is in the file
 */
void print_pair_norms(const std::string& driver, const PairNorms& norms, const lca::PairOutput& out, bool three_body);

/**
 * @brief The header lines of a `tbmd_td` or `tbmd_rel` file that is not normalised: exact integrals of the parts, the norms and how to use them (also read by `lca.read_pair_distribution`).
 *
 * Two choices: one norm for the measured pair type, or one per triplet (measured pair + third nucleon), like the channels of `obmd`.
 * @param norms the norms
 * @param type 0 pp, 1 nn, 2 np
 * @param selected the integrals if only a selection of states is in the file (selected_integrals()), three_body = NaN if they are not known; the norms stay those of all states
 * @return the lines, without the leading "# "
 */
std::vector<std::string> norm_notes(const PairNorms& norms, int type, const PairNorms* selected = nullptr);

/**
 * @brief Build the nucleus with the selected pair type for the pair-based (two-body) operators.
 * @param spec A and Z
 * @param pairs pp, nn, np or all
 * @return the nucleus (pairs are made lazily)
 * @throws lca::Error for another pair type
 */
std::unique_ptr<Nucleus> make_pair_nucleus(const NucleusSpec& spec, const std::string& pairs);

/**
 * @brief As begin_run(), for the two-body drivers.
 * @param argc argument count (as left by start())
 * @param argv argument vector
 * @param spec the nucleus
 * @param run selection of pairs and settings
 */
void begin_pair_run(int argc, char** argv, const NucleusSpec& spec, const PairRun& run);

} // namespace driver

#endif
