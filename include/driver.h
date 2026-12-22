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
#include <memory>
#include <string>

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
 * @param spec A and Z
 * @return the nucleus (pairs are made lazily)
 */
std::unique_ptr<NucleusIso> make_nucleus(const NucleusSpec& spec);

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

/** @brief Selection of pairs of the two-body drivers (`tbmd_rel`, `tbmd_td`), -1 = all. */
struct PairSelection {
    std::string pairs = "all"; ///< pp, nn, np or all
    int nA = -1; ///< relative n of the bra of the correlated pair
    int lA = -1; ///< relative l of the bra of the correlated pair
    int nB = -1; ///< relative n of the ket of the correlated pair
    int lB = -1; ///< relative l of the ket of the correlated pair
    int S = -1;  ///< total spin of the tagged pair (the one the operator acts on)
    int T = -1;  ///< total isospin of the tagged pair
};

/**
 * @brief Parse the options of the two-body drivers: `pairs=all|pp|nn|np` and, if `quantum_numbers`, `nA= lA= nB= lB= S= T=`.
 * @param argv argument vector
 * @param first index of the first option
 * @param argc argument count
 * @param quantum_numbers accept the selection of quantum numbers
 * @return the selection
 * @throws cli::Error for an unknown key or a bad value
 */
PairSelection parse_pair_selection(char** argv, int first, int argc, bool quantum_numbers);

/**
 * @brief Build the nucleus with the selected pair type for the pair-based (two-body) operators.
 * @param spec A and Z
 * @param pairs pp, nn, np or all
 * @return the nucleus (pairs are made lazily)
 * @throws lca::Error for another pair type
 */
std::unique_ptr<Nucleus> make_pair_nucleus(const NucleusSpec& spec, const std::string& pairs);

/**
 * @brief Set up the tables of momentum-space wave functions that the two-body distributions use (a = 45, b = 25, step 0.05 fm^-1).
 * @param A mass number
 */
void setup_wavefunctions(int A);

/**
 * @brief As begin_run(), for the two-body drivers: these use fixed parameters (hard core, all correlations, a = 45, b = 25).
 * @param argc argument count (as left by start())
 * @param argv argument vector
 * @param spec the nucleus
 * @param sel the selection of pairs
 */
void begin_pair_run(int argc, char** argv, const NucleusSpec& spec, const PairSelection& sel);

} // namespace driver

#endif
