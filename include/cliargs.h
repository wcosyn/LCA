#ifndef CLIARGS_H
#define CLIARGS_H
/**
 * @file cliargs.h
 * @brief Small header-only helpers to parse and validate the command line of the drivers in main/.
 *
 * All parse/check functions throw cli::Error with a message that names the offending argument;
 * the drivers wrap their argument handling in try { ... } catch (cli::Error&) and call cli::fail(),
 * which prints "[Error] ..." plus the usage line to std::cerr and exits with status 2.
 * Numbers are parsed strictly (the whole token must be a number; atoi("abc") == 0 is no longer accepted).
 */
#include <string>
#include "paths.h"
#include "log.h"
#include <vector>
#include <stdexcept>
#include <iostream>
#include <cstdlib>
#include <cerrno>
#include <cmath>
#include <filesystem>
#include <system_error>
#include <map>
#include "options.h"
#include "relative_selection.h"

namespace cli {

/**
 * @brief Exception thrown by all parse/check helpers; the message names the offending argument.
 */
struct Error : public std::runtime_error {
    /** @param m message shown after "[Error]" by fail() */
    explicit Error(const std::string& m) : std::runtime_error(m) {}
};

/**
 * @brief Parse a strict integer in [lo, hi].
 * @param s token to parse (the whole token must be an integer)
 * @param what name of the argument, used in the error message
 * @param lo smallest allowed value
 * @param hi largest allowed value
 * @return the parsed value
 * @throws Error if s is not an integer or lies outside [lo, hi]
 */
inline int parse_int(const std::string& s, const std::string& what, int lo, int hi) {
    char* end = nullptr;
    errno = 0;
    const long v = std::strtol(s.c_str(), &end, 10);
    if (s.empty() || *end != '\0' || errno == ERANGE) throw Error(what + ": '" + s + "' is not an integer");
    if (v < lo || v > hi) throw Error(what + ": " + s + " is outside the allowed range [" + std::to_string(lo) + ", " + std::to_string(hi) + "]");
    return int(v);
}

/**
 * @brief Parse a finite real number in [lo, hi].
 * @param s token to parse (the whole token must be a number)
 * @param what name of the argument, used in the error message
 * @param lo smallest allowed value
 * @param hi largest allowed value
 * @return the parsed value
 * @throws Error if s is not a finite number or lies outside [lo, hi]
 */
inline double parse_double(const std::string& s, const std::string& what, double lo, double hi) {
    char* end = nullptr;
    errno = 0;
    const double v = std::strtod(s.c_str(), &end);
    if (s.empty() || *end != '\0' || errno == ERANGE || !std::isfinite(v)) throw Error(what + ": '" + s + "' is not a number");
    if (v < lo || v > hi) throw Error(what + ": " + s + " is outside the allowed range [" + std::to_string(lo) + ", " + std::to_string(hi) + "]");
    return v;
}

/**
 * @brief Match a token against a list of allowed words.
 * @param s token to match
 * @param what name of the argument, used in the error message
 * @param choices allowed words
 * @return index of the matching word in choices
 * @throws Error if s is not in choices (the message lists the choices)
 */
inline int parse_choice(const std::string& s, const std::string& what, const std::vector<std::string>& choices) {
    std::string list;
    for (size_t i = 0; i < choices.size(); ++i) {
        if (s == choices[i]) return int(i);
        list += (i ? "|" : "") + choices[i];
    }
    throw Error(what + ": '" + s + "' is not one of " + list);
}

/**
 * @brief Parse the central-correlation switch as the legacy `hard` flag.
 * @param s "1", "hard", "hardcore" (hard core) or "0", "soft", "vmc", "VMC" (VMC fit)
 * @param what name of the argument, used in the error message
 * @return true for the hard-core correlation, false for VMC
 * @throws Error if s is none of the accepted words
 */
inline bool parse_hard(const std::string& s, const std::string& what = "hard") {
    if (s == "1" || s == "hard" || s == "hardcore") return true;
    if (s == "0" || s == "soft" || s == "vmc" || s == "VMC") return false;
    throw Error(what + ": '" + s + "' is not one of 1|hard|hardcore (standard) or 0|soft|vmc (VMC)");
}

/**
 * @brief Parse the key=value options that follow the positional arguments.
 * @param argv command-line argument vector
 * @param first index of the first key=value token
 * @param argc number of command-line arguments
 * @param allowed the accepted keys
 * @return map key -> value (still as text)
 * A leading `--` is accepted (`--a=45` is `a=45`).
 * @throws Error for a token without '=', an unknown key or a key given twice
 */
inline std::map<std::string, std::string> parse_keyvalues(char** argv, int first, int argc, const std::vector<std::string>& allowed) {
    std::map<std::string, std::string> m;
    for (int i = first; i < argc; ++i) {
        std::string t = argv[i];
        if (t.compare(0, 2, "--") == 0) t = t.substr(2); // --key=value is the same as key=value
        const size_t eq = t.find('=');
        if (eq == std::string::npos || eq == 0) throw Error("option '" + std::string(argv[i]) + "' is not of the form key=value");
        const std::string k = t.substr(0, eq);
        bool ok = false; std::string list;
        for (size_t j = 0; j < allowed.size(); ++j) { ok = ok || allowed[j] == k; list += (j ? ", " : "") + allowed[j]; }
        if (!ok) throw Error("unknown option '" + k + "'; allowed: " + list);
        if (m.count(k)) throw Error("option '" + k + "' given twice");
        m[k] = t.substr(eq + 1);
    }
    return m;
}

/**
 * @brief Like parse_hard() but returning the options::Central enum; accepts the same words.
 * @param s token to parse
 * @param what name of the argument, used in the error message
 * @return options::Central::HardCore or options::Central::VMC
 * @throws Error if s is none of the accepted words
 */
inline options::Central parse_central(const std::string& s, const std::string& what = "central correlation") {
    try { return options::parse_central(s); } catch (std::invalid_argument& e) { throw Error(what + ": " + e.what()); }
}
/**
 * @brief Parse an output layout with a CLI error.
 * @param s legacy|tree
 * @param what name of the argument for the error message
 * @return the layout
 * @throws Error if not accepted
 */
inline options::Layout parse_layout(const std::string& s, const std::string& what = "layout") {
    try { return options::parse_layout(s); } catch (std::invalid_argument& e) { throw Error(what + ": " + e.what()); }
}
/**
 * @brief Parse the correlations= option ("all" or a comma separated subset of central,tensor,spinisospin).
 * @param s token to parse
 * @param what name of the argument, used in the error message
 * @return the selected correlation operators
 * @throws Error if the list is malformed
 */
inline options::Correlations parse_correlations(const std::string& s, const std::string& what = "correlations") {
    try { return options::parse_correlations(s); } catch (std::invalid_argument& e) { throw Error(what + ": " + e.what()); }
}

/**
 * @brief Optional run parameters shared by obmd/obwd.
 *
 * Given either as the legacy positional pair `a b`, or as key=value options a=, b=, qmax=, correlations=
 * (any order). Defaults: a=45, b=25 (hbar omega = a A^-1/3 - b A^-2/3 MeV), qmax=18, correlations=all.
 */
using RunOptions = options::Settings; ///< the parsed run parameters are an options::Settings (central is set by the driver from its own argument)
/**
 * @brief Take over the run parameters from the key=value options; other keys are ignored.
 * @param m the options, from parse_keyvalues()
 * @param r the parameters, those without option keep their value
 * @param approximate_cm allow cm=yes with meanfield=ws (lca::OscillatorReference, lca::MeanField::centre_of_mass)
 * @throws Error on a malformed or out-of-range value
 */
inline void apply_run_options(const std::map<std::string, std::string>& m, RunOptions& r, bool approximate_cm = false) {
    std::map<std::string, std::string>::const_iterator it;
    if ((it = m.find("central")) != m.end()) r.central = parse_central(it->second);
    if ((it = m.find("a")) != m.end()) r.a = parse_double(it->second, "a", 1e-6, 1e3);
    if ((it = m.find("b")) != m.end())
        r.b = parse_double(it->second, "b", -1e3, 1e3);
    if ((it = m.find("qmax")) != m.end()) r.qmax = parse_int(it->second, "qmax", 1, 30);
    if ((it = m.find("correlations")) != m.end()) r.corr = parse_correlations(it->second);
    if ((it = m.find("layout")) != m.end()) r.layout = parse_layout(it->second);
    if ((it = m.find("meanfield")) != m.end()) {
        try {
            r.mean_field = options::parse_mean_field(it->second);
        } catch (const std::invalid_argument& e) { throw Error(std::string("meanfield: ") + e.what()); }
    }
    if ((it = m.find("quanta")) != m.end()) r.quanta = parse_int(it->second, "quanta", 1, 30);
    if (r.quanta > 0 && r.mean_field == options::MeanField::Oscillator) throw Error("quanta= is the size of the expansion of the Woods-Saxon functions, it needs meanfield=ws");
    if (r.mean_field == options::MeanField::WoodsSaxon && r.layout == options::Layout::Legacy) throw Error("meanfield=ws needs layout=tree, the old file names have no place for it");
    if ((it = m.find("cm")) != m.end()) {
        parse_choice(it->second, "cm", {"no", "yes"});
        r.cm = it->second == "yes";
    }
    if (r.cm && r.mean_field != options::MeanField::Oscillator && !approximate_cm)
        throw Error("cm=yes is here only for meanfield=ho: the motion of the centre of mass does not factorise for other functions (radius, kinenergy, obmd, obdens, tbmd_td and spectral have own methods)");
    if (r.cm && r.layout == options::Layout::Legacy) throw Error("cm=yes needs layout=tree, the old file names have no place for it");
    if ((it = m.find("kmax")) != m.end()) r.grid.kmax = parse_double(it->second, "kmax", 1e-3, options::Grid::K_LIMIT);
    if ((it = m.find("kstep")) != m.end()) r.grid.kstep = parse_double(it->second, "kstep", 1e-3, options::Grid::K_LIMIT);
    if ((it = m.find("rmax")) != m.end()) r.grid.rmax = parse_double(it->second, "rmax", 1e-3, options::Grid::R_LIMIT);
    if ((it = m.find("rstep")) != m.end()) r.grid.rstep = parse_double(it->second, "rstep", 1e-3, options::Grid::R_LIMIT);
}

/**
 * @brief Take over the selection of pair states from the key=value options nA, lA, nB, lB, S, T; other keys are ignored.
 * @param m the options, from parse_keyvalues()
 * @param selection the selection, numbers without option keep their value
 * @throws Error on a malformed or out-of-range value
 */
inline void apply_selection(const std::map<std::string, std::string>& m, lca::StateSelection& selection) {
    const std::map<std::string, int*> numbers = {{"nA", &selection.nA}, {"lA", &selection.lA}, {"nB", &selection.nB}, {"lB", &selection.lB}, {"S", &selection.S}, {"T", &selection.T}};
    for (const auto& option : m) {
        const auto number = numbers.find(option.first);
        if (number != numbers.end()) *number->second = parse_int(option.second, option.first, -1, option.first == "S" || option.first == "T" ? 1 : 30);
    }
}

/**
 * @brief Parse the optional run parameters at the end of a driver command line.
 * @param argv command-line argument vector
 * @param first index of the first optional token (may equal argc: all defaults)
 * @param argc number of command-line arguments
 * @param grid_keys options for the grids that the driver has: {"kmax", "kstep"} for `obmd`, also "rmax", "rstep" for `obwd`; the others reject them
 * @param[out] selection receives the options nA, lA, nB, lB, S, T; nullptr: the driver does not have them
 * @param[out] shells receives the option shells=no|yes|pairs; nullptr: the driver does not have it
 * @param approximate_cm allow cm=yes with meanfield=ws (lca::OscillatorReference, lca::MeanField::centre_of_mass)
 * @return the parameters, defaults filled in (check the grids with check_grid())
 * @throws Error on a malformed, unknown, repeated or out-of-range option
 */
inline RunOptions parse_run_options(char** argv, int first, int argc, const std::vector<std::string>& grid_keys = {}, lca::StateSelection* selection = nullptr,
                                    std::string* shells = nullptr, bool approximate_cm = false) {
    RunOptions r;
    if (first >= argc) return r;
    std::string t = argv[first];
    if (t.find('=') == std::string::npos) { // legacy: a b
        if (argc - first != 2) throw Error("give either both a and b, or key=value options (a=, b=, qmax=, correlations=, layout=, meanfield=)");
        r.a = parse_double(argv[first], "a", 1e-6, 1e3);
        r.b = parse_double(argv[first + 1], "b", -1e3, 1e3);
        return r;
    }
    std::vector<std::string> allowed = {"a", "b", "qmax", "correlations", "layout", "meanfield", "quanta", "cm"};
    allowed.insert(allowed.end(), grid_keys.begin(), grid_keys.end());
    if (selection) allowed.insert(allowed.end(), {"nA", "lA", "nB", "lB", "S", "T"});
    if (shells)
        allowed.push_back("shells");
    const std::map<std::string, std::string> m = parse_keyvalues(argv, first, argc, allowed);
    apply_run_options(m, r, approximate_cm);
    if (shells && m.count("shells")) {
        *shells = m.at("shells");
        parse_choice(*shells, "shells", {"no", "yes", "pairs"});
        if (*shells != "no" && r.layout == options::Layout::Legacy)
            throw Error("shells=" + *shells + " needs layout=tree");
    }
    if (selection) {
        apply_selection(m, *selection);
        if (r.cm && r.mean_field != options::MeanField::Oscillator && selection->any()) throw Error("cm=yes with meanfield=ws: the correction is known for the sum over all pair states only, not for a selection");
        if (r.layout == options::Layout::Legacy && (selection->S >= 0 || selection->T >= 0)) throw Error("the file names of layout=legacy have no place for a selection of S and T, use layout=tree");
    }
    return r;
}

/**
 * @brief Check the grids before the calculation starts.
 * @param grid the grids
 * @param A mass number
 * @param wigner also the grid of the radius
 * @throws Error for a step larger than the range or too many points
 */
inline void check_grid(const options::Grid& grid, int A, bool wigner) {
    try {
        grid.k();
        if (wigner) grid.r(A);
    } catch (const std::invalid_argument& e) { throw Error(e.what()); }
}

/**
 * @brief Check the radii of the density (`obdens`) before the calculation starts.
 * @param grid the grids
 * @throws Error for a step larger than the range or too many points
 */
inline void check_density_grid(const options::Grid& grid) {
    try {
        grid.density_r();
    } catch (const std::invalid_argument& e) { throw Error(e.what()); }
}

/**
 * @brief Accept the central correlation as `central=hardcore|vmc` (or `--central=...`) instead of the positional argument.
 *
 * The drivers `obmd`, `obwd` and `kinenergy` take the central correlation as a positional argument (`slot`). If a token
 * `central=<value>` is present anywhere after the program name, it is removed and its value put into that slot (the tokens after
 * it move one place to the right), so that the positional parser that follows sees the usual layout and the argument count does not
 * change. In that case the positional central argument must be left out.
 * @param argc number of command-line arguments
 * @param argv command-line argument vector (the pointers are rearranged, the strings stay)
 * @param slot index of the positional central argument
 * @return true if the key was given
 * @throws Error if the key is given twice, or the key is the only token while a positional argument would be missing (argc <= slot - 1)
 */
inline bool take_central_key(int argc, char** argv, int slot) {
    int found = -1;
    for (int i = 1; i < argc; ++i) {
        const std::string t = argv[i];
        if (t.compare(0, 8, "central=") == 0 || t.compare(0, 10, "--central=") == 0) {
            if (found >= 0) throw Error("option 'central' given twice");
            found = i;
        }
    }
    if (found < 0) return false;
    char* value = argv[found] + std::string(argv[found]).find('=') + 1;
    for (int i = found; i + 1 < argc; ++i) argv[i] = argv[i + 1]; // remove the token
    const int last = argc - 1;                                    // the vector is one shorter now: indices 1 .. last-1
    if (slot > last) throw Error("central= given but the positional arguments before it are missing");
    for (int i = last; i > slot; --i) argv[i] = argv[i - 1];      // make room at the slot
    argv[slot] = value;
    return true;
}

/**
 * @brief Take an option that only one driver has out of the command line.
 * @param argc number of command-line arguments, one less if the option is there
 * @param argv command-line argument vector (the pointers are rearranged)
 * @param key name of the option, written key=value or --key=value
 * @param[out] value the value, unchanged without the option
 * @return true if the option was there
 * @throws Error if the option is given twice or is empty
 */
inline bool take_value(int& argc, char** argv, const std::string& key, std::string& value) {
    int found = 0;
    for (int i = 1; i < argc; ++i) {
        const std::string t = argv[i];
        for (const std::string& start : {key + "=", "--" + key + "="}) {
            if (t.compare(0, start.size(), start) != 0) continue;
            if (++found > 1) throw Error("option '" + key + "' given twice");
            value = t.substr(start.size());
            if (value.empty()) throw Error("option '" + key + "' has no value");
            for (int j = i; j + 1 < argc; ++j) argv[j] = argv[j + 1];
            --argc;
            --i;
            break;
        }
    }
    return found > 0;
}

/**
 * @brief Take an option yes|no that only one driver has out of the command line, see take_value().
 * @param argc number of command-line arguments, one less if the option is there
 * @param argv command-line argument vector (the pointers are rearranged)
 * @param key name of the option, written key=yes or --key=yes
 * @return true for yes, false for no or without the option
 * @throws Error if the option is given twice or has another value
 */
inline bool take_switch(int& argc, char** argv, const std::string& key) {
    std::string value;
    if (!take_value(argc, argv, key, value)) return false;
    parse_choice(value, key, {"no", "yes"});
    return value == "yes";
}

/**
 * @brief Check that (A, Z) is a physical nucleus: A >= 1, 0 <= Z <= A.
 * @param A mass number
 * @param Z proton number
 * @throws Error if the condition is violated
 */
inline void check_nucleus(int A, int Z) {
    if (A < 1) throw Error("A must be >= 1");
    if (Z < 0 || Z > A) throw Error("Z = " + std::to_string(Z) + " must satisfy 0 <= Z <= A = " + std::to_string(A));
}

/**
 * @brief Check a nucleus name that goes into output file names: non-empty, no path separators or whitespace.
 * @param s the name
 * @param what name of the argument, used in the error message
 * @return s, unchanged
 * @throws Error if the name is invalid
 */
inline std::string check_name(const std::string& s, const std::string& what = "nucleus name") {
    if (s.empty() || s.find_first_of("/\\ \t") != std::string::npos) throw Error(what + ": '" + s + "' must be non-empty without '/' or whitespace");
    return s;
}

/**
 * @brief Test whether a path is an existing directory.
 * @param p path
 * @return true if p exists and is a directory
 */
inline bool dir_exists(const std::string& p) {
    std::error_code ec;
    return std::filesystem::is_directory(p, ec);
}

/**
 * @brief Require an existing directory.
 * @param p path
 * @param what name of the argument, used in the error message
 * @param hint optional advice appended to the message
 * @throws Error if p is not a directory
 */
inline void check_dir(const std::string& p, const std::string& what, const std::string& hint = "") {
    if (!dir_exists(p)) throw Error(what + ": directory '" + p + "' does not exist" + (hint.empty() ? "" : " (" + hint + ")"));
}

/**
 * @brief Require the directory with the shipped Moshinsky brackets.
 * @param p path (default paths::mosh_dir(): `LCA_MOSH_DIR` or `../data/mosh`)
 * @throws Error if it does not exist
 */
inline void check_data_dir(const std::string& p = paths::mosh_dir()) {
    check_dir(p, "Moshinsky data", "run from a directory such that ../data/mosh resolves, e.g. bin/, or set LCA_MOSH_DIR");
}

/**
 * @brief Check the number of positional arguments.
 * @param argc argc as passed to main() (the program name is not counted)
 * @param minargs minimum number of arguments
 * @param maxargs maximum number of arguments
 * @throws Error if outside [minargs, maxargs]
 */
inline void check_argc(int argc, int minargs, int maxargs) {
    const int n = argc - 1;
    if (n < minargs) throw Error("expected at least " + std::to_string(minargs) + " arguments, got " + std::to_string(n));
    if (n > maxargs) throw Error("expected at most " + std::to_string(maxargs) + " arguments, got " + std::to_string(n));
}

/**
 * @brief Report a command-line error and terminate.
 *
 * Prints "[Error] <message>" and the usage line to std::cerr, then exits with status 2.
 * @param e the error caught in the driver
 * @param usage usage line of the driver
 */
[[noreturn]] inline void fail(const Error& e, const std::string& usage) {
    std::cerr << "[Error] " << e.what() << std::endl << "usage: " << usage << std::endl << lca::logger::usage() << std::endl;
    std::exit(2);
}

} // namespace cli
#endif
