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
#include <vector>
#include <stdexcept>
#include <iostream>
#include <cstdlib>
#include <cerrno>
#include <cmath>
#include <sys/stat.h>
#include <map>
#include "options.h"

namespace cli {

struct Error : public std::runtime_error {
    explicit Error(const std::string& m) : std::runtime_error(m) {}
};

/// integer in [lo, hi]; `what` names the argument in the error message
inline int parse_int(const std::string& s, const std::string& what, int lo, int hi) {
    char* end = 0; errno = 0;
    const long v = std::strtol(s.c_str(), &end, 10);
    if (s.empty() || *end != '\0' || errno == ERANGE) throw Error(what + ": '" + s + "' is not an integer");
    if (v < lo || v > hi) throw Error(what + ": " + s + " is outside the allowed range [" + std::to_string(lo) + ", " + std::to_string(hi) + "]");
    return int(v);
}

/// finite real number in [lo, hi]
inline double parse_double(const std::string& s, const std::string& what, double lo, double hi) {
    char* end = 0; errno = 0;
    const double v = std::strtod(s.c_str(), &end);
    if (s.empty() || *end != '\0' || errno == ERANGE || !std::isfinite(v)) throw Error(what + ": '" + s + "' is not a number");
    if (v < lo || v > hi) throw Error(what + ": " + s + " is outside the allowed range [" + std::to_string(lo) + ", " + std::to_string(hi) + "]");
    return v;
}

/// one of the given words; returns its index
inline int parse_choice(const std::string& s, const std::string& what, const std::vector<std::string>& choices) {
    std::string list;
    for (size_t i = 0; i < choices.size(); ++i) {
        if (s == choices[i]) return int(i);
        list += (i ? "|" : "") + choices[i];
    }
    throw Error(what + ": '" + s + "' is not one of " + list);
}

/// central correlation: hard-core ("1", "hard", "hardcore") or VMC ("0", "soft", "vmc"); returns the `hard` flag
inline bool parse_hard(const std::string& s, const std::string& what = "hard") {
    if (s == "1" || s == "hard" || s == "hardcore") return true;
    if (s == "0" || s == "soft" || s == "vmc" || s == "VMC") return false;
    throw Error(what + ": '" + s + "' is not one of 1|hard|hardcore (standard) or 0|soft|vmc (VMC)");
}

/// key=value options after the positional arguments. Allowed keys are listed in `allowed`;
/// a duplicate or unknown key is an error. Returns the map key -> value.
inline std::map<std::string, std::string> parse_keyvalues(char** argv, int first, int argc, const std::vector<std::string>& allowed) {
    std::map<std::string, std::string> m;
    for (int i = first; i < argc; ++i) {
        const std::string t = argv[i];
        const size_t eq = t.find('=');
        if (eq == std::string::npos || eq == 0) throw Error("option '" + t + "' is not of the form key=value");
        const std::string k = t.substr(0, eq);
        bool ok = false; std::string list;
        for (size_t j = 0; j < allowed.size(); ++j) { ok = ok || allowed[j] == k; list += (j ? ", " : "") + allowed[j]; }
        if (!ok) throw Error("unknown option '" + k + "'; allowed: " + list);
        if (m.count(k)) throw Error("option '" + k + "' given twice");
        m[k] = t.substr(eq + 1);
    }
    return m;
}

/// like parse_hard but returning the enum; accepts the same words
inline options::Central parse_central(const std::string& s, const std::string& what = "central correlation") {
    try { return options::parse_central(s); } catch (std::invalid_argument& e) { throw Error(what + ": " + e.what()); }
}
inline options::Correlations parse_correlations(const std::string& s, const std::string& what = "correlations") {
    try { return options::parse_correlations(s); } catch (std::invalid_argument& e) { throw Error(what + ": " + e.what()); }
}

/// optional run parameters shared by obmd/obwd: either the legacy positional pair `a b`, or key=value
/// options a=, b=, qmax=, correlations= (any order). Defaults: a=45, b=25 (hbar omega = a A^-1/3 - b A^-2/3 MeV),
/// qmax=10, correlations=all.
struct RunOptions {
    double a = 45., b = 25.;
    int qmax = 10;
    options::Correlations corr;
};
inline RunOptions parse_run_options(char** argv, int first, int argc) {
    RunOptions r;
    if (first >= argc) return r;
    std::string t = argv[first];
    if (t.find('=') == std::string::npos) { // legacy: a b
        if (argc - first != 2) throw Error("give either both a and b, or key=value options (a=, b=, qmax=, correlations=)");
        r.a = parse_double(argv[first], "a", 1e-6, 1e3);
        r.b = parse_double(argv[first + 1], "b", 0., 1e3);
        return r;
    }
    const std::map<std::string, std::string> m = parse_keyvalues(argv, first, argc, {"a", "b", "qmax", "correlations"});
    std::map<std::string, std::string>::const_iterator it;
    if ((it = m.find("a")) != m.end()) r.a = parse_double(it->second, "a", 1e-6, 1e3);
    if ((it = m.find("b")) != m.end()) r.b = parse_double(it->second, "b", 0., 1e3);
    if ((it = m.find("qmax")) != m.end()) r.qmax = parse_int(it->second, "qmax", 1, 30);
    if ((it = m.find("correlations")) != m.end()) r.corr = parse_correlations(it->second);
    return r;
}

/// physical nucleus: A >= 1, 0 <= Z <= A
inline void check_nucleus(int A, int Z) {
    if (A < 1) throw Error("A must be >= 1");
    if (Z < 0 || Z > A) throw Error("Z = " + std::to_string(Z) + " must satisfy 0 <= Z <= A = " + std::to_string(A));
}

/// the name goes into output file names: non-empty, no path separators or whitespace
inline std::string check_name(const std::string& s, const std::string& what = "nucleus name") {
    if (s.empty() || s.find_first_of("/\\ \t") != std::string::npos) throw Error(what + ": '" + s + "' must be non-empty without '/' or whitespace");
    return s;
}

inline bool dir_exists(const std::string& p) {
    struct stat st;
    return stat(p.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}

inline void check_dir(const std::string& p, const std::string& what, const std::string& hint = "") {
    if (!dir_exists(p)) throw Error(what + ": directory '" + p + "' does not exist" + (hint.empty() ? "" : " (" + hint + ")"));
}

/// the Moshinsky cache; the drivers use the hard-coded relative path
inline void check_data_dir(const std::string& p = "../data/mosh") {
    check_dir(p, "Moshinsky data", "run from a directory such that ../data/mosh resolves, e.g. bin/");
}

inline void check_argc(int argc, int minargs, int maxargs) {
    const int n = argc - 1;
    if (n < minargs) throw Error("expected at least " + std::to_string(minargs) + " arguments, got " + std::to_string(n));
    if (n > maxargs) throw Error("expected at most " + std::to_string(maxargs) + " arguments, got " + std::to_string(n));
}

[[noreturn]] inline void fail(const Error& e, const std::string& usage) {
    std::cerr << "[Error] " << e.what() << std::endl << "usage: " << usage << std::endl;
    std::exit(2);
}

} // namespace cli
#endif
