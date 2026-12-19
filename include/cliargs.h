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
