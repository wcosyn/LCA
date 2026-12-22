/**
 * @file paths.h
 * @brief Locations of the Moshinsky data, its writable cache and the results directory.
 *
 * The drivers used to hard-code `../data/mosh` and `../results`, which forced running from `bin/` or `build/` and made
 * every run write new Moshinsky files into the tracked `data/mosh`. The locations are now read from environment variables
 * (defaults reproduce the old behaviour):
 *
 * | variable | meaning | default |
 * |---|---|---|
 * | `LCA_MOSH_DIR` | directory with the shipped Moshinsky brackets (`recmosh*.dat`), only read | `../data/mosh` |
 * | `LCA_CACHE_DIR` | directory where brackets are read first and new ones written | `$XDG_CACHE_HOME/lca/mosh`, else `$HOME/.cache/lca/mosh`, else `LCA_MOSH_DIR` |
 * | `LCA_RESULTS_DIR` | where `pairs` and `normob_iso` write their tables | `../results` |
 *
 * Set `LCA_CACHE_DIR` to a scratch directory to leave the tracked data untouched: brackets missing there are looked up in
 * `LCA_MOSH_DIR`, new ones are written to the cache only.
 */
#ifndef LCA_PATHS_H
#define LCA_PATHS_H

#include <cstdlib>
#include <string>

namespace paths {

/**
 * @brief Value of an environment variable, or a default if it is unset or empty.
 * @param name variable name
 * @param def default value
 * @return the value
 */
inline std::string env_or(const char* name, const std::string& def) {
    const char* v = std::getenv(name);
    return (v && *v) ? std::string(v) : def;
}

/** @brief Directory with the shipped Moshinsky brackets (`LCA_MOSH_DIR`, default `../data/mosh`). */
inline std::string mosh_dir() { return env_or("LCA_MOSH_DIR", "../data/mosh"); }

/**
 * @brief Writable Moshinsky cache, the directory handed to `Nucleus`.
 *
 * `LCA_CACHE_DIR` if set, else `$XDG_CACHE_HOME/lca/mosh`, else `$HOME/.cache/lca/mosh` (so ordinary runs no longer
 * modify the tracked `data/mosh`), else mosh_dir() when neither variable exists.
 */
inline std::string cache_dir() {
    const std::string explicit_dir = env_or("LCA_CACHE_DIR", "");
    if (!explicit_dir.empty()) return explicit_dir;
    const std::string xdg = env_or("XDG_CACHE_HOME", "");
    if (!xdg.empty()) return xdg + "/lca/mosh";
    const std::string home = env_or("HOME", "");
    if (!home.empty()) return home + "/.cache/lca/mosh";
    return mosh_dir();
}

/** @brief Output directory of the table-writing drivers (`LCA_RESULTS_DIR`, default `../results`). */
inline std::string results_dir() { return env_or("LCA_RESULTS_DIR", "../results"); }

/**
 * @brief Prepare the directories; call once in a driver before any `Nucleus` is constructed.
 *
 * Creates the cache directory if it does not exist, makes the shipped directory the read-only fallback of
 * `RecMosh` when it differs from the cache, and records the three locations in the provenance (if `provenance::init`
 * was called).
 * @throws std::runtime_error if the cache directory cannot be created
 */
void setup();

/**
 * @brief As setup(), with explicit directories instead of the environment variables (for callers that are not a driver); no results directory.
 * @param mosh directory with the shipped Moshinsky brackets
 * @param cache writable cache, created if missing
 */
void setup(const std::string& mosh, const std::string& cache);

} // namespace paths

#endif // LCA_PATHS_H
