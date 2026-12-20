/**
 * @file log.h
 * @brief Verbosity-controlled console messages of the library.
 *
 * The library used to print a great deal of internal state unconditionally (progress counters, object construction and
 * destruction, "done by thread i/n"). All of it now goes through two streams:
 *
 * | stream | shown at | content |
 * |---|---|---|
 * | `lca::logger::info()` | normal (default) and verbose | result summaries: integrals, "written to file ..." |
 * | `lca::logger::debug()` | verbose only | progress and internal state |
 *
 * Levels: `quiet` (0, no library messages), `normal` (1, the default), `verbose` (2). The level is set by
 * `lca::logger::init(argc, argv)`, which every driver calls first: it removes the flags `-v` / `--verbose` and `-q` /
 * `--quiet` from the argument list (so the positional parsing never sees them), or by the environment variable
 * `LCA_VERBOSE=0|1|2`. A flag wins over the environment. Errors and warnings (`std::cerr`) are never suppressed, and the drivers' own
 * result output is not affected by the level.
 *
 * The streams are safe to use from OpenMP threads: a disabled stream is a per-thread null stream.
 */
#ifndef LCA_LOG_H
#define LCA_LOG_H

#include <ostream>

namespace lca {
namespace logger {

/** @brief Verbosity levels. */
enum Level { quiet = 0, normal = 1, verbose = 2 };

/**
 * @brief Current level. On first use it is taken from `LCA_VERBOSE` (0, 1 or 2; anything else: normal).
 * @return the level
 */
int level();

/**
 * @brief Set the level.
 * @param l one of Level (clamped to 0..2)
 */
void set_level(int l);

/**
 * @brief Handle the verbosity flags of a driver.
 *
 * Removes `-v`, `--verbose`, `-q`, `--quiet` from argv (argc is decreased accordingly, argv stays null-terminated) and
 * sets the level (the last flag wins). Call once at the start of main().
 * @param argc argument count, updated
 * @param argv argument vector, updated in place
 */
void init(int& argc, char** argv);

/**
 * @brief Stream for result summaries (std::cout at normal and verbose level, a null stream at quiet).
 * @return the stream
 */
std::ostream& info();

/**
 * @brief Stream for progress and internal state (std::cout at verbose level, a null stream otherwise).
 * @return the stream
 */
std::ostream& debug();

/** @brief Description of the flags, for usage messages. */
const char* usage();

} // namespace logger
} // namespace lca

#endif // LCA_LOG_H
