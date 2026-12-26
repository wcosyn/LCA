#ifndef PROVENANCE_H
#define PROVENANCE_H
/**
 * @file provenance.h
 * @brief Records how an output file was produced: command line, resolved parameters, code version.
 *
 * A driver calls provenance::init(argc, argv) first and provenance::set("name", value) for every resolved
 * parameter (after argument checking, so defaults are filled in). Output writers then put
 * provenance::header() at the top of each file: every line starts with "# " so that existing readers
 * (which skip '#' lines) keep working. The git commit, branch and clean/dirty state of the *compiled*
 * sources are generated at build time (cmake/GitVersion.cmake), not looked up at run time.
 * Programs that write tables without a header (norms.dat) use provenance::write_sidecar(), which also writes a machine-readable `.provenance.json`; `obmd` (iso) and `obwd` write one `.provenance.json` per run with provenance::write_json().
 * Every driver understands `--version` (provenance::handle_version()). A dirty build records the SHA1 of the tracked diff and the changed files.
 */
#include <string>
#include "options.h"

namespace provenance {

/**
 * @brief Remember the executable name and the full command line.
 * @param argc argument count of main()
 * @param argv argument vector of main()
 */
void init(int argc, char** argv);

/**
 * @brief Record a resolved parameter; a later call with the same key overwrites.
 * @param key parameter name
 * @param value its value (overloads for text, double, int, bool and C strings)
 */
void set(const std::string& key, const std::string& value);
/** @overload */
void set(const std::string& key, double value);
/** @overload */
void set(const std::string& key, int value);
/** @overload */
void set(const std::string& key, bool value);
/** @overload */
inline void set(const std::string& key, const char* value) { set(key, std::string(value)); }

/**
 * @brief Record all run settings: keys `central correlation function`, `correlations`, `a`, `b` (a driver calls this
 * instead of setting them one by one, so the provenance always matches the Settings object the calculation was run with).
 * `qmax` is not one of them: only `tbmd_rel_triplets` still uses it and sets it itself.
 * @param s the settings
 */
void set_settings(const options::Settings& s);

/**
 * @brief Header block for an output file.
 * @return "# ..." lines, each terminated by a newline: command line, parameters, version, host, date, threads;
 * in a container also its name, from the environment variable `LCA_CONTAINER`
 */
std::string header();

/**
 * @brief The same information as header(), as a JSON object (keys: command, parameters, code, build, run).
 * @return JSON text terminated by a newline
 */
std::string json();

/**
 * @brief Print the code version and exit if the only argument is `--version` (or `-V`); otherwise do nothing.
 *
 * Call first in main(), before any argument checking.
 * @param argc argument count of main()
 * @param argv argument vector of main()
 */
void handle_version(int argc, char** argv);

/**
 * @brief Write header() to `<file>.provenance` and json() to `<file>.provenance.json`, for outputs that must stay free of comment lines.
 * @param file path of the output the sidecar belongs to
 */
void write_sidecar(const std::string& file);

/**
 * @brief Write only the machine-readable json() to `<file>.provenance.json`.
 * Used by the drivers that write several output files per run, each already carrying the `# provenance:` header
 * (obmd, obwd): one JSON file per run, named after the run, not one per output file.
 * @param file path stem of the JSON file (".provenance.json" is appended)
 */
void write_json(const std::string& file);

/**
 * @brief Code version baked in at build time.
 * @return "<describe> (<clean|dirty>)", e.g. "a735fed (clean)"
 */
std::string version();

/** @brief Forget everything recorded (for tests). */
void reset();

}
#endif
