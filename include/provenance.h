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
 * Programs that write tables without a header (norms.dat) use provenance::write_sidecar().
 */
#include <string>

namespace provenance {

/// remember the executable name and the full command line
void init(int argc, char** argv);

/// record a resolved parameter (later calls with the same key overwrite)
void set(const std::string& key, const std::string& value);
void set(const std::string& key, double value);
void set(const std::string& key, int value);
void set(const std::string& key, bool value);
inline void set(const std::string& key, const char* value) { set(key, std::string(value)); }

/// "# ..." lines (each terminated by a newline): command line, parameters, version, host, date, threads
std::string header();

/// write header() to `<file>.provenance` (for outputs that must stay free of comment lines)
void write_sidecar(const std::string& file);

/// "<describe> (<clean|dirty>)", e.g. "a735fed (clean)"
std::string version();

/// forget everything recorded (for tests)
void reset();

}
#endif
