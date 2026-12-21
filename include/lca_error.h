#ifndef LCA_ERROR_H
#define LCA_ERROR_H
/**
 * @file lca_error.h
 * @brief Error reporting of the library: exceptions instead of `exit()`.
 *
 * The library never terminates the process itself: unrecoverable conditions (out-of-range indices, files that cannot be
 * written, unconverged integrals, unsupported selections) throw lca::Error, so that tests can check them, the Python
 * wrapper can survive them and a batch job loses only the failed run. Drivers get a handler for uncaught exceptions from
 * lca::logger::init() (see install_terminate_handler()): it prints `[Error] <message>` and exits with status 1.
 */
#include <fstream>
#include <stdexcept>
#include <string>

namespace lca {

/** @brief Exception thrown by the library for errors that the calling code cannot fix itself. */
class Error : public std::runtime_error {
public:
    /** @param msg what went wrong (one line, no "[Error]" prefix) */
    explicit Error(const std::string& msg) : std::runtime_error(msg) {}
};

/**
 * @brief Open a file for writing.
 * @param f stream to open (a previous file is closed first)
 * @param path file name
 * @throws Error if the file cannot be opened (missing directory, no permission, ...)
 */
void open_out(std::ofstream& f, const std::string& path);

/**
 * @brief Flush and close an output file and check that everything was written.
 * @param f stream to close
 * @param path file name, for the message
 * @throws Error if any write failed (disk full, quota, ...)
 */
void close_out(std::ofstream& f, const std::string& path);

/**
 * @brief Make uncaught exceptions end the program with `[Error] <what()>` on stderr and exit status 1 (instead of the
 * default "terminate called after throwing ..." and abort). Called by lca::logger::init(); also covers exceptions
 * that leave an OpenMP region.
 */
void install_terminate_handler();

}
#endif
