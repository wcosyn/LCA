/**
 * @file paths.cpp
 * @brief Implementation of paths::setup().
 */
#include "paths.h"
#include "recmosh.h"
#include "provenance.h"
#include <filesystem>
#include <stdexcept>
#include <system_error>

namespace paths {

/// create a directory and its missing parents (like mkdir -p)
static void make_dirs(const std::string& p) {
    std::error_code ec;
    std::filesystem::create_directories(p, ec);
    if (ec) throw std::runtime_error("cannot create directory '" + p + "': " + ec.message());
}

void setup() {
    setup(mosh_dir(), cache_dir());
    provenance::set("results directory", results_dir());
}

void setup(const std::string& data, const std::string& cache) {
    if (cache != data) {
        make_dirs(cache);
        RecMosh::setFallbackDir(data);
    }
    provenance::set("Moshinsky data directory", data);
    provenance::set("Moshinsky cache directory", cache);
}

} // namespace paths
