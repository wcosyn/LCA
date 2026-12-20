/**
 * @file paths.cpp
 * @brief Implementation of paths::setup().
 */
#include "paths.h"
#include "recmosh.h"
#include "provenance.h"
#include <cerrno>
#include <stdexcept>
#include <sys/stat.h>

namespace paths {

/// create a directory and its missing parents (like mkdir -p)
static void make_dirs(const std::string& p) {
    std::string cur;
    for (size_t i = 0; i <= p.size(); i++) {
        if (i == p.size() || p[i] == '/') {
            if (!cur.empty() && mkdir(cur.c_str(), 0777) != 0 && errno != EEXIST)
                throw std::runtime_error("cannot create directory '" + cur + "'");
        }
        if (i < p.size()) cur += p[i];
    }
}

void setup() {
    const std::string data = mosh_dir(), cache = cache_dir();
    if (cache != data) {
        make_dirs(cache);
        RecMosh::setFallbackDir(data);
    }
    provenance::set("Moshinsky data directory", data);
    provenance::set("Moshinsky cache directory", cache);
    provenance::set("results directory", results_dir());
}

} // namespace paths
