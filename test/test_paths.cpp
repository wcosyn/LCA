// Test of the configurable data locations (include/paths.h, paths::setup, RecMosh fallback directory).
//
//  - defaults and the environment overrides LCA_MOSH_DIR, LCA_CACHE_DIR (defaults to the mosh dir), LCA_RESULTS_DIR,
//  - paths::setup() creates a missing (nested) cache directory,
//  - a Moshinsky file that is missing in the cache but present in the shipped directory is read from there:
//    the shipped file carries a sentinel value (0.5 instead of the true bracket 1) so a recomputation would be noticed.
#include "check.h"
#include "paths.h"
#include "recmosh.h"
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <sys/stat.h>

static bool is_dir(const std::string& p) { struct stat st; return stat(p.c_str(), &st) == 0 && S_ISDIR(st.st_mode); }

int main() {
    unsetenv("LCA_MOSH_DIR"); unsetenv("LCA_CACHE_DIR"); unsetenv("LCA_RESULTS_DIR");
    CHECK(paths::mosh_dir() == "../data/mosh");
    setenv("HOME", "/nonexistent_home", 1);
    unsetenv("XDG_CACHE_HOME");
    CHECK(paths::cache_dir() == "/nonexistent_home/.cache/lca/mosh"); // outside the tracked tree
    setenv("XDG_CACHE_HOME", "/nonexistent_xdg", 1);
    CHECK(paths::cache_dir() == "/nonexistent_xdg/lca/mosh");
    unsetenv("XDG_CACHE_HOME"); unsetenv("HOME");
    CHECK(paths::cache_dir() == "../data/mosh"); // no place for a cache: the shipped directory
    CHECK(paths::results_dir() == "../results");

    char tmpl[] = "/tmp/paths_testXXXXXX";
    const std::string root = mkdtemp(tmpl);
    const std::string shipped = root + "/shipped", cache = root + "/a/b/cache", results = root + "/res";
    mkdir(shipped.c_str(), 0777);
    setenv("LCA_MOSH_DIR", shipped.c_str(), 1);
    CHECK(paths::mosh_dir() == shipped);
    CHECK(paths::cache_dir() == shipped); // no HOME: follows the mosh dir
    setenv("LCA_CACHE_DIR", cache.c_str(), 1);
    setenv("LCA_RESULTS_DIR", results.c_str(), 1);
    CHECK(paths::cache_dir() == cache);
    CHECK(paths::results_dir() == results);
    setenv("LCA_RESULTS_DIR", "", 1); // empty counts as unset
    CHECK(paths::results_dir() == "../results");

    { std::ofstream f((shipped + "/recmosh0000.dat").c_str()); f << "0\n           0   5.000000e-01\n"; }
    CHECK(!is_dir(cache));
    paths::setup();
    CHECK(is_dir(cache)); // created, including the parents
    RecMosh& r = RecMosh::createRecMosh(0, 0, 0, 0, paths::cache_dir());
    CHECK_NEAR(r.getCoefficient(0, 0, 0, 0, 0), 0.5, 1e-12); // read from the shipped directory
    return test_report();
}
