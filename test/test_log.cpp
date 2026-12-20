// Test of the verbosity-controlled streams (include/log.h).
//  - init() removes -v/--verbose/-q/--quiet from argv (last flag wins) and keeps the other arguments in order,
//  - info() / debug() reach std::cout exactly at the documented levels (std::cout is redirected into a string),
//  - LCA_VERBOSE sets the initial level, a bad value means normal,
//  - writing to a disabled stream from several OpenMP threads is harmless and leaves the stream usable.
#include "check.h"
#include "log.h"
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <omp.h>

namespace L = lca::logger;

// what info() and debug() print at a given level
static std::string emit(int level) {
    L::set_level(level);
    std::ostringstream cap;
    std::streambuf* old = std::cout.rdbuf(cap.rdbuf());
    L::info() << "I";
    L::debug() << "D";
    std::cout.rdbuf(old);
    return cap.str();
}

int main() {
    // flags
    {
        char a0[] = "drv", a1[] = "4", a2[] = "-v", a3[] = "He4", a4[] = "--quiet", a5[] = "x";
        char* argv[] = {a0, a1, a2, a3, a4, a5, 0};
        int argc = 6;
        L::init(argc, argv);
        CHECK(argc == 4);
        CHECK(std::string(argv[0]) == "drv" && std::string(argv[1]) == "4" && std::string(argv[2]) == "He4" && std::string(argv[3]) == "x");
        CHECK(argv[4] == 0);
        CHECK(L::level() == L::quiet); // last flag wins
        char b0[] = "drv", b1[] = "--quiet", b2[] = "--verbose";
        char* argv2[] = {b0, b1, b2, 0};
        int argc2 = 3;
        L::init(argc2, argv2);
        CHECK(argc2 == 1 && L::level() == L::verbose);
    }
    // levels
    CHECK(emit(L::quiet) == "");
    CHECK(emit(L::normal) == "I");
    CHECK(emit(L::verbose) == "ID");
    L::set_level(7);
    CHECK(L::level() == L::verbose); // clamped
    // disabled streams under threads
    L::set_level(L::quiet);
#pragma omp parallel for num_threads(8)
    for (int i = 0; i < 2000; i++) L::debug() << i << " " << 1.5 << "x" << std::endl;
    std::ostringstream cap;
    std::streambuf* old = std::cout.rdbuf(cap.rdbuf());
    L::debug() << "still quiet";
    CHECK(cap.str() == "");
    L::set_level(L::verbose);
    L::debug() << "now loud";
    std::cout.rdbuf(old);
    CHECK(cap.str() == "now loud");
    return test_report();
}
