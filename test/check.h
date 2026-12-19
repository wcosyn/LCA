#ifndef TEST_CHECK_H
#define TEST_CHECK_H
// Minimal assertion helpers for the ctest executables (no external dependencies).
// Failures are counted and reported; main() should `return test_report();`.
#include <cmath>
#include <iostream>

namespace testing {
inline int& failures() { static int f = 0; return f; }
inline int& checks() { static int c = 0; return c; }
}

#define CHECK(cond) do { ++testing::checks(); if (!(cond)) { ++testing::failures(); \
    std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK failed: " #cond << std::endl; } } while (0)

#define CHECK_NEAR(a, b, tol) do { ++testing::checks(); const double _a=(a), _b=(b); \
    if (!(std::fabs(_a-_b) <= (tol))) { ++testing::failures(); \
    std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK_NEAR failed: " #a " = " << _a \
              << ", " #b " = " << _b << ", |diff| = " << std::fabs(_a-_b) << " > " #tol << std::endl; } } while (0)

inline int test_report() {
    std::cout << "[test] " << testing::checks() - testing::failures() << "/" << testing::checks() << " checks passed" << std::endl;
    return testing::failures() ? 1 : 0;
}
#endif
