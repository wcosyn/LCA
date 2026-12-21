// Test: the helpers shared by the drivers (include/driver.h): nucleus arguments, pair weights, total norm.
#include "check.h"
#include "cliargs.h"
#include "driver.h"
#include "options.h"
#include <cmath>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

template <class F> static bool throws(F f) { try { f(); } catch (cli::Error&) { return true; } return false; }

int main() {
    { // parse_nucleus
        char* v[] = {(char*)"x", (char*)"9", (char*)"4", (char*)"Be9"};
        driver::NucleusSpec n = driver::parse_nucleus(v, 1);
        CHECK(n.A == 9 && n.Z == 4 && n.name == "Be9");
    }
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"4", (char*)"5", (char*)"He"}; driver::parse_nucleus(v, 1); }));   // Z > A
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"0", (char*)"0", (char*)"He"}; driver::parse_nucleus(v, 1); }));   // A < 1
    CHECK(throws([] { char* v[] = {(char*)"x", (char*)"4", (char*)"2", (char*)"a/b"}; driver::parse_nucleus(v, 1); }));  // bad name

    { // weights: 9Be, Z = 4, N = 5, A(A-1) = 72
        const IsoMatrixElement w = driver::pair_weights(9, 4);
        CHECK_NEAR(w.getValue(0), 12. / 72, 1e-15);
        CHECK_NEAR(w.getValue(1), 20. / 72, 1e-15);
        CHECK_NEAR(w.getValue(2), 20. / 72, 1e-15);
        CHECK_NEAR(w.getValue(3), 20. / 72, 1e-15);
        CHECK_NEAR(w.getValue(0) + w.getValue(1) + w.getValue(2) + w.getValue(3), (12. + 20. + 2 * 20.) / 72, 1e-14); // Z(Z-1) + N(N-1) + 2NZ = A(A-1)
    }
    { // Z = 1 (3H) and N = 1 (3He): placeholder 1 for the channel without pairs, plain weights 0
        const IsoMatrixElement h3 = driver::pair_weights(3, 1), h3p = driver::pair_weights(3, 1, false);
        CHECK(h3.getValue(0) == 1. && h3p.getValue(0) == 0.);
        CHECK_NEAR(h3.getValue(1), 2. / 6, 1e-15);
        const IsoMatrixElement he3 = driver::pair_weights(3, 2);
        CHECK(he3.getValue(1) == 1. && driver::pair_weights(3, 2, false).getValue(1) == 0.);
        CHECK_NEAR(he3.getValue(0), 2. / 6, 1e-15);
        CHECK_NEAR(driver::pair_weights(4, 2).getValue(2), 4. / 12, 1e-15);
    }
    { // total_norm of 4He is the pinned value of test_norms / obmd (norms.dat: total 1.32678)
        NucleusIso nuc(DATA_MOSH_DIR, "/tmp", 4, 2);
        options::Settings s;
        const IsoMatrixElement n = driver::total_norm(nuc, s);
        CHECK_NEAR(n.norm(4, 2), 1.32678, 2e-5);
        options::Settings v = s; v.central = options::Central::VMC;
        CHECK(std::fabs(driver::total_norm(nuc, v).norm(4, 2) - n.norm(4, 2)) > 1e-3); // the settings are used
    }
    return test_report();
}
