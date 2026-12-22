// Unit test: cached 3j symbols (threej) against GSL, selection rules and symmetries.
#include "check.h"
#include "threej.h"
#include <gsl/gsl_sf_coupling.h>
#include <cstdlib>

int main() {
    const int jmax = 12; // two*j, i.e. j up to 6 (covers l<=6 orbitals with spin)
    for (int j1 = 0; j1 <= jmax; j1++)
    for (int j2 = 0; j2 <= jmax; j2++)
    for (int j3 = std::abs(j1 - j2); j3 <= j1 + j2; j3++)
    for (int m1 = -j1; m1 <= j1; m1 += 2)   // m has the same parity as j
    for (int m2 = -j2; m2 <= j2; m2 += 2) {
        const int m3 = -m1 - m2;
        if (std::abs(m3) > j3 || ((j3 + m3) & 1)) continue;
        const double ref = gsl_sf_coupling_3j(j1, j2, j3, m1, m2, m3);
        CHECK_NEAR(threej::threejs.get(j1, j2, j3, m1, m2, m3), ref, 1e-12);
        CHECK_NEAR(threej::threejs.get_sorted(j1, j2, j3, m1, m2, m3), ref, 1e-12);
        // odd permutation of columns gives (-1)^(j1+j2+j3)
        const double ph = ((j1 + j2 + j3) / 2 % 2) ? -1. : 1.;
        CHECK_NEAR(threej::threejs.get(j2, j1, j3, m2, m1, m3), ph * ref, 1e-12);
        // m -> -m gives the same phase
        CHECK_NEAR(threej::threejs.get(j1, j2, j3, -m1, -m2, -m3), ph * ref, 1e-12);
    }

    // arguments beyond the dense table (2j >= 48) use the hash map; mix with small ones, query twice (cache hit)
    for (int rep = 0; rep < 2; rep++)
    for (int j1 = 46; j1 <= 52; j1 += 2)
    for (int j2 = 2; j2 <= 6; j2 += 2)
    for (int j3 = j1 - j2; j3 <= j1 + j2; j3 += 2) {
        const int m1 = j1 - 2, m2 = -j2 + 2, m3 = -m1 - m2;
        if (std::abs(m3) > j3 || ((j3 + m3) & 1)) continue;
        CHECK_NEAR(threej::threejs.get(j1, j2, j3, m1, m2, m3), gsl_sf_coupling_3j(j1, j2, j3, m1, m2, m3), 1e-12);
    }
    // negative / absurd arguments return 0 instead of indexing out of range
    CHECK(threej::threejs.get(-2, 2, 2, 0, 0, 0) == 0.);
    CHECK(threej::threejs.get(2, 2, 2, -4, 0, 4) == 0.);

    // analytic value: (1 1 0; 1 -1 0) = (-1)^(1-1)/sqrt(3)
    CHECK_NEAR(threej::threejs.get(2, 2, 0, 2, -2, 0), 1. / std::sqrt(3.), 1e-14);

    // selection rules return exactly zero
    CHECK(threej::threejs.get(2, 2, 6, 0, 0, 0) == 0.);   // triangle violated
    CHECK(threej::threejs.get(2, 2, 2, 2, 2, 2) == 0.);   // m's do not sum to zero
    CHECK(threej::threejs.get(2, 1, 2, 0, 0, 0) == 0.);   // j1+j2+j3 not an integer
    CHECK(threej::threejs.get(2, 2, 2, 4, -4, 0) == 0.);  // |m| > j
    CHECK(threej::threejs.get_sorted(2, 2, 6, 0, 0, 0) == 0.);

    // orthogonality: sum over all m1,m2 (m3 = -m1-m2 free) of (j1 j2 j3; m1 m2 m3)^2 = 1
    for (int j1 = 0; j1 <= 6; j1++)
    for (int j2 = 0; j2 <= 6; j2++)
    for (int j3 = std::abs(j1 - j2); j3 <= j1 + j2; j3 += 2) {
        double s = 0;
        for (int m1 = -j1; m1 <= j1; m1 += 2)
        for (int m2 = -j2; m2 <= j2; m2 += 2) {
            const double t = threej::threejs.get(j1, j2, j3, m1, m2, -m1 - m2);
            s += t * t;
        }
        CHECK_NEAR(s, 1., 1e-12);
    }
    // Table::row: whole rows (fixed j1 j2 j3 m1, all m2) equal get() and GSL; 0 for rows that violate the selection rules
    {
        threej::Table& t = threej::local();
        int rows = 0, nullrows = 0;
        for (int j1 = 0; j1 <= 14; j1++)
        for (int j2 = 0; j2 <= 14; j2++)
        for (int j3 = 0; j3 <= 14; j3++)
        for (int m1 = -j1; m1 <= j1; m1 += 2) {
            const double* r = t.row(j1, j2, j3, m1);
            const bool allowed = j3 >= std::abs(j1 - j2) && j3 <= j1 + j2 && ((j1 + j2 + j3) % 2 == 0);
            CHECK((r != 0) == allowed);
            if (!r) {
                nullrows++;
                continue;
            }
            rows++;
            for (int m2 = -j2; m2 <= j2; m2 += 2) {
                const double ref = gsl_sf_coupling_3j(j1, j2, j3, m1, m2, -m1 - m2); // 0 when |m3| > j3
                CHECK_NEAR(r[(m2 + j2) / 2], ref, 1e-14);
                CHECK_NEAR(t.get(j1, j2, j3, m1, m2, -m1 - m2), ref, 1e-14);
            }
        }
        CHECK(rows > 1000 && nullrows > 1000);
        CHECK(t.row(1, 1, 2, 2) == 0);                       // m1 of the wrong parity for j1 = 1/2
        CHECK(t.row(2, 2, 2, 4) == 0);                       // |m1| > j1
        CHECK(t.row(threej::Table::DIM, 2, 2, 0) == 0);      // outside the dense range
        CHECK(t.row(2, 2, 2, 0) == t.row(2, 2, 2, 0));       // stable pointer
    }
    // TODO #6: in density_iso_ob3.cpp every m-dependent 3j (l1 l2 l3; m1 m2 m3) is paired with (l1 l2 l3; 0 0 0) of the same
    // orbital momenta, and the code calls the m-dependent ones with a mixed choice of signs (some with -m, some with +m).
    // That is allowed because (l1 l2 l3; 000) != 0 forces l1+l2+l3 even and m -> -m gives (-1)^(l1+l2+l3) = +1.
    // Check it for all integer triples up to l = 10: whenever the 000 symbol is non-zero, flipping all m leaves the value (to rounding)
    // unchanged; whenever it is zero because the sum is odd (triangle fulfilled), the flip changes the sign (so the check
    // below would fail if the argument were wrong, and the test is not vacuous).
    {
        int even_triples = 0, odd_triples = 0;
        for (int l1 = 0; l1 <= 10; l1++)
        for (int l2 = 0; l2 <= 10; l2++)
        for (int l3 = std::abs(l1 - l2); l3 <= l1 + l2 && l3 <= 10; l3++) {
            const bool nonzero000 = threej::threejs.get(2 * l1, 2 * l2, 2 * l3, 0, 0, 0) != 0.;
            CHECK(nonzero000 == ((l1 + l2 + l3) % 2 == 0));
            for (int m1 = -l1; m1 <= l1; m1++)
            for (int m2 = -l2; m2 <= l2; m2++) {
                const int m3 = -m1 - m2;
                if (std::abs(m3) > l3) continue;
                const double a = threej::threejs.get(2 * l1, 2 * l2, 2 * l3, 2 * m1, 2 * m2, 2 * m3);
                const double b = threej::threejs.get(2 * l1, 2 * l2, 2 * l3, -2 * m1, -2 * m2, -2 * m3);
                if (nonzero000) { CHECK_NEAR(a, b, 1e-14); even_triples++; }
                else { CHECK_NEAR(a, -b, 1e-14); if (std::fabs(a) > 1e-12) odd_triples++; }
            }
        }
        CHECK(even_triples > 10000 && odd_triples > 1000);
    }
    return test_report();
}
