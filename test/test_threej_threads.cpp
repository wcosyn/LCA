// Concurrency test: many OpenMP threads hammering the cached 3j symbols (hits and inserts mixed)
// must reproduce GSL exactly. Before the cache became thread_local this crashed or returned
// garbage from concurrent find()/insert on one unordered_map.
#include "check.h"
#include "threej.h"
#include <gsl/gsl_sf_coupling.h>
#include <omp.h>
#include <cstdlib>

int main() {
    const int jmax = 14;
    long bad = 0, n = 0;
    for (int rep = 0; rep < 3; rep++) {
        #pragma omp parallel for schedule(dynamic) reduction(+:bad,n)
        for (int j1 = 0; j1 <= jmax; j1++)
            for (int j2 = 0; j2 <= jmax; j2++)
                for (int j3 = std::abs(j1 - j2); j3 <= j1 + j2; j3 += 2)
                    for (int m1 = -j1; m1 <= j1; m1 += 2)
                        for (int m2 = -j2; m2 <= j2; m2 += 2) {
                            const int m3 = -m1 - m2;
                            if (std::abs(m3) > j3) continue;
                            const double ref = gsl_sf_coupling_3j(j1, j2, j3, m1, m2, m3);
                            if (std::fabs(threej::threejs.get(j1, j2, j3, m1, m2, m3) - ref) > 1e-12) bad++;
                            if (std::fabs(threej::threejs.get_sorted(j1, j2, j3, m1, m2, m3) - ref) > 1e-12) bad++;
                            n++;
                        }
    }
    std::cout << "[test] threads=" << omp_get_max_threads() << " evaluations=" << n << " mismatches=" << bad << std::endl;
    CHECK(bad == 0);
    CHECK(n > 100000);
    return test_report();
}
