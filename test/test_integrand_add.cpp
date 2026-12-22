// Unit test: density_iso_ob_integrand3::add() is thread safe (per-thread containers merged by get()):
// the same strengths added from a parallel loop and serially give the same result.
#include "check.h"
#include "density_iso_ob_integrand3.h"
#include "correlation_functions.h"
#include "isomatrixelement.h"
#include <cmath>
#include <omp.h>

namespace {
/// strength number n, deterministic
IsoMatrixElement strength(int n) {
    return IsoMatrixElement(0.1 + 0.01 * (n % 7), 0.2 - 0.01 * (n % 5), 0.05 * (n % 3 + 1), 0.03 * (n % 4 + 1));
}
/// add entry number n (many entries share a key, different NA, LA, ... change the power range)
void add_entry(density_iso_ob_integrand3& it, int n) {
    const int nA = n % 2, lA = n % 3, la = n % 3, nB = (n / 2) % 2, lB = (n / 3) % 3, lb = (n / 4) % 3, k = n % 3;
    const int NA = n % 2, LA = n % 3, NB = (n / 5) % 2, LB = (n / 7) % 3;
    it.add(nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, strength(n));
}
}

int main() {
    const double nu = 0.358596;
    const int entries = 200000;
    density_ob_integrand_cf cf0(4, 1.3, lca::no_correlation, nu);

    density_iso_ob_integrand3 serial(nu);
    for (int n = 0; n < entries; n++) {
        add_entry(serial, n);
    }
    const IsoMatrixElement ref = serial.get(cf0, cf0);

    // (a) as many threads as at construction, (b) more threads than at construction (overflow container; this used
    // to race on CI machines with fewer cores than the 8 threads requested)
    const int construct_threads[] = {8, 2};
    for (int variant = 0; variant < 2; variant++) {
        omp_set_num_threads(construct_threads[variant]);
        density_iso_ob_integrand3 par(nu);
        omp_set_num_threads(8);
#pragma omp parallel for schedule(dynamic, 7)
        for (int n = 0; n < entries; n++) {
            add_entry(par, n);
        }
        const IsoMatrixElement res = par.get(cf0, cf0);
        for (int i = 0; i < 4; i++) {
            CHECK(std::fabs(ref.getValue(i)) > 0);
            CHECK_NEAR(res.getValue(i), ref.getValue(i), 1e-10 * std::fabs(ref.getValue(i)));
        }
        // get() is repeatable (merge happens once)
        const IsoMatrixElement again = par.get(cf0, cf0);
        CHECK_NEAR(again.getValue(0), res.getValue(0), 0.);
    }

    // entries added after a get(): merged again into the existing result (the first merge moves a bucket into the result,
    // the second takes the path with a non-empty result)
    {
        density_iso_ob_integrand3 two_steps(nu);
        for (int n = 0; n < entries / 2; n++) {
            add_entry(two_steps, n);
        }
        (void)two_steps.get(cf0, cf0);
#pragma omp parallel for schedule(dynamic, 7)
        for (int n = entries / 2; n < entries; n++) {
            add_entry(two_steps, n);
        }
        const IsoMatrixElement res = two_steps.get(cf0, cf0);
        for (int i = 0; i < 4; i++) {
            CHECK_NEAR(res.getValue(i), ref.getValue(i), 1e-10 * std::fabs(ref.getValue(i)));
        }
    }
    return test_report();
}
