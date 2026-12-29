// Test of the selection of S and T of the measured pair in the three-body part of lca::TripletRelativeDensity (driver tbmd_rel_triplets), with an exact relation: without
// correlation functions (the operator is 1) the sum over the triplets is 2(A-2) times the mean field, at every momentum and for every S and T.
// The selection mixes states of the correlated pair with different S or T, also of opposite parity. The norms do not see these terms (their integral over k is 0),
// 4He neither (only s waves); they were missing until #157, with a deviation of up to a factor 9 for 7Li at the smallest k below.
//   test_measured_spin
#include "check.h"
#include "correlation_functions.h"
#include "triplet_relative_density.h"
#include "nucleusall.h"
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

int main() {
    char cache[] = "/tmp/lca_measured_spin_XXXXXX";
    CHECK(mkdtemp(cache) != nullptr);
    const int A = 6;
    Nucleusall nucleus(DATA_MOSH_DIR, cache, A, 3);
    options::Settings s;
    s.corr = {true, false, false}; // the central operator has the matrix element 1
    s.qmax = 4; // enough for the small momenta below
    lca::TripletRelativeDensity rel(&nucleus, s, 1.);
    double both_t = 0.; // the sum over T = 0, 1 must be the distribution without selection
    for (int S = -1; S < 2; S++)
        for (int T = -1; T < 2; T++) {
            const int routes = S == 1 && T == 1 ? 2 : 1; // 0: sum over the coefficients, 1: over the triplets (slower, one selection is enough)
            std::vector<std::unique_ptr<lca::TripletRelativeIntegral>> linear, quadratic;
            for (int route = 0; route < routes; route++) {
                linear.push_back(std::make_unique<lca::TripletRelativeIntegral>(s.nu(A)));
                quadratic.push_back(std::make_unique<lca::TripletRelativeIntegral>(s.nu(A)));
                const lca::TripletRelativeParams p = {0., -1, -1, -1, -1, S, T, linear[route].get(), nullptr, nullptr, quadratic[route].get(), nullptr, nullptr, nullptr, nullptr, nullptr};
                if (route) rel.sum_me_3b_corr(p);
                else rel.sum_me_3b_corr_coefs(p);
                linear[route]->prepare();
                quadratic[route]->prepare();
            }
            for (double k : {0.1, 0.2}) {
                const double tolerance = k < 0.15 ? 1e-3 : 1e-2; // of qmax = 4, largest for S = T, which have only p waves
                density_ob_integrand_cf one(A, 2. * k, lca::no_correlation, s.nu(A));
                const lca::TripletRelativeParams p = {k * std::sqrt(2.), -1, -1, -1, -1, S, T, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
                const double expected = 2. * (A - 2) * rel.sum_me(p), factor = 3. * 2. / M_PI * 8.; // factor as in lca::TripletRelativeDensity::write
                CHECK(expected > 0.);
                for (int route = 0; route < routes; route++) {
                    const double l = factor * linear[route]->get(one, one), q = factor * quadratic[route]->get(one, one);
                    std::printf("[test] S = %2d T = %2d k = %.1f %s: three-body / (2(A-2) mean field) = %.6f (one operator) %.6f (both)\n", S, T, k, route ? "triplets" : "coefs   ", l / expected, q / expected);
                    CHECK_NEAR(l / expected, 1., tolerance);
                    CHECK_NEAR(q / expected, 1., tolerance);
                    if (S < 0 && k > 0.15 && route == 0) both_t += T < 0 ? -l : l;
                }
            }
        }
    CHECK_NEAR(both_t, 0., 1e-10);
    return test_report();
}
