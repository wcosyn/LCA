// Unit test / convergence study: fixed rule of density_iso_ob_integrand3::calculate() (integration::com_fixed)
// against a much finer rule and against the adaptive qag reference calculate_adaptive().
//
// Usage: test_obmd_quadrature            checks the rule integration::com_fixed
//        test_obmd_quadrature study      prints the errors of several rules (not a test)
#include "check.h"
#include "density_iso_ob_integrand3.h"
#include "density_ob_integrand_cf.h"
#include "integration_params.h"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace {

typedef double (*Fn)(double);

/**
 * @brief Largest error of a rule relative to a reference rule or to the qag, scan over (f1, f2, q, index, n, l, la, lb, k).
 * @param rule rule under test
 * @param ref reference rule (used when !adaptive)
 * @param adaptive compare with calculate_adaptive() instead
 * @return max |I - I_ref| / max over the scan of |I_ref| of the same (f pair, index)
 */
double scan(const integration::FixedGL& rule, const integration::FixedGL& ref, bool adaptive) {
    const double nu = 0.358596; // 12C
    Fn fs[] = {lca::no_correlation, lca::min_central_fit_Hard, lca::tensor_fit, lca::spinisospin_fit};
    const double qs[] = {0.3, 2.5, 4.9};
    const int nl[][2] = {{0, 0}, {0, 1}, {1, 1}, {2, 0}}; // (n, l)
    double worst = 0;
    density_iso_ob_integrand3 w(nu);
    for (size_t f1 = 0; f1 < sizeof(fs) / sizeof(fs[0]); f1++) {
        for (size_t f2 = f1; f2 < sizeof(fs) / sizeof(fs[0]); f2++) {
            for (unsigned idx = 0; idx <= 12; idx += 3) {
                double maxref = 0, maxerr = 0;
                for (size_t iq = 0; iq < sizeof(qs) / sizeof(qs[0]); iq++) {
                    integration::com_fixed = rule;
                    density_ob_integrand_cf c1(12, qs[iq], fs[f1], nu), c2(12, qs[iq], fs[f2], nu);
                    integration::com_fixed = ref;
                    density_ob_integrand_cf r1(12, qs[iq], fs[f1], nu), r2(12, qs[iq], fs[f2], nu);
                    for (size_t ia = 0; ia < sizeof(nl) / sizeof(nl[0]); ia++) {
                        for (size_t ib = 0; ib < sizeof(nl) / sizeof(nl[0]); ib++) {
                            for (int la = 0; la <= 2; la++) {
                                const int lb = (la + ib) % 3, k = (la + ia) % 3;
                                const double a = w.calculate(nl[ia][0], nl[ia][1], la, nl[ib][0], nl[ib][1], lb, k, idx, c1, c2);
                                double b;
                                if (adaptive) {
                                    b = w.calculate_adaptive(nl[ia][0], nl[ia][1], la, nl[ib][0], nl[ib][1], lb, k, idx, c1, c2);
                                } else {
                                    b = w.calculate(nl[ia][0], nl[ia][1], la, nl[ib][0], nl[ib][1], lb, k, idx, r1, r2);
                                }
                                maxref = std::max(maxref, std::fabs(b));
                                maxerr = std::max(maxerr, std::fabs(a - b));
                            }
                        }
                    }
                }
                if (maxref > 1e-12) {
                    worst = std::max(worst, maxerr / maxref);
                }
            }
        }
    }
    return worst;
}

} // namespace

int main(int argc, char** argv) {
    const integration::FixedGL fine = {11., 0.5, 16};
    if (argc > 1 && std::strcmp(argv[1], "study") == 0) {
        const integration::FixedGL rules[] = {{7., 1., 10}, {8., 1., 10}, {9., 1., 8}, {9., 1., 10}, {9., 1., 12}, {9., 1.5, 12}, {10., 1., 10}};
        for (size_t i = 0; i < sizeof(rules) / sizeof(rules[0]); i++) {
            std::printf("upper %.1f panel %.1f order %d: vs fine %.2e   vs qag %.2e\n", rules[i].upper, rules[i].panel, rules[i].order, scan(rules[i], fine, false), scan(rules[i], fine, true));
        }
        return 0;
    }
    const integration::FixedGL rule = integration::com_fixed;
    const double e_fine = scan(rule, fine, false);
    const double e_qag = scan(rule, fine, true);
    std::printf("rule %s: vs fine %.2e, vs qag %.2e\n", integration::describe(rule).c_str(), e_fine, e_qag);
    CHECK(e_fine < 1e-10);
    CHECK(e_qag < 1e-4); // the qag (epsrel 1e-3) is the less accurate one
    return test_report();
}
