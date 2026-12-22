// Unit test / convergence study: fixed composite Gauss-Legendre rule of density_ob_integrand_cf::calculate_powers()
// against the adaptive qag reference (calculate_adaptive) and against a much finer fixed rule.
//
// Usage: test_cf_quadrature            checks the rule integration::cf_fixed
//        test_cf_quadrature study      prints the error of a list of rules (not a test)
#include "check.h"
#include "density_ob_integrand_cf.h"
#include "integration_params.h"
#include "speedy.h"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace {

typedef double (*Fn)(double);

struct Case {
    const char* name;
    Fn f;
};

/**
 * @brief Largest error of one rule relative to a reference, over the scan of (f, q, k, l, P, i).
 * @param rule rule under test
 * @param fine reference rule (ignored when `adaptive`)
 * @param adaptive take the qag result as reference
 * @param nu HO parameter [fm^-2]
 * @return max over the scan of |I - I_ref| / max_{k,l,P}|I_ref|(f, q, i)
 */
double scan(const integration::FixedGL& rule, const integration::FixedGL& fine, bool adaptive, double nu) {
    // qag is only reliable where the integral is not a tiny remainder of large cancellations (f = 1 at large P and high
    // power gives ~1e-14 exactly, qag returns noise of order 1e2 there), so the qag comparison is limited to small P and i.
    const int imax_ref = adaptive ? 10 : 14;
    const int pmax_ref = adaptive ? 25 : 99;
    const Case cases[] = {{"nothing", lca::no_correlation},
                          {"hard", speedy::min_central_fit2_Hard},
                          {"vmc", speedy::min_central_fit2_VMC},
                          {"tensor", speedy::tensor_fit2},
                          {"spinisospin", speedy::spinisospin_fit2}};
    const double qs[] = {0.3, 2.5, 4.9, 10.};
    const size_t nq = adaptive ? 3 : 4; // qag returns cancellation noise at q = 10 (exact values ~1e-15, qag ~1e+1 for f = 1)
    const int ps[] = {0, 3, 10, 25, 50, 99};
    const int kmax = 6, lmax = 6, imax = imax_ref;
    // integrals below ~1e-2 (largest one of their kind) are negligible next to the other terms and below the absolute tolerance of qag
    const double floor_scale = adaptive ? 1e-2 : 0.;
    double worst = 0;
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        for (size_t iq = 0; iq < nq; iq++) {
            // errors and reference magnitudes per power
            std::vector<double> maxref(imax + 1, 0), maxerr(imax + 1, 0);
            for (int k = 0; k <= kmax; k++) {
                for (int l = 0; l <= lmax; l++) {
                    for (size_t ip = 0; ip < sizeof(ps) / sizeof(ps[0]); ip++) {
                        if (ps[ip] > pmax_ref) {
                            continue;
                        }
                        std::vector<unsigned> pw;
                        for (int i = 0; i <= imax; i++) {
                            pw.push_back(i);
                        }
                        integration::cf_fixed = rule;
                        density_ob_integrand_cf a(12, qs[iq], cases[c].f, nu);
                        std::vector<double> ra = a.calculate_powers(k, l, pw, 0.1 * ps[ip]);
                        integration::cf_fixed = fine;
                        density_ob_integrand_cf b(12, qs[iq], cases[c].f, nu);
                        std::vector<double> rf = b.calculate_powers(k, l, pw, 0.1 * ps[ip]); // scale
                        for (int i = 0; i <= imax; i++) {
                            const double rr = adaptive ? a.calculate_adaptive(k, l, i, 0.1 * ps[ip]) : rf[i];
                            maxref[i] = std::max(maxref[i], std::fabs(rf[i]));
                            maxerr[i] = std::max(maxerr[i], std::fabs(ra[i] - rr));
                        }
                    }
                }
            }
            for (int i = 0; i <= imax; i++) {
                if (maxref[i] > 0) {
                    worst = std::max(worst, maxerr[i] / std::max(maxref[i], floor_scale));
                }
            }
        }
    }
    return worst;
}

/**
 * @brief Effect of dropping the negligible tail nodes (integration::cf_tail_cut) in calculate_powers.
 * @param nu HO parameter [fm^-2]
 * @return max over the scan of |I(cut) - I(no cut)| / max|I(no cut)| per (f, q, power)
 */
double tail_scan(double nu) {
    const Case cases[] = {{"nothing", lca::no_correlation},
                          {"hard", speedy::min_central_fit2_Hard},
                          {"vmc", speedy::min_central_fit2_VMC},
                          {"tensor", speedy::tensor_fit2},
                          {"spinisospin", speedy::spinisospin_fit2}};
    const double qs[] = {0.3, 2.5, 4.9, 10.};
    const int ps[] = {0, 3, 10, 25, 50, 99};
    const int imax = 16;
    const double saved = integration::cf_tail_cut;
    double worst = 0;
    for (size_t c = 0; c < sizeof(cases) / sizeof(cases[0]); c++) {
        for (size_t iq = 0; iq < sizeof(qs) / sizeof(qs[0]); iq++) {
            std::vector<double> maxref(imax + 1, 0), maxerr(imax + 1, 0);
            for (int k = 0; k <= 6; k++) {
                for (int l = 0; l <= 6; l++) {
                    for (size_t ip = 0; ip < sizeof(ps) / sizeof(ps[0]); ip++) {
                        std::vector<unsigned> pw;
                        for (int i = 0; i <= imax; i++) {
                            pw.push_back(i);
                        }
                        integration::cf_tail_cut = saved;
                        density_ob_integrand_cf a(12, qs[iq], cases[c].f, nu);
                        std::vector<double> ra = a.calculate_powers(k, l, pw, 0.1 * ps[ip]);
                        integration::cf_tail_cut = 0.;
                        density_ob_integrand_cf b(12, qs[iq], cases[c].f, nu);
                        std::vector<double> rb = b.calculate_powers(k, l, pw, 0.1 * ps[ip]);
                        for (int i = 0; i <= imax; i++) {
                            maxref[i] = std::max(maxref[i], std::fabs(rb[i]));
                            maxerr[i] = std::max(maxerr[i], std::fabs(ra[i] - rb[i]));
                        }
                    }
                }
            }
            for (int i = 0; i <= imax; i++) {
                if (maxref[i] > 0) {
                    worst = std::max(worst, maxerr[i] / maxref[i]);
                }
            }
        }
    }
    integration::cf_tail_cut = saved;
    return worst;
}

} // namespace

int main(int argc, char** argv) {
    const integration::FixedGL fine = {20., 0.1, 24};
    const double nu = 0.358596; // 12C
    if (argc > 1 && std::strcmp(argv[1], "study") == 0) {
        const integration::FixedGL rules[] = {{14, 0.25, 12}, {14, 0.25, 16}, {14, 0.5, 12}, {14, 0.5, 16}, {14, 0.5, 24}, {20, 0.25, 16}, {12, 0.25, 16}};
        for (size_t r = 0; r < sizeof(rules) / sizeof(rules[0]); r++) {
            std::printf("upper %4.1f panel %4.2f order %2d: vs fine %.2e", rules[r].upper, rules[r].panel, rules[r].order, scan(rules[r], fine, false, nu));
            std::printf("\n");
        }
        return 0;
    }
    const integration::FixedGL rule = integration::cf_fixed;
    const double e_fine = scan(rule, fine, false, nu);
    const double e_qag = scan(rule, fine, true, nu);
    std::printf("rule %s: vs fine %.2e, vs qag %.2e\n", integration::describe(rule).c_str(), e_fine, e_qag);
    CHECK(e_fine < 1e-4);
    CHECK(e_qag < 1e-4);
    const double e_tail = tail_scan(nu);
    std::printf("tail cut %.1e: vs no cut %.2e\n", integration::cf_tail_cut, e_tail);
    CHECK(e_tail < 1e-6); // the rule itself has 5e-5, the dropped tail must stay far below
    return test_report();
}
