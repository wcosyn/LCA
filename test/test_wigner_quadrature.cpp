// Unit test / convergence study: fixed rule of wigner_iso_ob_integrand3::radial_fixed() (Gauss-Legendre per cell of the P grid)
// against a much higher order of the same rule and against the adaptive qag reference radial_adaptive().
//
// Usage: test_wigner_quadrature            checks the rule integration::wigner_fixed
//        test_wigner_quadrature study      prints the errors of several rules (not a test)
#include "check.h"
#include "wigner_iso_ob_integrand3.h"
#include "density_ob_integrand_cf.h"
#include "integration_params.h"
#include "speedy.h"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace {

typedef double (*Fn)(double);

/**
 * @brief Largest error of a rule relative to a reference rule or to the qag, scan over (f, r, q, index, n, l, la, k).
 * @param rule rule under test
 * @param ref reference rule (used when !adaptive)
 * @param adaptive compare with radial_adaptive() instead
 * @return max |I - I_ref| / max over the scan of |I_ref| of the same (f, q, index)
 */
double scan(const integration::WignerRadial& rule, const integration::WignerRadial& ref, bool adaptive) {
    const double nu = 0.358596; // 12C
    Fn fs[] = {nothing, speedy::min_central_fit2_Hard, speedy::tensor_fit2, speedy::spinisospin_fit2};
    const double ks[] = {0.2, 3.7};
    const double rs[] = {0.0, 0.9, 5.0}; // fm
    const int nl[][2] = {{0, 0}, {0, 1}, {1, 1}, {2, 0}}; // (n, l)
    double worst = 0;
    wigner_iso_ob_integrand3 w(12, nu);
    for (size_t f = 0; f < sizeof(fs) / sizeof(fs[0]); f++) {
        for (int q = 0; q <= 3; q++) {
            for (unsigned idx = 0; idx <= 8; idx += 2) {
                double maxref = 0, maxerr = 0;
                for (size_t ik = 0; ik < sizeof(ks) / sizeof(ks[0]); ik++) {
                    density_ob_integrand_cf cf(12, ks[ik], fs[f], nu);
                    for (size_t ir = 0; ir < sizeof(rs) / sizeof(rs[0]); ir++) {
                        for (size_t inl = 0; inl < sizeof(nl) / sizeof(nl[0]); inl++) {
                            for (int la = 0; la <= 2; la++) {
                                const int k = (la + q) % 3;
                                integration::wigner_fixed = rule;
                                const double a = w.radial_fixed(rs[ir] * std::sqrt(nu), nl[inl][0], nl[inl][1], la, k, q, idx, cf);
                                double b;
                                if (adaptive) {
                                    b = w.radial_adaptive(rs[ir] * std::sqrt(nu), nl[inl][0], nl[inl][1], la, k, q, idx, cf);
                                } else {
                                    integration::wigner_fixed = ref;
                                    b = w.radial_fixed(rs[ir] * std::sqrt(nu), nl[inl][0], nl[inl][1], la, k, q, idx, cf);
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
    const integration::WignerRadial fine = {9.9, 24};
    if (argc > 1 && std::strcmp(argv[1], "study") == 0) {
        const integration::WignerRadial rules[] = {{9.9, 3}, {9.9, 4}, {9.9, 6}, {8.0, 4}, {7.0, 4}, {6.0, 4}, {5.0, 4}};
        for (size_t i = 0; i < sizeof(rules) / sizeof(rules[0]); i++) {
            std::printf("pmax %.1f order %d: vs order 24 %.2e   vs qag %.2e\n", rules[i].pmax, rules[i].order, scan(rules[i], fine, false), scan(rules[i], fine, true));
        }
        return 0;
    }
    const integration::WignerRadial rule = integration::wigner_fixed;
    const double e_fine = scan(rule, fine, false);
    const double e_qag = scan(rule, fine, true);
    std::printf("rule %s: vs order 24 %.2e, vs qag %.2e\n", integration::describe(rule).c_str(), e_fine, e_qag);
    CHECK(e_fine < 1e-8);
    CHECK(e_qag < 4e-3); // the qag (epsrel 1e-3, GSL_EROUND warnings) is the less accurate one
    return test_report();
}
