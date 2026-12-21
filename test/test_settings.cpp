// Test: options::Settings (include/options.h) and the Settings constructors of the iso operators.
// The constructors taking a Settings must give the same results (to rounding, the OpenMP sums are not bit-reproducible) to the argument-list constructors (4He, 9Be, hard-core and VMC,
// all and a subset of the correlations, non-default a, b), and Settings::nu must be the nu of the operators (mean field of the kinetic energy = nu sum(2n+l+3/2)).
#include "check.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include "rms_iso_ob.h"
#include "kinenergy_iso_ob.h"
#include "options.h"
#include "shell.h"
#include <cmath>
#include <iostream>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

static double sum_K(int nuc) {
    double sum = 0.; int left = nuc;
    for (size_t i = 0; i < Shell::shells.size() && left > 0; i++) {
        const Shell& s = Shell::shells[i];
        const int occ = std::min(left, s.getTwo_j() + 1);
        sum += occ * (2 * s.getN() + s.getL() + 1.5);
        left -= occ;
    }
    return sum;
}

// the OpenMP sums are not reproducible to the last bit between runs, so compare to rounding level
static bool same(const IsoMatrixElement& x, const IsoMatrixElement& y) {
    for (int i = 0; i < 4; i++)
        if (std::fabs(x.getValue(i) - y.getValue(i)) > 1e-11 * (std::fabs(x.getValue(i)) + std::fabs(y.getValue(i)) + 1e-300)) {
            std::cerr << "diff ch " << i << ": " << x.getValue(i) << " " << y.getValue(i) << std::endl; return false;
        }
    return true;
}

int main() {
    using namespace options;
    // tag and nu
    Settings s;
    CHECK(s.tag() == "hardcore_all_a45_b25_q10");
    s.central = Central::VMC; s.corr = Correlations(true, true, false); s.qmax = 6; s.a = 41.5;
    CHECK(s.tag() == "vmc_ct_a41.5_b25_q6");
    s.corr = Correlations(true, false, false);
    CHECK(s.tag() == "vmc_c_a41.5_b25_q6");
    CHECK(!s.hard());
    Settings d;
    const double hw = 45. * std::pow(4., -1. / 3.) - 25. * std::pow(4., -2. / 3.);
    CHECK_NEAR(d.nu(4), 938. * hw / 197.327 / 197.327, 1e-14);
    CHECK(d.hard() && d.qmax == 10 && d.corr.central && d.corr.tensor && d.corr.spinisospin);

    const int nuclei[2][2] = {{4, 2}, {9, 4}};
    for (int in = 0; in < 2; in++) {
        const int A = nuclei[in][0], Z = nuclei[in][1], N = A - Z;
        NucleusIso nuc(DATA_MOSH_DIR, "/tmp", A, Z);
        const IsoMatrixElement pc(1., 1., 1., 1.);
        for (int hard = 1; hard >= 0; hard--) {
            for (int sub = 0; sub < 2; sub++) {
                Settings t; t.central = hard ? Central::HardCore : Central::VMC; t.a = 43.; t.b = 22.;
                t.corr = sub ? Correlations(true, true, false) : Correlations(true, true, true);
                norm_iso_ob n1(&nuc, pc, 43., 22., hard, t.corr.central, t.corr.tensor, t.corr.spinisospin), n2(&nuc, pc, t);
                norm_iso_ob::norm_ob_params p = {-1, -1, -1, -1};
                CHECK(same(n1.sum_me_coefs(&p), n2.sum_me_coefs(&p)));
                CHECK(same(n1.sum_me_corr(&p), n2.sum_me_corr(&p)));
                rms_iso_ob r1(&nuc, pc, 43., 22., hard, t.corr.central, t.corr.tensor, t.corr.spinisospin), r2(&nuc, pc, t);
                rms_iso_ob::rms_ob_params q = {-1, -1, -1, -1};
                CHECK(same(r1.sum_me_corr(&q), r2.sum_me_corr(&q)));
                kinenergy_iso_ob k1(&nuc, pc, 43., 22., hard, t.corr.central, t.corr.tensor, t.corr.spinisospin), k2(&nuc, pc, t);
                kinenergy_iso_ob::kin_ob_params kp = {-1, -1, -1, -1};
                CHECK(same(k1.sum_me_coefs(&kp), k2.sum_me_coefs(&kp)));
                CHECK(same(k1.sum_me_corr(&kp), k2.sum_me_corr(&kp)));
                // Settings::nu is the nu of the operator: mean-field kinetic energy = nu sum(2n+l+3/2)
                const IsoMatrixElement mf = k2.sum_me_coefs(&kp);
                const double tot = mf.getValue(0) + mf.getValue(1) + mf.getValue(2) + mf.getValue(3);
                CHECK_NEAR(tot, t.nu(A) * (sum_K(Z) + sum_K(N)), 1e-6 * tot);
            }
        }
    }
    std::cout << "test_settings: ok" << std::endl;
    return test_report();
}
