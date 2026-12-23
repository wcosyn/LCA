// Test: options::Settings (include/options.h) and the Settings constructors of the iso operators.
// The central type and the correlation switches must change the results of the operators (4He, 9Be, non-default a, b), and Settings::nu must be
// the nu of the operators (mean field of the kinetic energy = nu sum(2n+l+3/2)).
#include "check.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include "rms_iso_ob.h"
#include "kinenergy_iso_ob.h"
#include "options.h"
#include "shell.h"
#include <cmath>
#include <iostream>
#include <vector>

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

int main() {
    using namespace options;
    // tag and nu
    Settings s;
    CHECK(s.tag() == "hardcore_all_a45_b25");
    s.central = Central::VMC; s.corr = Correlations(true, true, false); s.qmax = 6; s.a = 41.5;
    CHECK(s.tag() == "vmc_ct_a41.5_b25");
    s.corr = Correlations(true, false, false);
    CHECK(s.tag() == "vmc_c_a41.5_b25");
    CHECK(!s.hard());
    Settings d;
    const double hw = 45. * std::pow(4., -1. / 3.) - 25. * std::pow(4., -2. / 3.);
    CHECK_NEAR(d.nu(4), 938. * hw / 197.327 / 197.327, 1e-14);
    CHECK(d.hard() && d.qmax == 18 && d.corr.central && d.corr.tensor && d.corr.spinisospin);

    // b may be negative (the fitted set softfitcorr is), hbar omega not
    d.b = -0.3632;
    CHECK_NEAR(d.nu(4), 938. * (45. * std::pow(4., -1. / 3.) + 0.3632 * std::pow(4., -2. / 3.)) / 197.327 / 197.327, 1e-14);
    CHECK(d.tag() == "hardcore_all_a45_b-0.3632");
    for (double b : {91., 1000.}) { // hbar omega = 0 for A = 8 and b = 2 a = 90
        options::Settings z;
        z.b = b;
        bool thrown = false;
        try {
            z.nu(8);
        } catch (const lca::Error&) {
            thrown = true;
        }
        CHECK(thrown);
    }

    const int nuclei[2][2] = {{4, 2}, {9, 4}};
    for (int in = 0; in < 2; in++) {
        const int A = nuclei[in][0], Z = nuclei[in][1], N = A - Z;
        NucleusIso nuc(DATA_MOSH_DIR, "/tmp", A, Z);
        const IsoMatrixElement pc(1., 1., 1., 1.);
        const lca::RelativeSelection all; // no selection
        std::vector<double> values; // np_p channel of the correlated norm, r^2 and kinetic energy for the four settings
        for (int hard = 1; hard >= 0; hard--) {
            for (int sub = 0; sub < 2; sub++) {
                Settings t; t.central = hard ? Central::HardCore : Central::VMC; t.a = 43.; t.b = 22.;
                t.corr = sub ? Correlations(true, true, false) : Correlations(true, true, true);
                const IsoMatrixElement norm = norm_iso_ob(&nuc, pc, t).sum_me_corr(all), r2 = rms_iso_ob(&nuc, pc, t).sum_me_corr(all),
                                       kin = kinenergy_iso_ob(&nuc, pc, t).sum_me_corr(all);
                for (const IsoMatrixElement& x : {norm, r2, kin}) values.push_back(x.getValue(2));
                // Settings::nu is the nu of the operator: mean-field kinetic energy = nu sum(2n+l+3/2)
                const IsoMatrixElement mf = kinenergy_iso_ob(&nuc, pc, t).sum_me_coefs(all);
                const double tot = mf.getValue(0) + mf.getValue(1) + mf.getValue(2) + mf.getValue(3);
                CHECK_NEAR(tot, t.nu(A) * (sum_K(Z) + sum_K(N)), 1e-6 * tot);
            }
        }
        // central type and correlation switches arrive at the operators: all four settings give different values
        for (size_t i = 0; i < values.size(); i++)
            for (size_t j = i + 3; j < values.size(); j += 3) CHECK(std::fabs(values[i] - values[j]) > 1e-3 * std::fabs(values[i]));
    }
    std::cout << "test_settings: ok" << std::endl;
    return test_report();
}
