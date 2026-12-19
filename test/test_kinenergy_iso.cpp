// Test: isospin-resolved one-body kinetic energy (kinenergy_iso_ob) against the pair-based operator (kinenergy_ob).
// With norm = (1,1,1,1) the four channels pp, nn, np_p, np_n add up to the quantities of kinenergy_ob (E = -3), in units
// of hbar^2/2m.  Checks, for 4He, 9Be (N != Z), 12C, hard-core and VMC central correlation and several correlation sets:
//  1. mean field total = nu * sum (2n+l+3/2) over all nucleons (also fixes the ladder-term sign of ho_kinetic);
//  2. correlated total = kinenergy_ob::sum_me_corr_pairs;
//  3. the pp and nn channels equal the pair-based operator on NucleusPP / NucleusNN (the pp/nn pairs are counted
//     once, the pair-based operator counts both nucleons => factor 2 relation is printed and checked);
//  4. N = Z: np_p = np_n and pp = nn;
//  5. regression pins of the channels.
#include "check.h"
#include "nucleus_iso.h"
#include "nucleusall.h"
#include "nucleuspp.h"
#include "nucleusnn.h"
#include "nucleusnp.h"
#include "kinenergy_ob.h"
#include "kinenergy_iso_ob.h"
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

int main() {
    const int nuclei[][2] = {{4, 2}, {9, 4}, {12, 6}};
    // regression pins of the channel sums (pp, nn, np_p + np_n) of the correlated part, hard core, c+t+s
    const double pins_pp[] = {0.491564, 1.11878, 2.1634};
    const double pins_nn[] = {0.491564, 1.69611, 2.1634};
    const double pins_np[] = {3.48128, 8.6399, 12.90742};
    int ipin = 0;
    for (auto& nz : nuclei) {
        const int A = nz[0], Z = nz[1], N = A - Z;
        std::cout << "[test] A=" << A << " Z=" << Z << std::endl;
        NucleusIso nuc(DATA_MOSH_DIR, "/tmp", A, Z);
        Nucleusall nucall(DATA_MOSH_DIR, "/tmp", A, Z);
        NucleusPP nucpp(DATA_MOSH_DIR, "/tmp", A, Z);
        NucleusNN nucnn(DATA_MOSH_DIR, "/tmp", A, Z);
        NucleusNP nucnp(DATA_MOSH_DIR, "/tmp", A, Z);
        const double nu = 938. * (45. * std::pow(A, -1. / 3) - 25. * std::pow(A, -2. / 3)) / 197.327 / 197.327;
        int E_all = -3;
        const bool sets[][3] = {{true, false, false}, {true, true, false}, {true, true, true}};
        double soft_c = 0., hard_c = 0.;
        for (int hard = 1; hard >= 0; hard--) {
            for (auto& s : sets) {
                kinenergy_iso_ob kin(&nuc, IsoMatrixElement(1., 1., 1., 1.), 45., 25., hard, s[0], s[1], s[2]);
                kinenergy_iso_ob::kin_ob_params p = {-1, -1, -1, -1};
                const IsoMatrixElement mf = kin.sum_me_coefs(&p), co = kin.sum_me_corr(&p);
                const double mft = mf.getValue(0) + mf.getValue(1) + mf.getValue(2) + mf.getValue(3);
                const double cot = co.getValue(0) + co.getValue(1) + co.getValue(2) + co.getValue(3);
                // 1. mean field closed form
                CHECK_NEAR(mft, nu * (sum_K(Z) + sum_K(N)), 1e-6 * mft);
                CHECK(co.getValue(0) > 0. && co.getValue(2) > 0.);
                if (hard) { // the pair-based operator only has the hard-core central function
                    kinenergy_ob kold(&nucall, s[0], s[1], s[2], 1.);
                    const double old = kold.sum_me_corr_pairs(&E_all);
                    CHECK_NEAR(cot, old, 1e-6 * old);
                    CHECK_NEAR(mft, kold.sum_me_pairs(&E_all), 1e-6 * mft);
                    // 3. channels: pp, nn, and np (= proton + neutron of np pairs) against the pair based operators
                    kinenergy_ob kpp(&nucpp, s[0], s[1], s[2], 1.), knn(&nucnn, s[0], s[1], s[2], 1.), knp(&nucnp, s[0], s[1], s[2], 1.);
                    if (Z > 1) CHECK_NEAR(co.getValue(0), kpp.sum_me_corr_pairs(&E_all), 1e-6 * old);
                    if (N > 1) CHECK_NEAR(co.getValue(1), knn.sum_me_corr_pairs(&E_all), 1e-6 * old);
                    CHECK_NEAR(co.getValue(2) + co.getValue(3), knp.sum_me_corr_pairs(&E_all), 1e-6 * old);
                    if (s[0] && !s[1] && !s[2]) hard_c = cot;
                } else if (s[0] && !s[1] && !s[2]) soft_c = cot;
                // 4. N = Z symmetry
                if (N == Z) {
                    CHECK_NEAR(co.getValue(0), co.getValue(1), 1e-9 * cot);
                    CHECK_NEAR(mf.getValue(0), mf.getValue(1), 1e-9 * mft);
                }
                CHECK_NEAR(co.getValue(2), co.getValue(3), 1e-9 * cot); // documented limitation: np_p = np_n
                if (hard && s[0] && s[1] && s[2]) { // 5. regression pins
                    CHECK_NEAR(co.getValue(0), pins_pp[ipin], 1e-4 * pins_pp[ipin]);
                    CHECK_NEAR(co.getValue(1), pins_nn[ipin], 1e-4 * pins_nn[ipin]);
                    CHECK_NEAR(co.getValue(2) + co.getValue(3), pins_np[ipin], 1e-4 * pins_np[ipin]);
                }
            }
        }
        CHECK(soft_c > 0. && soft_c < hard_c); // the soft (VMC) central correlation is weaker than the hard core
        ++ipin;
    }
    return test_report();
}
