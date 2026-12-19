// Test: isospin-resolved one-body kinetic energy (kinenergy_iso_ob) against the pair-based operator (kinenergy_ob).
// With norm = (1,1,1,1) the four channels pp, nn, np_p, np_n add up to the quantities of kinenergy_ob (E = -3), in units
// of hbar^2/2m.  Checks, for 4He, 9Be (N != Z), 12C, hard-core and VMC central correlation and several correlation sets:
//  1. mean field total = nu * sum (2n+l+3/2) over all nucleons (also fixes the ladder-term sign of ho_kinetic);
//  2. correlated total = kinenergy_ob::sum_me_corr_pairs;
//  3. the pp, nn and np (np_p + np_n) channels equal the pair-based operator on NucleusPP / NucleusNN / NucleusNP;
//  4. N = Z: np_p = np_n and pp = nn;
//  5. regression pins of the channels;
//  6. proton / neutron split of the np channel (the T = 0 <-> 1 term P.p, cross_me): exact mean-field result
//     pp + np_p = nu sum_Z (2n+l+3/2), nn + np_n = nu sum_N (2n+l+3/2) also for N != Z (9Be);
//  7. cross_me is hermitian (swapping bra and ket moves the derivative between the correlation function and the oscillator
//     function: <1|l^+ O|2> = <2|O l|1>, and <1|l^+ O l|2> = <2|l^+ O l|1>), for each correlation type;
//  8. a constant spin-isospin correlation function reduces to a pure spin-isospin operator: the T-changing matrix element
//     must factorise as mf (1 + c w_A)(1 + c w_B), w = (4S-3)(4T-3) of the bra / ket (tests the isospin weights);
//  9. 9Be per-channel T per nucleon from the operator against T = int k^4 n / int k^2 n of the channel momentum
//     distributions (extended-grid run of density_iso_ob3, see the table in the code).
#include "check.h"
#include "nucleus_iso.h"
#include "nucleusall.h"
#include "nucleuspp.h"
#include "nucleusnn.h"
#include "nucleusnp.h"
#include "kinenergy_ob.h"
#include "kinenergy_iso_ob.h"
#include "norm_iso_ob.h"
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

/// exposes the protected T = 0 <-> 1 matrix element and the correlation function tables of kinenergy_iso_ob to the test
struct KinTest : public kinenergy_iso_ob {
    using kinenergy_iso_ob::kinenergy_iso_ob;
    double cross(const IsoPaircoef& a, const IsoPaircoef& b, bool corr_bra, bool corr_ket) { return cross_me(a, b, corr_bra, corr_ket); }
    /// replace the spin-isospin correlation function by the constant c0
    void set_constant_spinisospin(double c0) {
        for (int i = 0; i < 11; i++) spinisospin_pow_norm[i] = 0.;
        spinisospin_pow_norm[0] = c0;
        exp_s = 0.;
    }
};

/// T per nucleon [MeV] of each channel (pp, nn, np_p, np_n) normalised with the norm of the same correlation set (as the channel
/// normalised momentum distribution files of obmd)
static void channel_T(NucleusIso& nuc, bool c, bool t, bool s, double T[4]) {
    const int A = nuc.getA();
    KinTest kin(&nuc, IsoMatrixElement(1., 1., 1., 1.), 45., 25., true, c, t, s);
    norm_iso_ob no(&nuc, IsoMatrixElement(1., 1., 1., 1.), 45., 25., true, c, t, s);
    kinenergy_iso_ob::kin_ob_params p = {-1, -1, -1, -1};
    norm_iso_ob::norm_ob_params q = {-1, -1, -1, -1};
    const IsoMatrixElement km = kin.sum_me_coefs(&p), kc = kin.sum_me_corr(&p), nm = no.sum_me_coefs(&q), nc = no.sum_me_corr(&q);
    for (int i = 0; i < 4; i++) T[i] = (km.getValue(i) + kc.getValue(i)) / (A * (nm.getValue(i) + nc.getValue(i))) * 20.7498;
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
                // 6. proton / neutron split: mean field exact for protons (pp + np_p) and neutrons (nn + np_n), also for N != Z
                CHECK_NEAR(mf.getValue(0) + mf.getValue(2), nu * sum_K(Z), 1e-6 * mft);
                CHECK_NEAR(mf.getValue(1) + mf.getValue(3), nu * sum_K(N), 1e-6 * mft);
                if (N == Z) CHECK_NEAR(co.getValue(2), co.getValue(3), 1e-9 * cot);
                else        CHECK(std::fabs(co.getValue(2) - co.getValue(3)) > 1e-4 * cot); // np_p != np_n through the P.p term
                if (hard && s[0] && s[1] && s[2]) { // 5. regression pins
                    CHECK_NEAR(co.getValue(0), pins_pp[ipin], 1e-4 * pins_pp[ipin]);
                    CHECK_NEAR(co.getValue(1), pins_nn[ipin], 1e-4 * pins_nn[ipin]);
                    CHECK_NEAR(co.getValue(2) + co.getValue(3), pins_np[ipin], 1e-4 * pins_np[ipin]);
                    if (N != Z) { // 9Be: the split of the np channel
                        CHECK_NEAR(co.getValue(2), 4.30057, 1e-4 * 4.30057);
                        CHECK_NEAR(co.getValue(3), 4.33934, 1e-4 * 4.33934);
                    }
                }
            }
        }
        CHECK(soft_c > 0. && soft_c < hard_c); // the soft (VMC) central correlation is weaker than the hard core
        ++ipin;
    }
    // ---- 9Be: T = 0 <-> 1 term, internal consistency and comparison with n(k) ----
    {
        std::cout << "[test] 9Be proton/neutron split" << std::endl;
        NucleusIso nuc(DATA_MOSH_DIR, "/tmp", 9, 4);
        const bool sets[][3] = {{true, false, false}, {false, true, false}, {false, false, true}};
        // 7. hermiticity of the cross term for each correlation type separately
        for (auto& st : sets) {
            KinTest kin(&nuc, IsoMatrixElement(1., 1., 1., 1.), 45., 25., true, st[0], st[1], st[2]);
            long nonzero = 0;
            for (const auto& v : nuc.getIsoPaircoefs()) {
                const IsoPaircoef* p1 = &v.second;
                for (auto it = p1->getLinksmap().begin(); it != p1->getLinksmap().end(); ++it) {
                    const IsoPaircoef* p2 = it->first;
                    if (p1->getT() == p2->getT()) continue;
                    const double a = kin.cross(*p1, *p2, true, false), b = kin.cross(*p2, *p1, false, true);
                    CHECK_NEAR(a, b, 1e-10);
                    CHECK_NEAR(kin.cross(*p1, *p2, true, true), kin.cross(*p2, *p1, true, true), 1e-10);
                    CHECK_NEAR(kin.cross(*p1, *p2, false, false), kin.cross(*p2, *p1, false, false), 1e-10);
                    if (std::fabs(a) > 1e-5) nonzero++;
                }
            }
            CHECK(nonzero > 5); // the test is not vacuous
        }
        // 8. constant spin-isospin correlation function: factorisation with the isospin weights of bra and ket
        {
            const double c0 = 0.37;
            KinTest kin(&nuc, IsoMatrixElement(1., 1., 1., 1.), 45., 25., true, false, false, true);
            kin.set_constant_spinisospin(c0);
            long nonzero = 0;
            for (const auto& v : nuc.getIsoPaircoefs()) {
                const IsoPaircoef* p1 = &v.second;
                for (auto it = p1->getLinksmap().begin(); it != p1->getLinksmap().end(); ++it) {
                    const IsoPaircoef* p2 = it->first;
                    if (p1->getT() == p2->getT()) continue;
                    const int S = p1->getS();
                    const double wA = (4 * S - 3) * (4 * p1->getT() - 3), wB = (4 * S - 3) * (4 * p2->getT() - 3);
                    const double mf = kin.cross(*p1, *p2, false, false);
                    CHECK_NEAR(kin.cross(*p1, *p2, true, false), mf * c0 * wA, 1e-10);
                    CHECK_NEAR(kin.cross(*p2, *p1, true, false), mf * c0 * wB, 1e-10); // = right(p1, p2)
                    CHECK_NEAR(kin.cross(*p1, *p2, true, true), mf * c0 * c0 * wA * wB, 1e-10);
                    if (std::fabs(mf) > 1e-5) nonzero++;
                }
            }
            CHECK(nonzero > 5);
        }
        // 9. T per nucleon of the four channels (hard core), against T = int k^4 n / int k^2 n of the channel momentum distributions
        // (obmd Be9, k grid extended to 14.9 fm^-1, mean-field column set to 0 beyond 6 fm^-1 where it only holds numerical noise;
        // the missing tail and the trapezoid sum put the n(k) numbers within ~0.05 MeV; momentum distribution code with the
        // linear correlation terms assigned to the correlated coefficient set, see ROADMAP)
        const struct { bool c, t, s; double nk[4]; } ref[] = {
            {true, false, false, {22.884, 23.046, 25.253, 26.097}},
            {true, true, false, {23.342, 23.513, 34.881, 35.569}},
            {true, false, true, {23.922, 24.024, 26.524, 27.422}},
            {true, true, true, {24.341, 24.460, 34.987, 35.742}}};
        for (auto& r : ref) {
            double T[4];
            channel_T(nuc, r.c, r.t, r.s, T);
            std::cout << "[test] T/nucleon pp nn np_p np_n: operator " << T[0] << " " << T[1] << " " << T[2] << " " << T[3]
                      << "  n(k) " << r.nk[0] << " " << r.nk[1] << " " << r.nk[2] << " " << r.nk[3] << std::endl;
            for (int i = 0; i < 4; i++) CHECK_NEAR(T[i], r.nk[i], 0.1);
            // the proton-neutron difference of the np channel is the sensitive quantity (this is the P.p term)
            CHECK_NEAR(T[3] - T[2], r.nk[3] - r.nk[2], 0.02);
        }
    }
    return test_report();
}
