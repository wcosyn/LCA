// Regression/physics test: root-mean-square radii of the LCA (rms_iso_ob), light nuclei.
//  - mean-field (IPM) rms for protons, neutrons and all nucleons against the closed-form harmonic
//    oscillator result <r^2> = sum_occupied (2n+l+3/2)/nu, computed here independently of the code,
//  - all columns of test/reference/rms4_light.txt (rows of ~/Calculations/Momdistr/results/rms4.txt:
//    hard, soft and fitted central-correlation / oscillator parameters, A = 4, 9, 12, 16; the 9Be and 12C rows were recomputed
//    after the sign fix of the tensor/spin-isospin interference, changes <= 2e-4 fm; the *fit* rows after the refit of a, b in #122),
//  - mean-field p and n radii of 18O, 27Al, 48Ca against the closed form (R.r term of the np pairs),
//  - physics: correlations shrink the rms, hard core more than VMC; p = n for N = Z; n > p for 9Be.
// Reproduces main/rms_calc.cpp (same parameter sets, operators built from Settings).
#include "check.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include "rms_iso_ob.h"
#include "isomatrixelement.h"
#include "shell.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif
#ifndef REFERENCE_DIR
#error "REFERENCE_DIR must point at test/reference"
#endif

struct Config { bool hard; double a, b; };

// harmonic-oscillator <r^2> of the mean field for `nuc` nucleons filling Shell::shells in order
static double ho_r2(int nuc, double nu) {
    double sum = 0.; int left = nuc;
    for (size_t i = 0; i < Shell::shells.size() && left > 0; i++) {
        const Shell& s = Shell::shells[i];
        const int occ = std::min(left, s.getTwo_j() + 1);
        sum += occ * (2 * s.getN() + s.getL() + 1.5);
        left -= occ;
    }
    return sum / nuc / nu;
}

int main() {
    // label -> configuration, in the order used by main/rms_calc.cpp (hardness carries over)
    const std::vector<std::pair<std::string, Config> > configs = {
        {"hard", {true, 45., 25.}}, {"soft", {false, 45., 25.}},
        {"MFfit", {false, 41.5063, 15.8653}}, {"MFfitcorr", {false, 40.0461, 2.6625}},
        {"hardfit", {true, 37.9150, 15.0630}}, {"hardfitcorr", {true, 36.7124, 4.0470}},
        {"softfit", {false, 37.8482, 11.9910}}, {"softfitcorr", {false, 36.4215, -0.3632}}};

    // reference rows: (label, A) -> 17 numbers after Z
    std::map<std::pair<std::string, int>, std::vector<double> > ref;
    {
        std::ifstream in(std::string(REFERENCE_DIR) + "/rms4_light.txt");
        CHECK(bool(in));
        std::string line;
        while (std::getline(in, line)) {
            std::istringstream s(line);
            std::string label; int A, Z;
            if (!(s >> label >> A >> Z)) continue;
            std::vector<double> v(16);
            for (double& x : v) s >> x;
            if (s) ref[std::make_pair(label, A)] = v;
        }
    }
    CHECK(ref.size() == 32);

    const int nuclei[][2] = {{4, 2}, {9, 4}, {12, 6}, {16, 8}};
    for (auto& nz : nuclei) {
        const int A = nz[0], Z = nz[1], N = A - Z;
        std::cout << "[test] A=" << A << " Z=" << Z << std::endl;
        NucleusIso nuc(DATA_MOSH_DIR, "/tmp", A, Z);
        const double d = double(A) * (A - 1);
        const IsoMatrixElement prenorm(Z * (Z - 1.) / d, N * (N - 1.) / d, double(N) * Z / d, double(N) * Z / d);

        std::map<std::string, std::vector<double> > res;
        for (auto& cfg : configs) {
            const bool hard = cfg.second.hard; const double a = cfg.second.a, b = cfg.second.b;
            options::Settings st;
            st.central = hard ? options::Central::HardCore : options::Central::VMC; st.a = a; st.b = b;
            norm_iso_ob no(&nuc, prenorm, st);
            norm_iso_ob::norm_ob_params nob = {-1, -1, -1, -1};
            const IsoMatrixElement norm = no.sum_me_coefs(&nob) + no.sum_me_corr(&nob);
            rms_iso_ob::rms_ob_params pr = {-1, -1, -1, -1};
            rms_iso_ob rms_all(&nuc, norm, st);
            const IsoMatrixElement ra = rms_all.sum_me_coefs(&pr), rca = rms_all.sum_me_corr(&pr);
            const IsoMatrixElement rn = ra * norm, tot = (ra + rca) * norm;

            // same quantities, in the same order, as the columns written by calcrms()
            std::vector<double> c;
            const double rIPM = std::sqrt(rn.getValue(6));
            const double rLCA2 = std::sqrt(tot.getValue(6) / norm.norm(A, Z));
            const double rLCA = std::sqrt((tot.getValue(4) / norm.norm_p(A, Z) * Z + tot.getValue(5) / norm.norm_n(A, Z) * N) / A);
            const double rLCA3 = std::sqrt((ra + rca).getValue(6));
            const double rIPMp = std::sqrt(rn.getValue(4) * A / Z), rIPMn = std::sqrt(rn.getValue(5) * A / N);
            const double p1 = std::sqrt(tot.getValue(4) / norm.norm_p(A, Z)), p2 = std::sqrt(tot.getValue(4) / norm.norm(A, Z) * A / Z),
                         p3 = std::sqrt((ra + rca).getValue(4) * A / Z);
            const double n1 = std::sqrt(tot.getValue(5) / norm.norm_n(A, Z)), n2 = std::sqrt(tot.getValue(5) / norm.norm(A, Z) * A / N),
                         n3 = std::sqrt((ra + rca).getValue(5) * A / N);
            c = {rIPM, rLCA, rLCA2, rLCA3, rIPMp, p1, p2, p3, rIPMn, n1, n2, n3, rIPMn - rIPMp, n1 - p1, n2 - p2, n3 - p3};
            res[cfg.first] = c;

            // table reproduced (4 decimals printed; differences are rounded independently: 2e-4)
            auto it = ref.find(std::make_pair(cfg.first, A));
            CHECK(it != ref.end());
            if (it != ref.end())
                for (int i = 0; i < 16; i++) CHECK_NEAR(c[i], it->second[i], i < 12 ? 1e-4 : 2e-4);

            // correlations shrink the radius
            CHECK(c[1] < c[0] && c[2] < c[0] && c[5] < c[4] && c[9] < c[8]);
            // mean field closed form: p, n and all nucleons
            if (cfg.first == "hard" || cfg.first == "soft") {
                const double nu = 938. * (45. * std::pow(A, -1. / 3) - 25. * std::pow(A, -2. / 3)) / 197.327 / 197.327;
                const double rp2 = ho_r2(Z, nu), rn2 = ho_r2(N, nu);
                CHECK_NEAR(rIPMp, std::sqrt(rp2), 2e-4 * std::sqrt(rp2));
                CHECK_NEAR(rIPMn, std::sqrt(rn2), 2e-4 * std::sqrt(rn2));
                CHECK_NEAR(rIPM, std::sqrt((Z * rp2 + N * rn2) / A), 2e-4 * rIPM);
            }
            if (N == Z) { CHECK_NEAR(rIPMp, rIPMn, 1e-9); CHECK_NEAR(p1, n1, 1e-6); CHECK_NEAR(rLCA, rLCA2, 1e-6); }
        }
        CHECK(res["hard"][1] < res["soft"][1]); // hard-core correlations shrink the nucleus more
        if (A == 9) CHECK(res["hard"][9] > res["hard"][5]); // 9Be: neutron rms > proton rms
    }
    // Mean-field proton and neutron radii of open-shell and N != Z nuclei with n > 0 orbitals against the closed form: tests the R.r term
    // of rms_iso_ob::get_me between T = 0 and T = 1 (wrong Laguerre coefficients there gave -0.0012 fm for p in 18O and -0.0047 fm in
    // 48Ca; the nuclei above have too few n > 0 pairs to see it). The tolerance is the cutoff of small coefficients in the pair setup.
    const int open_nuclei[][2] = {{18, 8}, {27, 13}, {48, 20}};
    for (auto& nz : open_nuclei) {
        const int A = nz[0], Z = nz[1], N = A - Z;
        NucleusIso nuc(DATA_MOSH_DIR, "/tmp", A, Z);
        const double d = double(A) * (A - 1);
        const IsoMatrixElement prenorm(Z * (Z - 1.) / d, N * (N - 1.) / d, double(N) * Z / d, double(N) * Z / d);
        options::Settings st; // a = 45, b = 25
        rms_iso_ob::rms_ob_params pr = {-1, -1, -1, -1};
        const IsoMatrixElement r2 = rms_iso_ob(&nuc, prenorm, st).sum_me_coefs(&pr) * prenorm;
        const double nu = st.nu(A);
        const double p = std::sqrt(r2.getValue(4) * A / Z), n = std::sqrt(r2.getValue(5) * A / N);
        std::cout << "[test] A=" << A << " mean field p " << p << " exact " << std::sqrt(ho_r2(Z, nu)) << "  n " << n << " exact " << std::sqrt(ho_r2(N, nu)) << std::endl;
        CHECK_NEAR(p, std::sqrt(ho_r2(Z, nu)), 5e-5);
        CHECK_NEAR(n, std::sqrt(ho_r2(N, nu)), 5e-5);
    }
    return test_report();
}
