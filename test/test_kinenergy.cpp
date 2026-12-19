// Test: one-body kinetic energy operator (kinenergy_ob, pair-based, legacy non-isospin classes).
// Units: sum_me_*_pairs return the total kinetic energy of all A nucleons in units of hbar^2/(2m)
// (fm^-2), so T [MeV] = 20.7498 * result (hbar^2/2m for the nucleon mass used in the code, 938 MeV).
//
// Checks
//  1. mean field = closed-form harmonic oscillator value nu * sum_occupied (2n+l+3/2), for all /
//     protons / neutrons (E = -3 / -1 / -2);
//  2. protons + neutrons = all, and p = n for N = Z, for mean field and correlated part;
//  3. regression pins of the correlated part (central + tensor, and central + tensor + spin-isospin);
//  3b. spin-isospin: the operator with all three correlations; mean field unchanged, p + n = all,
//     p = n for N = Z, correlated part larger than without spin-isospin;
//  4. consistency with the momentum distribution: T from the stored 4He n(k) (hard core, central +
//     tensor + their interference columns) is the same quantity, up to the high-k tail that the
//     table (k <= 4.9 fm^-1) cuts off, so the operator value must lie slightly above it;
//  5. independent check of the spin-isospin part: T = int k^4 n / int k^2 n from the 4He momentum
//     distribution on an extended grid (k <= 14.9 fm^-1, test/reference/obmd_He4_00_kmax15.txt), for the
//     four correlation sets {c}, {c,t}, {c,s}, {c,t,s} (subsets built from the file columns, which are
//     the separate terms of the same distribution), against the operator normalised with the norm of the
//     same set. They agree to 0.3% (the remaining difference is the n(k) beyond 14.9 fm^-1).
#include "check.h"
#include "nucleusall.h"
#include "kinenergy_ob.h"
#include "norm_ob.h"
#include "shell.h"
#include <cmath>
#include <fstream>
#include <algorithm>
#include <iostream>
#include <sstream>
#include <vector>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif
#ifndef REFERENCE_DIR
#error "REFERENCE_DIR must point at test/reference"
#endif

static const double HBAR2_2M = 20.7498; // MeV fm^2, as used in mainop.cpp

// sum of (2n+l+3/2) over `nuc` nucleons of ONE species filling Shell::shells (protons and neutrons
// fill the same table independently)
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
    // regression values of sum_me_corr_pairs(E=-3), norm = 1 (see header comment, point 3)
    const struct { int A, Z; double corr_all; } pins[] = {
        {2, 1, 0.784586}, {4, 2, 3.47842}, {9, 4, 9.3411}, {12, 6, 14.1092}, {16, 8, 21.6637}};
    // regression values of sum_me_corr_pairs(E=-3) with central + tensor + spin-isospin
    const double corr_iso_pins[] = {0.972612, 4.4644, 11.4548, 17.2342, 26.4013};
    int ipin = 0;
    double T4He_op = 0.;

    for (auto& pin : pins) {
        const int A = pin.A, Z = pin.Z, N = A - Z;
        std::cout << "[test] A=" << A << " Z=" << Z << std::endl;
        Nucleusall nuc(DATA_MOSH_DIR, "/tmp", A, Z);
        const double hw = 45. * std::pow(A, -1. / 3) - 25. * std::pow(A, -2. / 3);
        const double nu = 938. * hw / 197.327 / 197.327;
        kinenergy_ob kin(&nuc, true, true, false, 1.);
        int E_all = -3, E_p = -1, E_n = -2;

        // 1. mean field, closed form
        const double mf = kin.sum_me_pairs(&E_all), mfp = kin.sum_me_pairs(&E_p), mfn = kin.sum_me_pairs(&E_n);
        CHECK_NEAR(mf, nu * (sum_K(Z) + sum_K(N)), 1e-5 * nu * (sum_K(Z) + sum_K(N))); // shells are per nucleon species
        CHECK_NEAR(mfp, nu * sum_K(Z), 1e-5 * nu * sum_K(Z));
        CHECK_NEAR(mfn, nu * sum_K(N), 1e-5 * nu * sum_K(N));

        // 2. partition in protons and neutrons
        const double co = kin.sum_me_corr_pairs(&E_all), cop = kin.sum_me_corr_pairs(&E_p), con = kin.sum_me_corr_pairs(&E_n);
        CHECK_NEAR(mfp + mfn, mf, 1e-9);
        CHECK_NEAR(cop + con, co, 1e-6 * co);
        if (N == Z) { CHECK_NEAR(mfp, mfn, 1e-9); CHECK_NEAR(cop, con, 1e-6 * co); }
        CHECK(co > 0. && co > 0.2 * mf); // correlations raise the kinetic energy substantially

        // 3. regression pin
        CHECK_NEAR(co, pin.corr_all, 1e-4 * pin.corr_all);

        // 3b. spin-isospin correlations
        {
            kinenergy_ob kiniso(&nuc, true, true, true, 1.);
            const double ci = kiniso.sum_me_corr_pairs(&E_all), cip = kiniso.sum_me_corr_pairs(&E_p), cin = kiniso.sum_me_corr_pairs(&E_n);
            CHECK_NEAR(kiniso.sum_me_pairs(&E_all), mf, 1e-12); // the mean field does not depend on the correlations
            CHECK_NEAR(cip + cin, ci, 1e-6 * ci);
            if (N == Z) CHECK_NEAR(cip, cin, 1e-6 * ci);
            CHECK(ci > co);
            CHECK_NEAR(ci, corr_iso_pins[ipin], 1e-4 * corr_iso_pins[ipin]);
            ++ipin;
        }

        if (A == 4) { // 4. cross-check with n(k)
            norm_ob no(&nuc);
            norm_ob::norm_ob_params nob = {-1, -1, -1, -1, 0};
            const double norm = no.sum_me_pairs(&nob) + no.sum_me_corr(&nob);
            CHECK_NEAR(norm, 1.3268, 5e-4); // same total norm as results/norms.dat (isospin code)
            T4He_op = (mf + co) / norm * HBAR2_2M / A; // MeV per nucleon
        }
    }

    // T per nucleon from the stored momentum distribution, central + tensor (+ interference) only,
    // trapezoid rule on the k grid; normalised by the total integral of the same distribution
    {
        std::ifstream in(std::string(REFERENCE_DIR) + "/dens_iso_ob4_He4_hard_all.txt");
        CHECK(bool(in));
        std::string line;
        std::vector<double> k, mf, tot, c, t, ct;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream s(line);
            double kk, m, co, to, ce, te, si, cete, cesi, tesi;
            if (s >> kk >> m >> co >> to >> ce >> te >> si >> cete >> cesi >> tesi) {
                k.push_back(kk); mf.push_back(m); tot.push_back(to); c.push_back(ce); t.push_back(te); ct.push_back(cete);
            }
        }
        CHECK(k.size() == 50);
        double Ntot = 0., Tct = 0.;
        for (size_t i = 0; i + 1 < k.size(); i++) {
            const double dk = k[i + 1] - k[i];
            auto f = [&](const std::vector<double>& v, int p) { return 0.5 * dk * (std::pow(k[i], p) * v[i] + std::pow(k[i + 1], p) * v[i + 1]); };
            Ntot += 4 * M_PI * f(tot, 2);
            std::vector<double> sel(k.size());
            for (size_t j = 0; j < k.size(); j++) sel[j] = mf[j] + c[j] + t[j] + ct[j];
            Tct += 4 * M_PI * f(sel, 4);
        }
        const double Tfile = Tct / Ntot * HBAR2_2M;
        std::cout << "[test] 4He T/A: operator " << T4He_op << " MeV, n(k) table (k<=4.9) " << Tfile << " MeV" << std::endl;
        // the table misses the high-k tail, which only adds kinetic energy: operator slightly above it
        CHECK(T4He_op > Tfile);
        CHECK(T4He_op < 1.10 * Tfile);
    }

    // 5. T from n(k) on the extended grid vs the operator, for four sets of correlations (4He)
    {
        std::ifstream in(std::string(REFERENCE_DIR) + "/obmd_He4_00_kmax15.txt");
        CHECK(bool(in));
        std::string line;
        std::vector<std::vector<double> > rows; // k, mf, corr, total, central, tensor, spin/iso, ce/te, ce/si, te/si
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream s(line);
            std::vector<double> r(10);
            bool ok = true;
            for (double& x : r) if (!(s >> x)) ok = false;
            if (ok) rows.push_back(r);
        }
        std::sort(rows.begin(), rows.end());
        CHECK(rows.size() == 150);
        const struct { bool c, t, s; std::vector<int> cols; } sets[] = {
            {true, false, false, {1, 4}}, {true, true, false, {1, 4, 5, 7}},
            {true, false, true, {1, 4, 6, 8}}, {true, true, true, {1, 4, 5, 6, 7, 8, 9}}};
        const int A = 4, Z = 2;
        Nucleusall nuc(DATA_MOSH_DIR, "/tmp", A, Z);
        int E_all = -3;
        for (auto& set : sets) {
            double num = 0., den = 0.;
            for (size_t i = 0; i + 1 < rows.size(); i++) {
                const double dk = rows[i + 1][0] - rows[i][0];
                double f0 = 0., f1 = 0.;
                for (int c : set.cols) { f0 += rows[i][c]; f1 += rows[i + 1][c]; }
                num += 4 * M_PI * 0.5 * dk * (std::pow(rows[i][0], 4) * f0 + std::pow(rows[i + 1][0], 4) * f1);
                den += 4 * M_PI * 0.5 * dk * (std::pow(rows[i][0], 2) * f0 + std::pow(rows[i + 1][0], 2) * f1);
            }
            const double Ttable = num / den * HBAR2_2M;
            kinenergy_ob kin(&nuc, set.c, set.t, set.s, 1.);
            norm_ob no(&nuc, set.c, set.t, set.s);
            norm_ob::norm_ob_params nob = {-1, -1, -1, -1, 0};
            const double norm = no.sum_me_pairs(&nob) + no.sum_me_corr(&nob);
            const double Top = (kin.sum_me_pairs(&E_all) + kin.sum_me_corr_pairs(&E_all)) / norm * HBAR2_2M / A;
            std::cout << "[test] 4He T/A with correlations c=" << set.c << " t=" << set.t << " s=" << set.s << ": operator " << Top
                      << " MeV, n(k) table (k<=14.9) " << Ttable << " MeV" << std::endl;
            CHECK_NEAR(Top, Ttable, 5e-3 * Ttable);
        }
    }
    return test_report();
}
