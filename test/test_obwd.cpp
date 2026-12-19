// Test of the one-body Wigner distribution W(k,r) (wigner_iso_ob3), same setup as main/obwd.cpp
// (hard-core central + tensor + spin-isospin correlations, hbar*omega = 45 A^-1/3 - 25 A^-2/3, qmax = 10).
//
//   test_obwd He4 (~15 s with 8 threads):
//     - all 7 output files agree with a subsample (every 3rd k and r) of the 2018 reference results
//       wigner_iso_ob2.*.He4 in ~/Calculations/Momdistr/results (the current code reproduces them
//       bit-identically in the printed digits),
//     - symmetric 4He: pp = nn and np.p = np.n,
//     - the r-integral of W is the momentum distribution: int 4 pi r^2 W(k,r) dr = 4 pi n(k) for the
//       correlated and total columns (n(k) from the obmd regression pin test/reference/obmd_He4_00.txt),
//     - column convention total = mf/norm + corr (mf integrates to norm * 4 pi n_mf),
//     - rms: the r^2 moment of W (int d3k d3r r^2 W / int d3k d3r W) in the pp and np channels agrees with rms_iso_ob
//       (ratio of correlated to mean-field r^2, which cancels the truncation of the r < 3.9 fm, k < 4.9 fm^-1 grid),
//     - file relations 00.p = 11 + (-11).p, ...
// Output goes to a temporary directory, never into the repository.
#include "check.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include "wigner_iso_ob3.h"
#include "rms_iso_ob.h"
#include "isomatrixelement.h"
#include <vector>
#include <array>
#include <map>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <iostream>
#include <cmath>
#include <cstdlib>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif
#ifndef REFERENCE_DIR
#error "REFERENCE_DIR must point at test/reference"
#endif

typedef std::array<double, 11> Row; // k, r, mf, corr, total, central, tensor, spin/iso, ce/te, ce/si, te/si

struct Wig {
    std::vector<Row> row; // sorted by (k, r)
    std::vector<double> norm;
    bool ok = false;
};

static Wig load(const std::string& fn) {
    Wig d;
    std::ifstream in(fn.c_str());
    if (!in) { std::cerr << "cannot open " << fn << std::endl; return d; }
    std::string line;
    while (std::getline(in, line)) {
        if (line.compare(0, 7, "# norms") == 0) {
            std::istringstream s(line.substr(7)); double x;
            while (s >> x) d.norm.push_back(x);
        } else if (!line.empty() && line[0] != '#') {
            std::istringstream s(line); Row r; bool good = true;
            for (int i = 0; i < 11; ++i) if (!(s >> r[i])) good = false;
            if (good) d.row.push_back(r);
        }
    }
    std::sort(d.row.begin(), d.row.end());
    d.ok = !d.row.empty() && d.norm.size() == 7;
    return d;
}

static double colmax(const Wig& d, int c) {
    double m = 0; for (size_t i = 0; i < d.row.size(); ++i) m = std::max(m, std::fabs(d.row[i][c]));
    return m;
}

// every row of `sub` is found in `full` (same k, r) and agrees to rel * (column max of full)
static void compare_subset(const Wig& full, const Wig& sub, double rel, const std::string& what) {
    CHECK(full.ok && sub.ok);
    if (!(full.ok && sub.ok)) return;
    std::map<std::pair<long, long>, const Row*> idx;
    for (size_t i = 0; i < full.row.size(); ++i)
        idx[std::make_pair(std::lround(full.row[i][0] * 1e6), std::lround(full.row[i][1] * 1e4))] = &full.row[i];
    int bad = 0;
    for (size_t i = 0; i < sub.row.size(); ++i) {
        std::map<std::pair<long, long>, const Row*>::const_iterator it =
            idx.find(std::make_pair(std::lround(sub.row[i][0] * 1e6), std::lround(sub.row[i][1] * 1e4)));
        CHECK(it != idx.end());
        if (it == idx.end()) continue;
        for (int c = 2; c < 11; ++c) {
            const double tol = rel * colmax(sub, c) + 1e-300;
            const double x = (*it->second)[c], y = sub.row[i][c];
            if (std::fabs(x - y) > tol && bad++ < 5)
                std::cerr << what << ": col " << c << " k=" << sub.row[i][0] << " r=" << sub.row[i][1] << " " << x << " vs " << y << std::endl;
            CHECK_NEAR(x, y, tol);
        }
    }
    for (size_t j = 0; j < sub.norm.size(); ++j) CHECK_NEAR(full.norm[j], sub.norm[j], 2e-5 * sub.norm[j]);
}

static std::string fname(const std::string& dir, bool hard, double nu, const std::string& sel, const std::string& suffix) {
    std::ostringstream s;
    if (hard) s << dir << "/wigner_iso_ob2.hard1.nu" << nu << "." << sel << ".111.He4.-1-1-1-1" << suffix;
    else s << dir << "/wigner_iso_ob2." << sel << ".111.He4.-1-1-1-1" << suffix;
    return s.str();
}

// int 4 pi r^2 W(k,r) dr at fixed k (trapezoid), column c
static double rint(const Wig& w, double k, int c) {
    std::vector<std::pair<double, double> > v;
    for (size_t i = 0; i < w.row.size(); ++i)
        if (std::fabs(w.row[i][0] - k) < 1e-9) v.push_back(std::make_pair(w.row[i][1], w.row[i][c]));
    double s = 0;
    for (size_t i = 1; i < v.size(); ++i)
        s += 0.5 * (4 * M_PI * v[i-1].first * v[i-1].first * v[i-1].second + 4 * M_PI * v[i].first * v[i].first * v[i].second) * (v[i].first - v[i-1].first);
    return s;
}

// <r^2> of W on the (k,r) grid (trapezoid, measure 4 pi k^2 4 pi r^2), column c
static double r2moment(const Wig& w, int c) {
    std::vector<double> ks, rs;
    for (size_t i = 0; i < w.row.size(); ++i) {
        if (ks.empty() || std::fabs(ks.back() - w.row[i][0]) > 1e-9) ks.push_back(w.row[i][0]);
        if (std::fabs(w.row[i][0] - w.row[0][0]) < 1e-9) rs.push_back(w.row[i][1]);
    }
    std::vector<double> wk(ks.size(), 0.), wr(rs.size(), 0.);
    for (size_t i = 1; i < ks.size(); ++i) { wk[i] += 0.5 * (ks[i] - ks[i-1]); wk[i-1] += 0.5 * (ks[i] - ks[i-1]); }
    for (size_t i = 1; i < rs.size(); ++i) { wr[i] += 0.5 * (rs[i] - rs[i-1]); wr[i-1] += 0.5 * (rs[i] - rs[i-1]); }
    double I0 = 0, I2 = 0;
    for (size_t i = 0; i < ks.size(); ++i)
        for (size_t j = 0; j < rs.size(); ++j) {
            const double v = w.row[i * rs.size() + j][c] * wk[i] * ks[i] * ks[i] * wr[j] * rs[j] * rs[j];
            I0 += v; I2 += v * rs[j] * rs[j];
        }
    return I2 / I0;
}

int main(int argc, char** argv) {
    const std::string which = argc > 1 ? argv[1] : "He4";
    if (which != "He4") { std::cerr << "usage: test_obwd He4" << std::endl; return 2; }
    char tmpl[] = "/tmp/test_obwd_XXXXXX";
    const std::string out = mkdtemp(tmpl);
    const double nu = 0.443898;
    double code_ratio_pp = 0, code_ratio_np = 0;

    // same as ob() in main/obwd.cpp
    {
        const int A = 4, Z = 2, N = 2;
        NucleusIso nuc(DATA_MOSH_DIR, out, A, Z);
        const double d = double(A) * (A - 1);
        norm_iso_ob no(&nuc, IsoMatrixElement(Z * (Z - 1.) / d, N * (N - 1.) / d, double(N) * Z / d, double(N) * Z / d),
                       45., 25., true, true, true, true);
        norm_iso_ob::norm_ob_params nob = {-1, -1, -1, -1};
        IsoMatrixElement norm_all = no.sum_me_coefs(&nob) + no.sum_me_corr(&nob);
        wigner_iso_ob3 w(&nuc, norm_all, 45., 25., true, true, true, true, 10);
        double mf, corr;
        w.write(out, "He4", mf, corr, -1, -1, -1, -1);

        // rms_iso_ob per channel (same calls as main/rms_calc.cpp): ra = mean field / norm, rca = correlated / norm, per pair weight
        rms_iso_ob rms(&nuc, IsoMatrixElement(1., 1., 1., 1.), 45., 25., true, true, true, true);
        rms.nunorm(45., 25., norm_all);
        rms_iso_ob::rms_ob_params pr = {-1, -1, -1, -1};
        const IsoMatrixElement ra = rms.sum_me_coefs(&pr), rca = rms.sum_me_corr(&pr);
        // ratio (r^2 of mf+corr) / (r^2 of mf) for the pp (index 0) and np (index 2) channels
        code_ratio_pp = (ra.getValue(0) + rca.getValue(0)) / (ra.getValue(0) * norm_all.getValue(0));
        code_ratio_np = (ra.getValue(2) + rca.getValue(2)) / (ra.getValue(2) * norm_all.getValue(2));
    }

    const char* sel[] = {"11", "-1-1", "-11", "-11", "00", "00", "00"};
    const char* suf[] = {"", "", ".p", ".n", "", ".p", ".n"};
    Wig f[7];
    bool all_ok = true;
    for (int i = 0; i < 7; ++i) {
        f[i] = load(fname(out, true, nu, sel[i], suf[i]));
        all_ok = all_ok && f[i].ok;
    }
    CHECK(all_ok);
    if (!all_ok) return 1;
    CHECK(f[6].row.size() == 2500);

    // reference results (subsampled)
    for (int i = 0; i < 7; ++i)
        compare_subset(f[i], load(fname(std::string(REFERENCE_DIR) + "/obwd_He4", false, nu, sel[i], suf[i])), 1e-3,
                       std::string("He4 ") + sel[i] + suf[i]);

    // symmetric nucleus
    CHECK(f[0].row.size() == f[1].row.size());
    for (size_t i = 0; i < f[0].row.size(); ++i)
        for (int c = 2; c < 5; ++c) {
            CHECK_NEAR(f[0].row[i][c], f[1].row[i][c], 1e-6 * colmax(f[0], c));
            CHECK_NEAR(f[2].row[i][c], f[3].row[i][c], 1e-6 * colmax(f[2], c));
            // 00.p = 11 + (-11).p, 00.n = (-1-1) + (-11).n, 00 = 00.p + 00.n (files hold 4 digits)
            CHECK_NEAR(f[5].row[i][c], f[0].row[i][c] + f[2].row[i][c], 3e-3 * colmax(f[5], c));
            CHECK_NEAR(f[6].row[i][c], f[1].row[i][c] + f[3].row[i][c], 3e-3 * colmax(f[6], c));
            CHECK_NEAR(f[4].row[i][c], f[5].row[i][c] + f[6].row[i][c], 3e-3 * colmax(f[4], c));
        }

    // column convention: mf is the un-normalised mean field (integrates to the particle number), total = mf/norm + corr
    // with the channel norm from the header (pp, nn, np.p, np.n, 00.p, 00.n, 00 -> header entries 0, 1, 2, 3, 4, 5, 6)
    const int normidx[7] = {0, 1, 2, 3, 4, 5, 6};
    for (int j = 0; j < 7; ++j)
        for (size_t i = 0; i < f[j].row.size(); ++i) {
            const Row& r = f[j].row[i];
            CHECK_NEAR(r[2] / f[j].norm[normidx[j] == 4 || normidx[j] == 5 ? 6 : normidx[j]] + r[3], r[4], 3e-3 * colmax(f[j], 4));
        }

    // rms: pp is f[0], np.p is f[2]; mean-field r^2 vs the exact HO value 1.5/nu shows the grid truncation (~2%)
    const double mf_pp = r2moment(f[0], 2), tot_pp = r2moment(f[0], 4), tot_np = r2moment(f[2], 4), mf_np = r2moment(f[2], 2);
    CHECK_NEAR(mf_pp, 1.5 / nu, 0.03 * 1.5 / nu);
    CHECK_NEAR(mf_np, mf_pp, 1e-4); // 4-digit output
    CHECK_NEAR(tot_pp / mf_pp, code_ratio_pp, 5e-3 * code_ratio_pp);
    CHECK_NEAR(tot_np / mf_np, code_ratio_np, 5e-3 * code_ratio_np);
    CHECK_NEAR((tot_np / mf_np) / (tot_pp / mf_pp), code_ratio_np / code_ratio_pp, 2e-3 * code_ratio_np / code_ratio_pp);
    CHECK(code_ratio_np < code_ratio_pp && code_ratio_pp < 1.0);
    std::cout << "[test] r2 ratio corr/mf pp: Wigner " << tot_pp / mf_pp << " rms_iso_ob " << code_ratio_pp
              << ";  np: Wigner " << tot_np / mf_np << " rms_iso_ob " << code_ratio_np << std::endl;

    // marginal: int d^3r W(k,r) = n(k); correlated and total columns, where n(k) is not tiny
    // (the r grid ends at 3.9 fm; the observed ratio is 4 pi to 0.4%)
    std::ifstream pin((std::string(REFERENCE_DIR) + "/obmd_He4_00.txt").c_str());
    std::string line;
    std::vector<std::array<double, 4> > n; // k, mf, corr, total
    while (std::getline(pin, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream s(line); double k, mfv, cv, tv;
        if (s >> k >> mfv >> cv >> tv) { std::array<double, 4> a = {{k, mfv, cv, tv}}; n.push_back(a); }
    }
    CHECK(n.size() == 50);
    int tested = 0;
    for (size_t i = 0; i < n.size(); ++i) {
        if (n[i][3] < 1e-3 * n[0][3]) continue;
        ++tested;
        CHECK_NEAR(rint(f[4], n[i][0], 4) / (4 * M_PI * n[i][3]), 1.0, 6e-3);
        CHECK_NEAR(rint(f[4], n[i][0], 3) / (4 * M_PI * n[i][2]), 1.0, 6e-3);
        CHECK_NEAR(rint(f[4], n[i][0], 2) / (4 * M_PI * n[i][1] * f[4].norm[6]), 1.0, 6e-3); // mf is not divided by the norm
    }
    CHECK(tested > 20);

    int rc = test_report();
    if (rc == 0) { std::string cmd = "rm -rf " + out; if (system(cmd.c_str())) {} }
    else std::cerr << "output kept in " << out << std::endl;
    return rc;
}
