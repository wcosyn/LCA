// Cross-check of the correlated terms of the Wigner distribution (wigner_iso_ob3) and of the rms operator (rms_iso_ob)
// against the one-body momentum distribution (density_iso_ob3) for the p-shell nuclei 12C (N = Z) and 7Li (N != Z), where
// the angular structure (L, l_p, l_q) is richer than for 4He (test_obwd covers 4He against the 2018 reference).
// The three operators are coded separately, so agreement tests the angular structure of the get_me_corr_* functions:
//   - marginal: int d^3r W(k,r) = n(k), for every channel (pp, nn, np.p, np.n) and for every column (correlated, central, tensor,
//     spin/iso and the three interference columns), with all correlations switched on;
//   - r^2 moment: <r^2> of W (ratio total / mean field, which cancels most of the truncation of the grid, k < 4.9 fm^-1) agrees
//     with rms_iso_ob for every channel, with central, tensor, spin-isospin and all correlations on their own.
//   - r^2 moment of the tensor/spin-isospin interference column on its own against the interference part of rms_iso_ob (it had
//     the wrong sign in rms_iso_ob and rms_ob, 1e-4 fm in the radius: invisible in the comparison of the totals above).
// The interference columns are the sensitive part: with the arguments of the radial correlation functions of the c-t, c-s and
// s-t terms in the wrong order (the convention of wigner_iso_ob_integrand3::get is the opposite of density_iso_ob_integrand3::get)
// the central/spin-isospin column of 7Li had the proton and neutron channels interchanged (4.5% of that column).
// For N != Z the pp, nn and all-nucleon r^2 (every correlation set) is also compared with the legacy pair-based rms_ob to 1e-9;
// the legacy np proton / neutron values lack the R.r cross term and are only printed.
// Output goes to a temporary directory.
#include "check.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include "wigner_iso_ob3.h"
#include "density_iso_ob3.h"
#include "rms_iso_ob.h"
#include "nucleusall.h"
#include "norm_ob.h"
#include "rms_ob.h"
#include "nucleusall.h"
#include "nucleuspp.h"
#include "nucleusnn.h"
#include "nucleusnp.h"
#include "isomatrixelement.h"
#include <vector>
#include <array>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdlib>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

typedef std::array<double, 11> WRow;  // k, r, mf, corr, total, central, tensor, spin/iso, ce/te, ce/si, te/si
typedef std::array<double, 10> NRow;  // k, mf, corr, total, central, tensor, spin/iso, ce/te, ce/si, te/si

static bool load(const std::string& fn, std::vector<WRow>* w, std::vector<NRow>* n) {
    std::ifstream in(fn.c_str());
    if (!in) { std::cerr << "cannot open " << fn << std::endl; return false; }
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream s(line);
        if (w) { WRow r; bool ok = true; for (int i = 0; i < 11; ++i) ok = ok && bool(s >> r[i]); if (ok) w->push_back(r); }
        else { NRow r; bool ok = true; for (int i = 0; i < 10; ++i) ok = ok && bool(s >> r[i]); if (ok) n->push_back(r); }
    }
    if (w) std::sort(w->begin(), w->end()); else std::sort(n->begin(), n->end());
    return true;
}

// int 4 pi r^2 W(k,r) dr at fixed k (trapezoid), column c
static double rint(const std::vector<WRow>& w, double k, int c) {
    std::vector<std::pair<double, double> > v;
    for (size_t i = 0; i < w.size(); ++i) if (std::fabs(w[i][0] - k) < 1e-9) v.push_back(std::make_pair(w[i][1], w[i][c]));
    double s = 0;
    for (size_t i = 1; i < v.size(); ++i)
        s += 0.5 * (4 * M_PI * v[i-1].first * v[i-1].first * v[i-1].second + 4 * M_PI * v[i].first * v[i].first * v[i].second) * (v[i].first - v[i-1].first);
    return s;
}

// <r^2> of W on the (k,r) grid (trapezoid, measure k^2 r^2), column c; divided by the integral of the column unless normalised = false
static double r2moment(const std::vector<WRow>& w, int c, bool normalised = true) {
    std::vector<double> ks, rs;
    for (size_t i = 0; i < w.size(); ++i) {
        if (ks.empty() || std::fabs(ks.back() - w[i][0]) > 1e-9) ks.push_back(w[i][0]);
        if (std::fabs(w[i][0] - w[0][0]) < 1e-9) rs.push_back(w[i][1]);
    }
    std::vector<double> wk(ks.size(), 0.), wr(rs.size(), 0.);
    for (size_t i = 1; i < ks.size(); ++i) { wk[i] += 0.5 * (ks[i] - ks[i-1]); wk[i-1] += 0.5 * (ks[i] - ks[i-1]); }
    for (size_t i = 1; i < rs.size(); ++i) { wr[i] += 0.5 * (rs[i] - rs[i-1]); wr[i-1] += 0.5 * (rs[i] - rs[i-1]); }
    double I0 = 0, I2 = 0;
    for (size_t i = 0; i < ks.size(); ++i)
        for (size_t j = 0; j < rs.size(); ++j) {
            const double v = w[i * rs.size() + j][c] * wk[i] * ks[i] * ks[i] * wr[j] * rs[j] * rs[j];
            I0 += v; I2 += v * rs[j] * rs[j];
        }
    return normalised ? I2 / I0 : I2;
}

static std::string fname(const std::string& pre, const std::string& dir, double nu, const std::string& sel, const std::string& flags,
                         const std::string& name, const std::string& post, const std::string& suffix) {
    std::ostringstream s;
    s << dir << "/" << pre << ".hard1.nu" << nu << "." << sel << "." << flags << "." << name << post << suffix;
    return s.str();
}

int main(int argc, char** argv) {
    const std::string which = argc > 1 ? argv[1] : "Li7";
    int A, Z;
    if (which == "Li7") { A = 7; Z = 3; } else if (which == "C12") { A = 12; Z = 6; }
    else { std::cerr << "usage: test_obwd_corr Li7|C12" << std::endl; return 2; }
    const int N = A - Z;
    char tmpl[] = "/tmp/test_obwd_corr_XXXXXX";
    const std::string out = mkdtemp(tmpl);
    const double hw = 45. * std::pow(A, -1. / 3) - 25. * std::pow(A, -2. / 3);
    const double nu = 938. * hw / 197.327 / 197.327;
    const double d = double(A) * (A - 1);

    NucleusIso nuc(DATA_MOSH_DIR, out, A, Z);
    const IsoMatrixElement prenorm(Z * (Z - 1.) / d, N * (N - 1.) / d, double(N) * Z / d, double(N) * Z / d);

    struct Cfg { const char* flags; bool c, t, s; };
    const Cfg cfgs[] = {{"100", true, false, false}, {"010", false, true, false}, {"001", false, false, true}, {"111", true, true, true}};
    const char* chname[4] = {"pp", "nn", "np.p", "np.n"};
    const char* sel[4] = {"11", "-1-1", "-11", "-11"};
    const char* suf[4] = {"", "", ".p", ".n"};
    double maxdev_marg = 0, maxdev_r2 = 0;

    for (const Cfg& cf : cfgs) {
        norm_iso_ob no(&nuc, prenorm, 45., 25., true, cf.c, cf.t, cf.s);
        norm_iso_ob::norm_ob_params nob = {-1, -1, -1, -1};
        const IsoMatrixElement norm_all = no.sum_me_coefs(&nob) + no.sum_me_corr(&nob);
        double mf, corr;
        wigner_iso_ob3 w(&nuc, norm_all, 45., 25., true, cf.c, cf.t, cf.s, 10);
        w.write(out, which, mf, corr, -1, -1, -1, -1);
        const bool all = cf.c && cf.t && cf.s;
        if (all) { density_iso_ob3 dob(&nuc, norm_all, 45., 25., true, cf.c, cf.t, cf.s, 10); dob.write(out, which, mf, corr, -1, -1, -1, -1, 1); }

        rms_iso_ob rms(&nuc, norm_all, 45., 25., true, cf.c, cf.t, cf.s);
        rms_iso_ob::rms_ob_params pr = {-1, -1, -1, -1};
        const IsoMatrixElement ra = rms.sum_me_coefs(&pr), rca = rms.sum_me_corr(&pr);

        // correlated r^2 of the tensor/spin-isospin interference alone: (t and s) - (t) - (s)
        IsoMatrixElement r2_ts;
        if (all) {
            rms_iso_ob rts(&nuc, norm_all, 45., 25., true, false, true, true), rt(&nuc, norm_all, 45., 25., true, false, true, false),
                rs(&nuc, norm_all, 45., 25., true, false, false, true);
            r2_ts = rts.sum_me_corr(&pr) + (rt.sum_me_corr(&pr) + rs.sum_me_corr(&pr)) * (-1.);
        }

        if (N != Z) {
            // The legacy pair-based rms_ob is independent of both iso operators. It has no R.r cross term (r_p^2 - r_n^2 = 2 R.r
            // for an np pair), so its proton and neutron values of the np pairs are equal by construction; everything else must agree
            // with rms_iso_ob to rounding, for every correlation set: pp, nn and the all-nucleon sum (the cross term cancels there).
            // The np_p / np_n split is validated against the Wigner r^2 moment below (ROADMAP #85, was "2e-3 discrepancy").
            Nucleusall na(DATA_MOSH_DIR, out, A, Z);
            NucleusPP npp(DATA_MOSH_DIR, out, A, Z);
            NucleusNN nnn(DATA_MOSH_DIR, out, A, Z);
            NucleusNP nnp(DATA_MOSH_DIR, out, A, Z);
            const IsoMatrixElement mfn = ra * norm_all, corn = rca * norm_all;
            struct Sel { Nucleus* nu; int t; int ch; const char* nm; };
            const Sel sels[] = {{&npp, 1, 0, "pp"}, {&nnn, -1, 1, "nn"}};
            for (const Sel& sl : sels) {
                rms_ob lro(sl.nu, cf.c, cf.t, cf.s, 1.);
                rms_ob::rms_ob_params p; p.nA = p.nB = p.lA = p.lB = -1; p.t = sl.t;
                const double a = lro.sum_me_coefs(&p), b = lro.sum_me_corr(&p);
                const double iso = (ra.getValue(sl.ch) + rca.getValue(sl.ch)) / ra.getValue(sl.ch);
                CHECK_NEAR((a + b) / a / iso, 1.0, 1e-9);
            }
            {
                rms_ob lro(&na, cf.c, cf.t, cf.s, 1.);
                rms_ob::rms_ob_params p; p.nA = p.nB = p.lA = p.lB = -1; p.t = 0;
                const double a = lro.sum_me_coefs(&p), b = lro.sum_me_corr(&p);
                double mfs = 0, cs = 0;
                for (int c = 0; c < 4; ++c) { mfs += mfn.getValue(c); cs += corn.getValue(c); }
                CHECK_NEAR(a / mfs, 1.0, 1e-9);                       // mean field, all nucleons
                CHECK_NEAR((a + b) / a / ((mfs + cs) / mfs), 1.0, 1e-9); // with correlations
                std::cout << "[test] " << which << " " << cf.flags << " all nucleons r2 total/mf: legacy rms_ob " << (a + b) / a << " rms_iso_ob " << (mfs + cs) / mfs << std::endl;
            }
            for (int t = 1; t >= -1; t -= 2) { // np pairs: the legacy proton and neutron values are identical, the iso ones differ by the cross term
                rms_ob lro(&nnp, cf.c, cf.t, cf.s, 1.);
                rms_ob::rms_ob_params p; p.nA = p.nB = p.lA = p.lB = -1; p.t = t;
                const double a = lro.sum_me_coefs(&p), b = lro.sum_me_corr(&p);
                const int ch = t == 1 ? 2 : 3;
                std::cout << "[test] " << which << " " << cf.flags << " np " << (t == 1 ? "proton " : "neutron") << " r2 total/mf: legacy rms_ob " << (a + b) / a << " rms_iso_ob " << (ra.getValue(ch) + rca.getValue(ch)) / ra.getValue(ch) << " (cross term)" << std::endl;
            }
        }

        for (int ch = 0; ch < 4; ++ch) {
            std::vector<WRow> wg;
            CHECK(load(fname("wigner_iso_ob2", out, nu, sel[ch], cf.flags, which, ".-1-1-1-1", suf[ch]), &wg, nullptr));
            if (wg.empty()) continue;
            // r^2 moment: (total / mean field) of W against rms_iso_ob, per channel
            const double code = (ra.getValue(ch) + rca.getValue(ch)) / (ra.getValue(ch) * norm_all.getValue(ch));
            const double wig = r2moment(wg, 4) / r2moment(wg, 2);
            maxdev_r2 = std::max(maxdev_r2, std::fabs(wig / code - 1));
            std::cout << "[test] " << which << " corr " << cf.flags << " " << chname[ch] << " r2 ratio: Wigner " << wig << " rms_iso_ob " << code << std::endl;
            // central (and all) correlations: grid truncation, mainly k < 4.9 fm^-1 (on a grid twice as large in k and r all
            // channels agree to 1e-4)
            CHECK_NEAR(wig / code, 1.0, (cf.c ? 3e-3 : 1.5e-3));

            if (!all) continue;
            // tensor/spin-isospin interference relative to the mean field (column 10 is divided by the norm, column 2 is not);
            // about 1e-5 ... 2e-4 of the mean field; zero for the pp pairs of 7Li
            const double ts_code = r2_ts.getValue(ch) / ra.getValue(ch);
            const double ts_wig = r2moment(wg, 10, false) * norm_all.getValue(ch) / r2moment(wg, 2, false);
            CHECK_NEAR(ts_wig, ts_code, 0.03 * std::fabs(ts_code) + 1e-7);
            if (ch >= 2) CHECK(std::fabs(ts_code) > 1e-5); // the check above must not be empty
            std::cout << "[test] " << which << " " << chname[ch] << " tensor/spin-isospin r2 / mean field: Wigner " << ts_wig << " rms_iso_ob " << ts_code << std::endl;
            std::vector<NRow> ob;
            CHECK(load(fname("dens_iso_ob5", out, nu, sel[ch], cf.flags, which, ".-1-1-1-1", suf[ch]), nullptr, &ob));
            if (ob.empty()) continue;
            // marginal int d^3r W = n(k), column by column (corr = 3 <-> 2, central ... te/si = 5..10 <-> 4..9)
            // every column on its own scale; columns that vanish identically (pp has no central/tensor or tensor/spin-isospin
            // interference: 1e-19 noise) are skipped
            double corrmax = 0;
            for (size_t i = 0; i < ob.size(); ++i) corrmax = std::max(corrmax, std::fabs(4 * M_PI * ob[i][2]));
            for (int c = 3; c < 11; ++c) {
                if (c == 4) continue;  // total (mean field / norm + corr), same as the correlated column plus the mean field
                double colmax = 0;
                for (size_t i = 0; i < ob.size(); ++i) colmax = std::max(colmax, std::fabs(4 * M_PI * ob[i][c - 1]));
                if (colmax < 1e-9 * corrmax) continue;
                double dev = 0;
                for (size_t i = 0; i < ob.size(); ++i) dev = std::max(dev, std::fabs(rint(wg, ob[i][0], c) - 4 * M_PI * ob[i][c - 1]));
                maxdev_marg = std::max(maxdev_marg, dev / colmax);
                CHECK_NEAR(dev / colmax, 0.0, 1.5e-3);
                std::cout << "[test] " << which << " " << chname[ch] << " column " << c << " max |int W - 4 pi n| / max |4 pi n| = " << dev / colmax << std::endl;
            }
        }
    }
    std::cout << "[test] max marginal deviation " << maxdev_marg << ", max r2 deviation " << maxdev_r2 << std::endl;
    int rc = test_report();
    if (rc == 0) { std::string cmd = "rm -rf " + out; if (system(cmd.c_str())) {} }
    else std::cerr << "output kept in " << out << std::endl;
    return rc;
}
