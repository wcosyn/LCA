// Regression test: one-body normalisation of the LCA wave function (norm_iso_ob), light nuclei.
//  - mean-field part reproduces the plain pair counts (so the unperturbed norm is exactly 1),
//  - correlations raise the norm, the hard-core ("standard") one more than the VMC one,
//  - all columns of results/norms.dat (standard correlations, hard=1) and results/norms_VMC.dat
//    (VMC central correlation, hard=0) are reproduced for A <= 18,
//  - the hard-core results agree with the table in J. Phys. G 42 (2015) 055104 / Vanhalst's thesis.
//  - `test_norms heavy` repeats the table check for the rows with 19 <= A <= 90 (sd/pf shells, partially filled shells
//    such as 27Al, 63Cu, 84Kr), ~10 s with 8 threads. The tracked table goes up to 208Pb (6 min for 208Pb, 28 s for 124Xe;
//    both were reproduced by hand, not part of the suite).
// Same setup as main/normob_iso.cpp (HO parameter hbar*omega = 45 A^-1/3 - 25 A^-2/3).
#include "check.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include "isomatrixelement.h"
#include <fstream>
#include <sstream>
#include <map>
#include <vector>
#include <iostream>
#include <iomanip>
#include <cmath>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif
#ifndef RESULTS_DIR
#error "RESULTS_DIR must point at results"
#endif

struct Norm {
    IsoMatrixElement mf, corr, prenorm; // mf/corr are per-pair-type norms, prenorm the pair-type weights
    int A, Z;
};

static Norm compute(int A, int Z, bool hard) {
    NucleusIso nuc(DATA_MOSH_DIR, "/tmp", A, Z);
    const int N = A - Z;
    const double d = double(A) * (A - 1);
    Norm r;
    r.A = A; r.Z = Z;
    r.prenorm = IsoMatrixElement(Z * (Z - 1.) / d, N * (N - 1.) / d, double(N) * Z / d, double(N) * Z / d);
    norm_iso_ob no(&nuc, r.prenorm, 45., 25., hard);
    norm_iso_ob::norm_ob_params nob = {-1, -1, -1, -1};
    r.mf = no.sum_me_coefs(&nob);
    r.corr = no.sum_me_corr(&nob);
    return r;
}

// the 7 columns of norms.dat after (A, Z): pp, nn, np(p), np(n), p, n, total
static std::vector<double> columns(const Norm& r) {
    const IsoMatrixElement t = r.mf + r.corr;
    const int N = r.A - r.Z;
    std::vector<double> c(7);
    if (r.A == 2) { // deuteron: only np exists, the driver writes the np value in every column
        for (int i = 0; i < 7; i++) c[i] = t.getValue(2);
        return c;
    }
    c[0] = t.getValue(0); c[1] = t.getValue(1); c[2] = t.getValue(2); c[3] = t.getValue(3);
    c[4] = t.norm_p(r.A, r.Z) * r.A / r.Z;
    c[5] = t.norm_n(r.A, r.Z) * r.A / N;
    c[6] = (t * r.prenorm).norm();
    return c;
}

typedef std::map<std::pair<int, int>, std::vector<double> > Table;

static Table read_table(const std::string& file) {
    Table t;
    std::ifstream in(file.c_str());
    CHECK(bool(in));
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream s(line);
        int A, Z;
        if (!(s >> A >> Z)) continue; // header / blank line
        std::vector<double> v(7);
        for (int i = 0; i < 7; i++) s >> v[i];
        if (s) t[std::make_pair(A, Z)] = v;
    }
    return t;
}

int main(int argc, char** argv) {
    // `test_norms heavy`: the table rows with 19 <= A <= 90 (about 10 s); default: the light nuclei and the A <= 3 special cases
    const bool heavy = argc > 1 && std::string(argv[1]) == "heavy";
    std::vector<std::pair<int, int> > nuclei;
    const Table standard = read_table(std::string(RESULTS_DIR) + "/norms.dat");
    const Table vmc = read_table(std::string(RESULTS_DIR) + "/norms_VMC.dat");
    if (heavy) {
        for (const auto& row : standard) if (row.first.first >= 19 && row.first.first <= 90) nuclei.push_back(row.first);
        CHECK(nuclei.size() >= 6);
    } else {
        const int light[][2] = {{2, 1}, {4, 2}, {9, 4}, {12, 6}, {16, 8}, {18, 8}};
        for (auto& nz : light) nuclei.push_back(std::make_pair(nz[0], nz[1]));
    }
    CHECK(standard.size() >= 6 && vmc.size() >= 6);
    if (standard.size() < 6 || vmc.size() < 6) {
        std::cerr << "cannot read " << RESULTS_DIR << "/norms.dat and norms_VMC.dat (tracked reference tables)" << std::endl;
        return test_report();
    }

    // J. Phys. G 42 055104 table (hard core), as quoted in main/normob_iso.cpp: total norm and the
    // pair-weighted pp, nn, np(p) contributions of (mean field + correlations) for 4He, 9Be, 12C, 16O
    const struct { int A, Z; double total, pp, nn, npp; } thesis[] = {
        {4, 2, 1.327, 0.210957, 0.210957, 0.452434},
        {9, 4, 1.384, 0.214777, 0.349298, 0.409779},
        {12, 6, 1.435, 0.296781, 0.296781, 0.42069},
        {16, 8, 1.527, 0.319414, 0.319414, 0.443892}};

    for (auto& nz : nuclei) {
        const int A = nz.first, Z = nz.second, N = A - Z;
        std::cout << "[test] A=" << A << " Z=" << Z << std::endl;
        Norm h = compute(A, Z, true), v = compute(A, Z, false);

        // mean field: weighted pair counts, total 1 (precision limited by the 7-digit Moshinsky files, whose
        // rounding errors accumulate with the number of terms: ~4e-5 for A = 84)
        const double mftol = heavy ? 1e-4 : 1e-6;
        for (const Norm* r : {&h, &v}) {
            const IsoMatrixElement mfw = r->mf * r->prenorm;
            const double d = double(A) * (A - 1);
            CHECK_NEAR(mfw.pp_res, Z * (Z - 1.) / d, mftol);
            CHECK_NEAR(mfw.nn_res, N * (N - 1.) / d, mftol);
            CHECK_NEAR(mfw.np_p_res, double(N) * Z / d, mftol);
            CHECK_NEAR(mfw.np_n_res, double(N) * Z / d, mftol);
            CHECK_NEAR(mfw.pp_res + mfw.nn_res + mfw.np_p_res + mfw.np_n_res, 1., mftol);
        }
        // correlations add norm; hard core adds more than VMC
        const double th = ((h.mf + h.corr) * h.prenorm).norm(), tv = ((v.mf + v.corr) * v.prenorm).norm();
        CHECK(tv > 1. && th > tv);

        // tabulated results (printed with 5 significant digits)
        const std::vector<double> ch = columns(h), cv = columns(v);
        const std::pair<int, int> k(A, Z);
        CHECK(standard.count(k) == 1 && vmc.count(k) == 1);
        if (standard.count(k) && vmc.count(k))
            for (int i = 0; i < 7; i++) {
                CHECK_NEAR(ch[i], standard.at(k)[i], 1.5e-4);
                CHECK_NEAR(cv[i], vmc.at(k)[i], 1.5e-4);
            }
        // np pairs: proton and neutron views of an np pair carry the same strength
        CHECK_NEAR(ch[2], ch[3], 1e-9);

        // published table (hard core)
        for (auto& t : thesis) if (t.A == A) { // (A=2 is not in this list)
            const IsoMatrixElement w = (h.mf + h.corr) * h.prenorm;
            CHECK_NEAR(w.norm(), t.total, 1e-3);
            CHECK_NEAR(w.pp_res, t.pp, 1e-3);
            CHECK_NEAR(w.nn_res, t.nn, 1e-3);
            CHECK_NEAR(w.np_p_res, t.npp, 1e-3);
        }
    }

    // Nuclei with Z=1 or N=1 have no pp or nn pairs. That channel's per-pair norm is 0/0; the code must
    // return a finite placeholder (mean field 1, correlated 0) instead of inf/NaN, which used to leak
    // into (mf+corr)*prenorm for 2H, 3H and 3He.
    const int few[][2] = {{2, 1}, {3, 1}, {3, 2}};
    for (auto& nz : few) {
        if (heavy) break;
        Norm r = compute(nz[0], nz[1], true);
        const bool nopp = (nz[1] == 1), nonn = (nz[0] - nz[1] == 1);
        const IsoMatrixElement t = r.mf + r.corr, w = t * r.prenorm;
        for (int i = 0; i < 4; i++) CHECK(std::isfinite(t.getValue(i)) && std::isfinite(w.getValue(i)));
        CHECK(std::isfinite(w.norm()) && w.norm() > 1.);
        if (nopp) { CHECK(r.mf.pp_res == 1. && r.corr.pp_res == 0.); CHECK(w.pp_res == 0.); }
        if (nonn) { CHECK(r.mf.nn_res == 1. && r.corr.nn_res == 0.); CHECK(w.nn_res == 0.); }
        // the existing channels keep their physical, correlated values (> 1)
        if (!nopp) CHECK(t.pp_res > 1.);
        if (!nonn) CHECK(t.nn_res > 1.);
        CHECK(t.np_p_res > 1. && t.np_n_res > 1.);
        // deuteron: total norm is the np norm; 1.1283 (standard) as in results/norms.dat
        if (nz[0] == 2) CHECK_NEAR(w.norm(), standard.at(std::make_pair(2, 1))[6], 1.5e-4);
    }
    return test_report();
}
