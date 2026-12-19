// Test of the legacy pair-based one-body momentum distribution (density_ob3 on NucleusAll/PP/NN/NP,
// selected with `obmd A Z name p|n|all pp|nn|np|all hardcore dir`), same setup as main/obmd.cpp
// (all correlations, hard core, hbar*omega = 45 A^-1/3 - 25 A^-2/3, qmax = 10).
//
//   test_obmd_legacy He3 | He4 (He3 ~60 s: 12 distributions; He4 ~25 s: all pairs only), test_obmd_legacy Li7 (proton and neutron distributions only)
//
// Checks (k grid of the writer, columns mf / corr / total):
//  - the nucleon-type selection is additive: t = +1 (protons) + t = -1 (neutrons) = t = 0 (all), for each pair type,
//  - the pair types partition the pairs: all = pp + nn + np, for each t,
//  - pp pairs contain no neutrons and nn pairs no protons (t = -1 on pp and t = +1 on nn vanish),
//  - np pairs: one proton and one neutron, so for N = Z the proton and neutron distributions are equal,
//  - 4He: the all-pairs / all-nucleons distribution agrees with the iso-code reference test/reference/obmd_He4_00.txt
//    (same physics, different code path: 0.5% tolerance),
//  - 4He: for N = Z, protons = neutrons for every pair type.
// Output goes to a temporary directory.
#include "check.h"
#include "nucleusall.h"
#include "nucleuspp.h"
#include "nucleusnn.h"
#include "nucleusnp.h"
#include "norm_ob.h"
#include "density_ob3.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include "density_iso_ob3.h"
#include "isomatrixelement.h"
#include <vector>
#include <array>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <iostream>
#include <cmath>
#include <cstdlib>
#include <unistd.h>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif
#ifndef REFERENCE_DIR
#error "REFERENCE_DIR must point at test/reference"
#endif

typedef std::vector<std::array<double, 4> > Table; // k, mf, corr, total (sorted by k)

static Table load(const std::string& fn) {
    Table t;
    std::ifstream in(fn.c_str());
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream s(line);
        std::array<double, 4> r;
        if (s >> r[0] >> r[1] >> r[2] >> r[3]) t.push_back(r);
    }
    std::sort(t.begin(), t.end());
    return t;
}

static std::string first_file(const std::string& dir, const std::string& pattern = "dens_ob4.*") {
    // the writer names the file after the selection; there is exactly one match per directory
    const std::string cmd = "ls " + dir + "/" + pattern + " 2>/dev/null | head -1";
    FILE* p = popen(cmd.c_str(), "r");
    char buf[1024] = {0};
    std::string r;
    if (p && fgets(buf, sizeof buf, p)) r = buf;
    if (p) pclose(p);
    while (!r.empty() && (r.back() == '\n' || r.back() == '\r')) r.pop_back();
    return r;
}

static double colmax(const Table& t, int c) {
    double m = 0;
    for (size_t i = 0; i < t.size(); ++i) m = std::max(m, std::fabs(t[i][c]));
    return m;
}

// a = b in all three columns, tolerance rel * column maximum of b (the files carry 4 significant digits, so sums
// of up to three tables agree to ~2e-4 of the maximum)
static void same(const Table& a, const Table& b, double rel, const std::string& what) {
    CHECK(!a.empty() && a.size() == b.size());
    if (a.empty() || a.size() != b.size()) { std::cerr << "  (" << what << ")" << std::endl; return; }
    for (int c = 1; c < 4; ++c) {
        const double tol = rel * std::max(colmax(b, c), 1e-30);
        for (size_t i = 0; i < a.size(); ++i) CHECK_NEAR(a[i][c], b[i][c], tol);
    }
}

static Table sum(const Table& a, const Table& b) {
    Table s = a;
    for (size_t i = 0; i < s.size() && i < b.size(); ++i) for (int c = 1; c < 4; ++c) s[i][c] += b[i][c];
    return s;
}

// legacy proton (lp) / neutron (ln) distributions vs iso-code ones (ip, in): same shape (constant ratio for the
// mean field and total columns where the distribution is > 2% of its maximum, to 1%), overall factor within 3% of 1
// (normalisation: all-nucleon norm in the legacy driver, per-isospin norm in iso), opposite deviation for p and n if N != Z.
static void compare_pn(const Table& lp, const Table& ln, const Table& ip, const Table& in, bool n_ne_z) {
    CHECK(!ip.empty() && !in.empty());
    const Table* leg[2] = {&lp, &ln};
    const Table* iso[2] = {&ip, &in};
    double ratio_tot[2] = {1, 1};
    for (int s = 0; s < 2; ++s) {
        CHECK(leg[s]->size() == iso[s]->size());
        if (leg[s]->size() != iso[s]->size() || leg[s]->empty()) continue;
        for (int c = 1; c < 4; c += 2) { // mean field and total
            double lo = 1e9, hi = -1e9;
            for (size_t i = 0; i < leg[s]->size(); ++i) {
                if (std::fabs((*iso[s])[i][c]) < 0.02 * colmax(*iso[s], c)) continue;
                const double r = (*leg[s])[i][c] / (*iso[s])[i][c];
                lo = std::min(lo, r); hi = std::max(hi, r);
            }
            CHECK(hi / lo - 1. < 1e-2);
            CHECK_NEAR(0.5 * (hi + lo), 1., 0.03);
            if (c == 3) ratio_tot[s] = 0.5 * (hi + lo);
        }
    }
    if (n_ne_z) CHECK((ratio_tot[0] - 1.) * (ratio_tot[1] - 1.) < 0);
}

int main(int argc, char** argv) {
    const std::string which = argc > 1 ? argv[1] : "He4";
    int A, Z;
    if (which == "Li7") { // only the proton / neutron distributions of all pairs, against the iso reference (N != Z, sensitive to T != T' terms)
        A = 7; Z = 3;
        char tm[] = "/tmp/test_obmd_legacy_XXXXXX";
        const std::string o = mkdtemp(tm);
        Nucleusall na(DATA_MOSH_DIR, o, A, Z);
        norm_ob n7(&na);
        norm_ob::norm_ob_params nb = {-1, -1, -1, -1, 0};
        const double nrm = n7.sum_me_pairs(&nb) + n7.sum_me_corr(&nb);
        Table lt[2];
        for (int ti = 0; ti < 2; ++ti) {
            const std::string dir = o + "/t" + std::to_string(ti);
            if (system(("mkdir -p " + dir).c_str()) != 0) return 2;
            density_ob3 d7(&na, true, true, true, nrm, 10);
            double mf, corr;
            std::vector<char> dd(dir.begin(), dir.end());
            dd.push_back(0);
            d7.write(dd.data(), "Li7", -1, -1, -1, -1, ti == 0 ? -1 : 1, &mf, &corr);
            lt[ti] = load(first_file(dir));
        }
        const std::string rd = std::string(REFERENCE_DIR) + "/obmd_Li7/";
        compare_pn(lt[1], lt[0], load(rd + "dens_iso_ob5.hard1.nu0.402109.00.111.Li7.-1-1-1-1.p"),
                   load(rd + "dens_iso_ob5.hard1.nu0.402109.00.111.Li7.-1-1-1-1.n"), true);
        if (system(("rm -rf " + o).c_str()) != 0) std::cerr << "could not remove " << o << std::endl;
        return test_report();
    }
    if (which == "He3") { A = 3; Z = 2; }
    else if (which == "He4") { A = 4; Z = 2; }
    else { std::cerr << "usage: test_obmd_legacy He3|He4|Li7" << std::endl; return 2; }

    char tmpl[] = "/tmp/test_obmd_legacy_XXXXXX";
    const std::string out = mkdtemp(tmpl);

    Nucleusall nall(DATA_MOSH_DIR, out, A, Z);
    NucleusPP npp(DATA_MOSH_DIR, out, A, Z);
    NucleusNN nnn(DATA_MOSH_DIR, out, A, Z);
    NucleusNP nnp(DATA_MOSH_DIR, out, A, Z);
    Nucleus* nuc[4] = {&nall, &npp, &nnn, &nnp};
    const char* nname[4] = {"all", "pp", "nn", "np"};

    // normalisation of the full (all pairs, all nucleons) distribution, as in the driver
    norm_ob no(&nall);
    norm_ob::norm_ob_params nob = {-1, -1, -1, -1, 0};
    const double norm_all = no.sum_me_pairs(&nob) + no.sum_me_corr(&nob);

    Table T[4][3]; // [pair type][t = -1, 0, +1]
    const int npt = (which == "He4") ? 1 : 4; // 4He: only the all-pairs distributions (cost), 3He: all pair types
    for (int p = 0; p < npt; ++p)
        for (int ti = 0; ti < 3; ++ti) {
            const int t = ti - 1;
            const std::string dir = out + "/" + nname[p] + "_t" + std::to_string(ti);
            if (system(("mkdir -p " + dir).c_str()) != 0) return 2;
            density_ob3 dob3(nuc[p], true, true, true, norm_all, 10);
            double mf, corr;
            std::vector<char> d(dir.begin(), dir.end());
            d.push_back(0);
            dob3.write(d.data(), which.c_str(), -1, -1, -1, -1, t, &mf, &corr);
            T[p][ti] = load(first_file(dir));
            CHECK(!T[p][ti].empty());
        }

    for (int p = 0; p < npt; ++p) same(sum(T[p][0], T[p][2]), T[p][1], 1e-3, std::string("n + p = all, ") + nname[p]);
    if (npt == 4) {
        for (int ti = 0; ti < 3; ++ti)
            same(sum(sum(T[1][ti], T[2][ti]), T[3][ti]), T[0][ti], 1e-3, "all = pp + nn + np, t index " + std::to_string(ti));

        // pp pairs have no neutrons, nn pairs no protons
        for (int c = 1; c < 4; ++c)
            for (size_t i = 0; i < T[1][0].size(); ++i) {
                CHECK_NEAR(T[1][0][i][c], 0., 1e-12);
                CHECK_NEAR(T[2][2][i][c], 0., 1e-12);
            }
        // and the pair types with the right nucleons are non-trivial
        CHECK(colmax(T[1][2], 3) > 1e-3);
        if (A - Z > 1) CHECK(colmax(T[2][0], 3) > 1e-3); // (no nn pairs for a single neutron)
    }

    if (A == 2 * Z) { // N = Z: protons and neutrons are equivalent in every pair type
        if (npt == 4) {
            same(T[3][0], T[3][2], 1e-3, "np: n = p");
            same(T[1][2], T[2][0], 1e-3, "pp protons = nn neutrons");
        }
        same(T[0][0], T[0][2], 1e-3, "all: n = p");
        // the totals of the iso-code reference (all pairs, all nucleons)
        const Table ref = load(std::string(REFERENCE_DIR) + "/obmd_He4_00.txt");
        const Table& mine = T[0][1];
        CHECK(!ref.empty());
        // the reference is on the same k grid; compare mf, corr, total within 0.5% of the column maximum
        if (ref.size() == mine.size())
            for (int c = 1; c < 4; ++c) {
                const double tol = 5e-3 * colmax(ref, c);
                for (size_t i = 0; i < ref.size(); ++i) CHECK_NEAR(mine[i][c], ref[i][c], tol);
            }
        else CHECK(ref.size() == mine.size());
    }

    // legacy proton / neutron distributions vs the iso code (obmd A Z name p|n all iso): same shape, the overall
    // factor differs by the choice of normalisation (all-nucleon norm in the legacy driver, per-isospin norm in iso).
    // This is sensitive to the sign of the isospin-flip (T != T') terms, which differ for protons and neutrons when N != Z.
    {
        const std::string isodir = out + "/iso";
        if (system(("mkdir -p " + isodir).c_str()) != 0) return 2;
        NucleusIso inuc(DATA_MOSH_DIR, isodir, A, Z);
        const int N = A - Z;
        const double d = double(A) * (A - 1);
        norm_iso_ob nois(&inuc, IsoMatrixElement(Z > 1 ? Z * (Z - 1.) / d : 1, N > 1 ? N * (N - 1.) / d : 1,
                         double(N) * Z / d, double(N) * Z / d), 45., 25., true, true, true, true);
        norm_iso_ob::norm_ob_params nobi = {-1, -1, -1, -1};
        IsoMatrixElement norm_iso = nois.sum_me_coefs(&nobi) + nois.sum_me_corr(&nobi);
        density_iso_ob3 diso(&inuc, norm_iso, 45., 25., true, true, true, true, 10);
        double mf, corr;
        diso.write(isodir, which, mf, corr, -1, -1, -1, -1, 1);
        const Table ip = load(first_file(isodir, "dens_iso_ob5.*.00.111.*.p"));
        const Table in = load(first_file(isodir, "dens_iso_ob5.*.00.111.*.n"));
        compare_pn(T[0][2], T[0][0], ip, in, A != 2 * Z);
    }

    if (system(("rm -rf " + out).c_str()) != 0) std::cerr << "could not remove " << out << std::endl;
    return test_report();
}
