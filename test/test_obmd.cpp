// Test of the one-body momentum distribution (density_iso_ob3), same setup as main/obmd.cpp
// (hard-core central + tensor + spin-isospin correlations, hbar*omega = 45 A^-1/3 - 25 A^-2/3, qmax = 10).
//
//   test_obmd He4 : fast (seconds). Checks that do not depend on a reference file:
//        - mean-field shape n_mf(k) ~ exp(-k^2/nu) [N_s + N_p 2k^2/(3 nu)] (4He: pure 1s),
//        - sum rule  int corr / int mf  =  (channel norm) - 1  (norm from the file header, grid cut at 4.9 fm^-1),
//        - file relations 00.p = 11 + (-11).p, 00.n = (-1-1) + (-11).n, 00 = 00.p + 00.n,
//        - regression pin against files written by this code (NOT an independent reference).
//   test_obmd Li7 : (~30 s with 8 threads) as C12 for an N != Z nucleus; the reference files were made with this code (regression pin,
//        N != Z np_p / np_n split; the correct assignment of the linear correlation terms is checked against the kinetic energy operator in test_kinenergy_iso).
//   test_obmd C12 : (~30 s with 8 threads) all 7 output files agree with the reference results
//        of 2026-12-22 (test/reference/obmd_C12, from C12/hardcore_all_a45_b25_q10/obmd.*.dat).
// Output goes to a temporary directory, never into the repository.
#include "check.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include "density_iso_ob3.h"
#include "isomatrixelement.h"
#include "provenance.h"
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
#include <unistd.h>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif
#ifndef REFERENCE_DIR
#error "REFERENCE_DIR must point at test/reference"
#endif

struct Dist {
    std::vector<std::array<double, 10> > row; // k, mf, corr, total, central, tensor, spin/iso, ce/te, ce/si, te/si
    std::vector<double> norm;                 // header: pp nn np_p np_n p n total
    bool ok = false;
};

static Dist load(const std::string& fn) {
    Dist d;
    std::ifstream in(fn.c_str());
    if (!in) { std::cerr << "cannot open " << fn << std::endl; return d; }
    std::string line;
    while (std::getline(in, line)) {
        if (line.compare(0, 8, "# norm =") == 0) {
            std::istringstream s(line.substr(8)); double x;
            while (s >> x) d.norm.push_back(x);
        } else if (!line.empty() && line[0] != '#') {
            std::istringstream s(line); std::array<double, 10> r; bool good = true;
            for (int i = 0; i < 10; ++i) if (!(s >> r[i])) good = false;
            if (good) d.row.push_back(r);
        }
    }
    std::sort(d.row.begin(), d.row.end());
    d.ok = !d.row.empty() && d.norm.size() == 7;
    return d;
}

static double colmax(const Dist& d, int c) {
    double m = 0; for (size_t i = 0; i < d.row.size(); ++i) m = std::max(m, std::fabs(d.row[i][c]));
    return m;
}

// all columns equal within rel * (max of that column in b)
static void compare(const Dist& a, const Dist& b, double rel, const std::string& what) {
    CHECK(a.ok && b.ok);
    if (!(a.ok && b.ok)) return;
    CHECK(a.row.size() == b.row.size());
    if (a.row.size() != b.row.size()) return;
    for (int c = 1; c < 10; ++c) {
        if (colmax(b, c) < 1e-10 * colmax(b, 3)) continue; // columns at the level of numerical noise (e.g. interference terms of pp for 7Li)
        const double tol = rel * colmax(b, c);
        for (size_t i = 0; i < a.row.size(); ++i) {
            CHECK_NEAR(a.row[i][0], b.row[i][0], 1e-12);
            const double x = a.row[i][c], y = b.row[i][c];
            if (std::fabs(x - y) > tol) {
                std::cerr << what << ": column " << c << " k=" << b.row[i][0] << " " << x << " vs " << y << std::endl;
                CHECK_NEAR(x, y, tol);
                return;
            } else CHECK_NEAR(x, y, tol);
        }
    }
    for (size_t j = 0; j < a.norm.size(); ++j) CHECK_NEAR(a.norm[j], b.norm[j], 2e-5 * std::fabs(b.norm[j]));
}

static double integral(const Dist& d, int c) { // int 4 pi k^2 f(k) dk, trapezoid
    double s = 0;
    for (size_t i = 1; i < d.row.size(); ++i) {
        const double k0 = d.row[i-1][0], k1 = d.row[i][0];
        s += 0.5 * (4 * M_PI * k0 * k0 * d.row[i-1][c] + 4 * M_PI * k1 * k1 * d.row[i][c]) * (k1 - k0);
    }
    return s;
}

static std::string fname(const std::string& dir, double nu, const std::string& sel, const std::string& nucl, const std::string& suffix) {
    std::ostringstream s;
    s << dir << "/dens_iso_ob5.hard1.nu" << nu << "." << sel << ".111." << nucl << ".-1-1-1-1" << suffix;
    return s.str();
}

// same as ob() in main/obmd.cpp
static void run(int A, int Z, const std::string& name, const std::string& outdir) {
    NucleusIso nuc(DATA_MOSH_DIR, outdir, A, Z);
    const int N = A - Z;
    const double d = double(A) * (A - 1);
    norm_iso_ob no(&nuc, IsoMatrixElement(Z > 1 ? Z * (Z - 1.) / d : 1, N > 1 ? N * (N - 1.) / d : 1,
                   double(N) * Z / d, double(N) * Z / d), 45., 25., true, true, true, true);
    norm_iso_ob::norm_ob_params nob = {-1, -1, -1, -1};
    IsoMatrixElement norm_all = no.sum_me_coefs(&nob) + no.sum_me_corr(&nob);
    density_iso_ob3 dob3(&nuc, norm_all, 45., 25., true, true, true, true, 10);
    double mf, corr;
    dob3.write(outdir, name, mf, corr, -1, -1, -1, -1, 1);
}

int main(int argc, char** argv) {
    const std::string which = argc > 1 ? argv[1] : "He4";
    char tmpl[] = "/tmp/test_obmd_XXXXXX";
    const std::string out = mkdtemp(tmpl);

    if (which == "He4") {
        provenance::init(argc, argv);
        provenance::set("A", 4); provenance::set("Z", 2); provenance::set("name", "He4");
        const double nu = 0.443898;
        run(4, 2, "He4", out);
        const char* sels[] = {"11", "-1-1", "-11", "00"};
        Dist pp = load(fname(out, nu, "11", "He4", "")), nn = load(fname(out, nu, "-1-1", "He4", ""));
        Dist npp = load(fname(out, nu, "-11", "He4", ".p")), npn = load(fname(out, nu, "-11", "He4", ".n"));
        Dist all = load(fname(out, nu, "00", "He4", "")), allp = load(fname(out, nu, "00", "He4", ".p")),
             alln = load(fname(out, nu, "00", "He4", ".n"));
        (void)sels;
        CHECK(pp.ok && nn.ok && npp.ok && npn.ok && all.ok && allp.ok && alln.ok);
        if (!(pp.ok && nn.ok && npp.ok && npn.ok && all.ok && allp.ok && alln.ok)) return 1;
        CHECK(all.row.size() == 50);
        {   // provenance header (all lines are comments, so load() above was unaffected)
            std::ifstream in(fname(out, nu, "00", "He4", "").c_str()); std::string l, text;
            while (std::getline(in, l)) text += l + "\n";
            CHECK(text.find("# provenance: command = ") != std::string::npos);
            CHECK(text.find("# provenance: A = 4\n") != std::string::npos);
            CHECK(text.find("# provenance: code = ") != std::string::npos);
        }
        CHECK_NEAR(all.row.front()[0], 0.0, 1e-12);
        CHECK_NEAR(all.row.back()[0], 4.9, 1e-9);

        // symmetric 4He: pp = nn, and np.p = np.n
        compare(pp, nn, 1e-6, "pp vs nn");
        compare(npp, npn, 1e-6, "np.p vs np.n");

        // mean field of a pure 1s shell: n(k) ~ exp(-k^2/nu)
        const Dist* chans[] = {&pp, &nn, &npp, &all};
        for (int c = 0; c < 4; ++c) {
            const Dist& d = *chans[c];
            const double mmax = colmax(d, 1);
            const double r0 = d.row[0][1];
            for (size_t i = 0; i < d.row.size(); ++i) {
                const double k = d.row[i][0];
                if (d.row[i][1] < 2e-3 * mmax) continue;
                CHECK_NEAR(d.row[i][1] / (r0 * std::exp(-k * k / nu)), 1.0, 5e-3);
            }
        }

        // sum rule: int corr / int mf = norm - 1 (grid cut at 4.9 fm^-1, hence 1% tolerance)
        CHECK_NEAR(integral(pp, 2) / integral(pp, 1), pp.norm[0] - 1, 0.01);
        CHECK_NEAR(integral(nn, 2) / integral(nn, 1), nn.norm[1] - 1, 0.01);
        CHECK_NEAR(integral(npp, 2) / integral(npp, 1), npp.norm[2] - 1, 0.01);
        CHECK_NEAR(integral(npn, 2) / integral(npn, 1), npn.norm[3] - 1, 0.01);
        CHECK_NEAR(integral(all, 2) / integral(all, 1), all.norm[6] - 1, 0.01);
        CHECK(all.norm[6] > 1.2 && all.norm[6] < 1.4);

        // total = mf + corr, and corr = sum of the correlation pieces (files hold 4-5 significant digits)
        for (size_t i = 0; i < all.row.size(); ++i) {
            const std::array<double, 10>& r = all.row[i];
            CHECK_NEAR(r[3], r[1] + r[2], 1e-3 * colmax(all, 3));
            CHECK_NEAR(r[2], r[4] + r[5] + r[6] + r[7] + r[8] + r[9], 1e-3 * colmax(all, 2));
        }

        // file relations (files are rounded to ~6 digits)
        for (size_t i = 0; i < all.row.size(); ++i)
            for (int c = 1; c < 4; ++c) {
                CHECK_NEAR(allp.row[i][c], pp.row[i][c] + npp.row[i][c], 2e-3 * colmax(allp, c));
                CHECK_NEAR(alln.row[i][c], nn.row[i][c] + npn.row[i][c], 2e-3 * colmax(alln, c));
                CHECK_NEAR(all.row[i][c], allp.row[i][c] + alln.row[i][c], 2e-3 * colmax(all, c));
            }

        // regression pin (generated by this code, not an independent reference)
        compare(all, load(std::string(REFERENCE_DIR) + "/obmd_He4_00.txt"), 1e-5, "He4 00 pin");
        compare(npp, load(std::string(REFERENCE_DIR) + "/obmd_He4_np_p.txt"), 1e-5, "He4 np.p pin");
    } else if (which == "C12" || which == "Li7") {
        // C12 (N = Z): all 7 files; Li7 (N != Z): in addition the proton and neutron parts of the np channel differ
        const bool c12 = which == "C12";
        const double nu = c12 ? 0.358596 : 0.402109;
        run(c12 ? 12 : 7, c12 ? 6 : 3, which, out);
        const std::string refdir = std::string(REFERENCE_DIR) + "/obmd_" + which;
        const char* sel[] = {"11", "-1-1", "-11", "-11", "00", "00", "00"};
        const char* suf[] = {"", "", ".p", ".n", "", ".p", ".n"};
        for (int i = 0; i < 7; ++i) {
            Dist mine = load(fname(out, nu, sel[i], which, suf[i]));
            Dist ref = load(fname(refdir, nu, sel[i], which, suf[i]));
            // both sets were written with the fixed quadrature rules: one unit in the last of the 4 printed digits is at most 1e-3
            compare(mine, ref, 1.01e-3, which + " " + sel[i] + suf[i]);
            if (mine.ok)
                CHECK_NEAR(integral(mine, 2) / integral(mine, 1), mine.norm[std::string(sel[i]) == "11" ? 0 : std::string(sel[i]) == "-1-1" ? 1 :
                           std::string(sel[i]) == "-11" ? (std::string(suf[i]) == ".p" ? 2 : 3) : 6] - 1, c12 ? 0.02 : 0.04); // larger tail beyond 4.9 fm^-1
        }
        if (!c12) { // N != Z: np_p and np_n distributions differ (the T = 0 <-> 1 interference term) while their norms are equal
            Dist p = load(fname(out, nu, "-11", which, ".p")), n = load(fname(out, nu, "-11", which, ".n"));
            double maxdiff = 0., maxval = 0.;
            for (size_t i = 0; i < p.row.size() && i < n.row.size(); ++i) {
                maxdiff = std::max(maxdiff, std::fabs(p.row[i][3] - n.row[i][3])); maxval = std::max(maxval, std::fabs(p.row[i][3]));
            }
            CHECK(maxdiff > 1e-2 * maxval);
        }
    } else {
        std::cerr << "usage: test_obmd He4|C12|Li7" << std::endl;
        return 2;
    }
    int rc = test_report();
    if (rc == 0) { std::string cmd = "rm -rf " + out; if (system(cmd.c_str())) {} }
    else std::cerr << "output kept in " << out << std::endl;
    return rc;
}
