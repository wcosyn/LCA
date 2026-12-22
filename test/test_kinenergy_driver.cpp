// Test of the `kinenergy` driver (isospin-resolved kinetic energy per nucleon): runs the executable (path in KINENERGY_EXE),
// reads its output table and compares with
//  - the closed form of the mean field: T_IPM = hbar^2/2m * nu * sum (2n+l+3/2) / A (all), per proton / per neutron for all_p / all_n
//    (4He and 9Be, N != Z),
//  - an independent assembly from kinenergy_iso_ob / norm_iso_ob with unit norms: T_LCA = sum_i w_i (K_i^mf + K_i^corr) / (A (n_i^mf + n_i^corr))
//    with the pair fractions w_i = n_i^mf (every channel normalised with its own norm),
//  - consistency of the rows (pp+nn+np_p+np_n = all, (pp+np_p) A/Z = all_p, ...), the two layouts and the provenance header.
#include "check.h"
#include "kinenergy_iso_ob.h"
#include "norm_iso_ob.h"
#include "nucleus_iso.h"
#include "shell.h"
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#ifndef KINENERGY_EXE
#error "KINENERGY_EXE must be the path of the kinenergy driver"
#endif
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

struct Row { double ipm, lca, mf, corr; };

static std::map<std::string, Row> read_table(const std::string& file, bool* has_provenance) {
    std::map<std::string, Row> t;
    std::ifstream in(file.c_str());
    std::string line;
    if (has_provenance) *has_provenance = false;
    while (std::getline(in, line)) {
        if (line.compare(0, 13, "# provenance:") == 0 && has_provenance) *has_provenance = true;
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        std::string ch; Row r;
        if (ss >> ch >> r.ipm >> r.lca >> r.mf >> r.corr) t[ch] = r;
    }
    return t;
}

int main() {
    char tmpl[] = "/tmp/kinenergy_driverXXXXXX";
    const std::string dir = mkdtemp(tmpl);
    setenv("LCA_MOSH_DIR", DATA_MOSH_DIR, 1);
    setenv("LCA_CACHE_DIR", (dir + "/cache").c_str(), 1);
    setenv("LCA_RESULTS_DIR", dir.c_str(), 1);
    const int nuclei[][2] = {{4, 2}, {9, 4}};
    const char* names[] = {"He4", "Be9"};
    for (int in = 0; in < 2; in++) {
        const int A = nuclei[in][0], Z = nuclei[in][1], N = A - Z;
        const std::string name = names[in];
        const std::string cmd = std::string(KINENERGY_EXE) + " " + std::to_string(A) + " " + std::to_string(Z) + " " + name + " hardcore " + dir + " layout=legacy > /dev/null 2>&1";
        CHECK(std::system(cmd.c_str()) == 0);
        const std::string tag = "hardcore_all_a45_b25_q10";
        bool prov = false;
        std::map<std::string, Row> t = read_table(dir + "/kinenergy_iso." + name + "." + tag + ".dat", &prov);
        CHECK(prov);
        CHECK(t.size() == 7);
        { std::ifstream j((dir + "/kinenergy." + name + "." + tag + ".provenance.json").c_str()); CHECK(j.good()); }

        const double hb2m = 20.7498;
        const double nu = 938. * (45. * std::pow(A, -1. / 3) - 25. * std::pow(A, -2. / 3)) / 197.327 / 197.327;
        // mean field closed form
        CHECK_NEAR(t["all"].ipm, hb2m * nu * (sum_K(Z) + sum_K(N)) / A, 1e-6 * t["all"].ipm);
        CHECK_NEAR(t["all_p"].ipm, hb2m * nu * sum_K(Z) / Z, 1e-6 * t["all_p"].ipm);
        CHECK_NEAR(t["all_n"].ipm, hb2m * nu * sum_K(N) / N, 1e-6 * t["all_n"].ipm);
        // consistency of the rows
        const double sumch = t["pp"].lca + t["nn"].lca + t["np_p"].lca + t["np_n"].lca;
        CHECK_NEAR(sumch, t["all"].lca, 1e-6 * sumch);
        CHECK_NEAR((t["pp"].lca + t["np_p"].lca) * A / Z, t["all_p"].lca, 1e-6 * sumch);
        CHECK_NEAR((t["nn"].lca + t["np_n"].lca) * A / N, t["all_n"].lca, 1e-6 * sumch);
        for (auto& kv : t) CHECK_NEAR(kv.second.mf + kv.second.corr, kv.second.lca, 1e-6 * std::fabs(kv.second.lca));
        CHECK(t["all"].lca > 1.5 * t["all"].ipm); // hard-core correlations add a lot of kinetic energy
        if (N == Z) { CHECK_NEAR(t["all_p"].lca, t["all_n"].lca, 1e-7 * t["all"].lca); CHECK_NEAR(t["np_p"].lca, t["np_n"].lca, 1e-7 * t["all"].lca); }
        else CHECK(std::fabs(t["np_p"].lca - t["np_n"].lca) > 1e-3 * t["np_p"].lca); // P.p term: np_p != np_n

        // independent assembly from the operators with unit norms
        NucleusIso nuc(DATA_MOSH_DIR, dir + "/cache", A, Z);
        const IsoMatrixElement one(1., 1., 1., 1.);
        kinenergy_iso_ob kin(&nuc, one, 45., 25., true, true, true, true);
        norm_iso_ob no(&nuc, one, 45., 25., true, true, true, true);
        kinenergy_iso_ob::kin_ob_params kp = {-1, -1, -1, -1};
        norm_iso_ob::norm_ob_params np = {-1, -1, -1, -1};
        const IsoMatrixElement km = kin.sum_me_coefs(&kp), kc = kin.sum_me_corr(&kp), nm = no.sum_me_coefs(&np), nc = no.sum_me_corr(&np);
        const char* chn[4] = {"pp", "nn", "np_p", "np_n"};
        for (int i = 0; i < 4; i++) {
            const double ref = nm.getValue(i) * (km.getValue(i) + kc.getValue(i)) / (nm.getValue(i) + nc.getValue(i)) / A * hb2m;
            CHECK_NEAR(t[chn[i]].lca, ref, 1e-6 * std::fabs(ref));
        }
    }

    // default (tree) layout, restricted correlation set: file in <outdir>/<name>/<tag>/kinenergy.dat, provenance json next to it
    {
        const std::string cmd = std::string(KINENERGY_EXE) + " 4 2 He4 vmc " + dir + " correlations=central > /dev/null 2>&1";
        CHECK(std::system(cmd.c_str()) == 0);
        bool prov = false;
        std::map<std::string, Row> c = read_table(dir + "/He4/vmc_c_a45_b25_q10/kinenergy.dat", &prov);
        CHECK(prov && c.size() == 7);
        // central only has less correlated kinetic energy than all correlations
        std::map<std::string, Row> a;
        const std::string cmd2 = std::string(KINENERGY_EXE) + " 4 2 He4 vmc " + dir + " layout=legacy > /dev/null 2>&1";
        CHECK(std::system(cmd2.c_str()) == 0);
        a = read_table(dir + "/kinenergy_iso.He4.vmc_all_a45_b25_q10.dat", nullptr);
        CHECK(a["all"].corr != c["all"].corr);
        CHECK_NEAR(a["all"].ipm, c["all"].ipm, 1e-9 * a["all"].ipm);
        { std::ifstream j((dir + "/He4/vmc_c_a45_b25_q10/kinenergy.provenance.json").c_str()); CHECK(j.good()); }
    }
    // central=vmc as a key (anywhere on the line, also --central=) instead of the positional argument: the same table
    {
        const std::string pos = std::string(KINENERGY_EXE) + " 4 2 He4 vmc " + dir + " layout=legacy > /dev/null 2>&1";
        CHECK(std::system(pos.c_str()) == 0);
        std::map<std::string, Row> a = read_table(dir + "/kinenergy_iso.He4.vmc_all_a45_b25_q10.dat", nullptr);
        CHECK(std::system(("rm -f " + dir + "/kinenergy_iso.He4.vmc_all_a45_b25_q10.dat").c_str()) == 0);
        const std::string key = std::string(KINENERGY_EXE) + " 4 2 He4 " + dir + " central=vmc layout=legacy > /dev/null 2>&1";
        CHECK(std::system(key.c_str()) == 0);
        std::map<std::string, Row> k1 = read_table(dir + "/kinenergy_iso.He4.vmc_all_a45_b25_q10.dat", nullptr); // exists again: the key form wrote it
        CHECK(a.size() == 7 && k1.size() == 7);
        for (auto& kv : a) CHECK_NEAR(kv.second.lca, k1[kv.first].lca, 1e-9 * std::fabs(kv.second.lca) + 1e-12);
        // --central= first on the line, with other options, tree layout
        const std::string key2 = std::string(KINENERGY_EXE) + " --central=vmc 4 2 He4 " + dir + " correlations=central layout=tree > /dev/null 2>&1";
        CHECK(std::system(key2.c_str()) == 0);
        std::map<std::string, Row> b = read_table(dir + "/He4/vmc_c_a45_b25_q10/kinenergy.dat", nullptr);
        CHECK(b.size() == 7 && b["all"].corr != a["all"].corr);
        // a wrong value and a doubled key are errors
        CHECK(std::system((std::string(KINENERGY_EXE) + " 4 2 He4 " + dir + " central=foo > /dev/null 2>&1").c_str()) != 0);
        CHECK(std::system((std::string(KINENERGY_EXE) + " 4 2 He4 " + dir + " central=vmc central=hard > /dev/null 2>&1").c_str()) != 0);
    }
    const std::string rm = "rm -rf " + dir;
    if (std::system(rm.c_str()) != 0) return 1;
    return test_report();
}
