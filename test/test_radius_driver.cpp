// Test of the `radius` driver (norms and rms radii of one nucleus): runs the executable (path in RADIUS_EXE) for 4He and 9Be (N != Z)
// and compares with
//  - the rms_calc reference table test/reference/rms4_light.txt (hard-core row: IPM and LCA3 radius of all nucleons, protons, neutrons, 1e-4 fm),
//  - the tabulated total norm of results/norms.dat (A, Z, total norm, rounded to 1e-3 there),
//  - the consistency mean field + correlated = total, mean-field norm 1 (all nucleons), the two layouts and the provenance header.
#include "check.h"
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#ifndef RADIUS_EXE
#error "RADIUS_EXE must be the path of the radius driver"
#endif
#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif
#ifndef REFERENCE_DIR
#error "REFERENCE_DIR must point at test/reference"
#endif
#ifndef RESULTS_DIR
#error "RESULTS_DIR must point at results"
#endif

static std::map<std::string, std::vector<double> > read_table(const std::string& file, bool* has_provenance) {
    std::map<std::string, std::vector<double> > t;
    std::ifstream in(file.c_str());
    std::string line;
    if (has_provenance) *has_provenance = false;
    while (std::getline(in, line)) {
        if (line.compare(0, 13, "# provenance:") == 0 && has_provenance) *has_provenance = true;
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        std::string key; double v; std::vector<double> vals;
        ss >> key;
        while (ss >> v) vals.push_back(v);
        t[key] = vals;
    }
    return t;
}

static bool exists(const std::string& f) { std::ifstream in(f.c_str()); return in.good(); }

int main() {
    char tmpl[] = "/tmp/radius_driverXXXXXX";
    const std::string dir = mkdtemp(tmpl);
    setenv("LCA_MOSH_DIR", DATA_MOSH_DIR, 1);
    setenv("LCA_CACHE_DIR", (dir + "/cache").c_str(), 1);
    setenv("LCA_RESULTS_DIR", (dir + "/results").c_str(), 1);
    CHECK(system(("mkdir -p " + dir + "/cache " + dir + "/results " + dir + "/out").c_str()) == 0);

    // rms4_light.txt: "<label> A Z allIPM allLCA allLCA2 allLCA3 pIPM pLCA1 pLCA2 pLCA3 nIPM nLCA1 nLCA2 nLCA3 ..."
    std::map<int, std::vector<double> > ref;
    {
        std::ifstream in(std::string(REFERENCE_DIR) + "/rms4_light.txt");
        std::string line;
        while (std::getline(in, line)) {
            if (line.compare(0, 5, "hard ") != 0) continue;
            std::istringstream ss(line.substr(5));
            std::vector<double> v; double x;
            while (ss >> x) v.push_back(x);
            ref[(int)v[0]] = v;
        }
    }
    // results/norms.dat: A Z pp nn np(p) np(n) p n total (rounded to 1e-3)
    std::map<int, double> normtab;
    {
        std::ifstream in(std::string(RESULTS_DIR) + "/norms.dat");
        std::string line;
        while (std::getline(in, line)) {
            std::istringstream ss(line);
            std::vector<double> v; double x;
            while (ss >> x) v.push_back(x);
            if (v.size() >= 9) normtab[(int)v[0]] = v[8];
        }
    }

    struct Case { int A, Z; const char* name; } cases[] = {{4, 2, "He4"}, {9, 4, "Be9"}};
    for (const Case& c : cases) {
        const std::string out = dir + "/out";
        std::ostringstream cmd;
        cmd << RADIUS_EXE << " " << c.A << " " << c.Z << " " << c.name << " hardcore " << out << " > /dev/null 2>&1";
        CHECK(system(cmd.str().c_str()) == 0);
        const std::string file = out + "/" + c.name + "/hardcore_all_a45_b25_q10/radius.dat";
        CHECK(exists(file));
        bool prov = false;
        std::map<std::string, std::vector<double> > t = read_table(file, &prov);
        CHECK(prov);
        CHECK(t.count("rms_all") && t.count("rms_p") && t.count("rms_n") && t.count("norm_all"));
        const std::vector<double>& r = ref[c.A];
        CHECK(r.size() >= 14);
        CHECK_NEAR(t["rms_all"][0], r[2], 1e-4);   // IPM
        CHECK_NEAR(t["rms_all"][1], r[5], 1e-4);   // LCA3
        CHECK_NEAR(t["rms_p"][0], r[6], 1e-4);
        CHECK_NEAR(t["rms_p"][1], r[9], 1e-4);
        CHECK_NEAR(t["rms_n"][0], r[10], 1e-4);
        CHECK_NEAR(t["rms_n"][1], r[13], 1e-4);
        const std::vector<double>& n = t["norm_all"];
        CHECK_NEAR(n[0], 1., 1e-9);                // mean-field norm of all nucleons
        CHECK_NEAR(n[0] + n[1], n[2], 1e-8);
        CHECK_NEAR(n[2], normtab[c.A], 1.5e-3);    // tabulated to 1e-3
        for (const char* ch : {"norm_pp", "norm_nn", "norm_np_p", "norm_np_n"}) {
            CHECK(t.count(ch));
            CHECK_NEAR(t[ch][0] + t[ch][1], t[ch][2], 1e-8);
        }
    }
    // legacy layout: file name in the output directory
    {
        std::ostringstream cmd;
        cmd << RADIUS_EXE << " 4 2 He4 hardcore " << dir << "/out layout=legacy > /dev/null 2>&1";
        CHECK(system(cmd.str().c_str()) == 0);
        CHECK(exists(dir + "/out/radius.He4.hardcore_all_a45_b25_q10.dat"));
    }
    const std::string rm = "rm -rf " + dir;
    if (std::system(rm.c_str()) != 0) return 1;
    return test_report();
}
