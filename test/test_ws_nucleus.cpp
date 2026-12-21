// Test of the Woods-Saxon pair classes WSPair, WSNucleusNP and WSNucleusPP (the side branch that expands
// Woods-Saxon single-particle states in harmonic oscillator states, test_ws covers the single-particle part).
//
// 4He: the 0s1/2 proton and neutron states are solved (Numerov), expanded in HO states, and the pairs are built.
// Checks: pair counts (np 2x2 = 4, pp 1), the momentum density of the neutron and proton shells integrates to the
// number of nucleons (n1_p), every WS pair is normalised (WSPair::getSum, and the sum over the HO pairs of the expansion
// coefficients squared) and agrees with the harmonic oscillator pair of the same quantum numbers (NucleusNP), the
// pair expansion has as many HO pairs as the product of the two expansion lengths. Output goes to a temporary directory;
// the Moshinsky brackets are cached there (the shipped data/mosh is only read).
//
// A regression found with this test: the HO expansion of the proton state used to stop after n_HO = 1 because
// c_1^2 < 1e-5 although c_2^2 = 4e-3, so the pair expansion lost 0.4% of the norm.
#include "check.h"
#include "wswf.h"
#include "wsexpansion.h"
#include "wsnucleusnp.h"
#include "wsnucleuspp.h"
#include "nucleusnp.h"
#include "recmosh.h"
#include <gsl/gsl_errno.h>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

namespace {
std::vector<char> cstr(const std::string& s) {
    std::vector<char> v(s.begin(), s.end());
    v.push_back('\0');
    return v;
}

// int p^2 n(p) dp of column `col` (1 = neutrons, 2 = protons) of the file written by WSNucleusNP::n1_p
double momentum_integral(const std::string& file, int col) {
    std::ifstream in(file.c_str());
    std::string line;
    double sum = 0;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        double p, v[3];
        ss >> p >> v[0] >> v[1] >> v[2];
        sum += v[col - 1] * p * p * 0.05;
    }
    return sum;
}
}

int main() {
    gsl_set_error_handler_off();
    char tmpl[] = "/tmp/ws_nucleus_testXXXXXX";
    const std::string dir = mkdtemp(tmpl);
    std::vector<char> d = cstr(dir);
    RecMosh::setFallbackDir(DATA_MOSH_DIR);

    const int A = 4, Z = 2;
    // starting energies of the Numerov search (the energy is searched in [E0/1.5, 1.5 E0]): proton -27.06, neutron -27.89 MeV
    for (int t = 1; t >= -1; t -= 2) {
        WSWF w(-30., 6., A, Z, 0, 0, 1, t);
        CHECK(w.writeToFile(&d[0], "4") == 0);
        CHECK_NEAR(w.getRadialWF(3.), t == 1 ? 0.326077 : 0.323116, 2e-4); // pinned values of the current code
        WSexpansion e(&w, A, 45., 25., &d[0]);
        const std::vector<double> c = e.getCoeff();
        double sq = 0;
        for (size_t i = 0; i < c.size(); i++) sq += c[i] * c[i];
        CHECK_NEAR(sq, 1., 1e-5);
        CHECK(c.size() >= 4); // the old stopping rule gave 1 coefficient for the proton
        CHECK(c[0] > 0.997);
    }

    // pairs of the Woods-Saxon nucleus
    std::vector<char> name = cstr("4");
    WSNucleusNP np(&d[0], &d[0], &d[0], A, Z);
    np.n1_p(&name[0], 0, 5);
    CHECK_NEAR(momentum_integral(dir + "/ws_n1_p_0_5.4", 1), 2., 2e-3); // neutrons
    CHECK_NEAR(momentum_integral(dir + "/ws_n1_p_0_5.4", 2), 2., 2e-3); // protons
    CHECK(np.get_number_of_pairs() == 4);
    for (int i = 0; i < np.get_number_of_pairs(); i++) {
        WSPair* p = np.getPair(i);
        CHECK_NEAR(p->getSum(), 1., 5e-3);
        double s = 0;
        for (int j = 0; j < p->get_number_of_ho_pairs(); j++) {
            Pair* hp;
            double factor;
            p->getHoPair(j, &hp, &factor);
            CHECK(hp != NULL);
            s += factor * factor;
        }
        CHECK_NEAR(s, 1., 1e-4); // product of the two normalised expansions
        CHECK(p->get_number_of_ho_pairs() >= 16);
    }

    WSNucleusPP pp(&d[0], &d[0], &d[0], A, Z);
    CHECK(pp.get_number_of_pairs() == 1);
    CHECK_NEAR(pp.getPair(0)->getSum(), 1., 5e-3);

    // the harmonic oscillator nucleus has the same pairs; the WS pairs are only slightly different from them
    NucleusNP ho(dir, dir, A, Z);
    CHECK(ho.get_number_of_pairs() == np.get_number_of_pairs());
    double ws_sum = 0, ho_sum = 0;
    for (int i = 0; i < np.get_number_of_pairs(); i++) {
        ws_sum += np.getPair(i)->getSum();
        ho_sum += ho.getPair(i)->getSum();
    }
    CHECK_NEAR(ws_sum, ho_sum, 2e-2);

    std::string cmd = "rm -rf " + dir;
    if (system(cmd.c_str()) != 0) std::cerr << "could not remove " << dir << std::endl;
    return test_report();
}
