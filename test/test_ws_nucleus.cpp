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
// With oscillator functions as input (expansion files written by the test) the pairs of 16O, 18O, 11B and 9Li must be those of the oscillator
// nucleus: number, occupation weights and probability per relative l. Two s states with admixtures of 1s check the interference between the
// oscillator pairs and that protons and neutrons of the same shell have their own functions.
//
// A regression found with this test: the HO expansion of the proton state used to stop after n_HO = 1 because
// c_1^2 < 1e-5 although c_2^2 = 4e-3, so the pair expansion lost 0.4% of the norm.
#include "check.h"
#include "wswf.h"
#include "wsexpansion.h"
#include "wsnucleusnp.h"
#include "wsnucleuspp.h"
#include "nucleusnp.h"
#include "nucleuspp.h"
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

/// Expansion file of one state (what WSexpansion writes), so that the pairs can be tested without solving for the wave functions
void write_expansion(const std::string& dir, int A, int Z, const Shell& shell, int two_t, const std::vector<double>& c) {
    std::ofstream out(dir + "/wsexp" + WSexpansion::file_name(A, Z, shell.getN(), shell.getL(), shell.getTwo_j(), two_t));
    out.precision(17);
    for (size_t i = 0; i < c.size(); i++) out << i << "\t" << c[i] << "\n";
}

/// The Woods-Saxon nucleus with oscillator functions as wave functions must be the oscillator nucleus, pair by pair
template <class WS, class HO>
void compare_with_oscillator(const std::string& dir, int A, int Z, double number) {
    std::vector<char> d = cstr(dir);
    for (int shell = 0; shell < 4; shell++) {
        std::vector<double> c(Shell::shells[shell].getN() + 1, 0.);
        c.back() = 1.;
        for (int two_t = -1; two_t <= 1; two_t += 2) write_expansion(dir, A, Z, Shell::shells[shell], two_t, c);
    }
    WS ws(&d[0], &d[0], &d[0], A, Z);
    HO ho(dir, dir, A, Z);
    CHECK(ws.get_number_of_pairs() == ho.get_number_of_pairs());
    double total = 0;
    for (int l = 0; l < 6; l++) {
        CHECK_NEAR(ws.getLPairs(l), ho.getlPairs(-1, l, -1), 1e-10 * number);
        total += ws.getLPairs(l);
    }
    CHECK_NEAR(total, number, 1e-3 * number); // number of pairs, up to the cutoff of the HO pair coefficients
    CHECK_NEAR(ws.getLPairs(-1), total, 1e-10 * number);
}

/// 4He with s states that are superpositions of the oscillator functions 0s and 1s
void superpositions(const std::string& dir) {
    std::vector<char> d = cstr(dir);
    const double c = std::cos(0.4), s = std::sin(0.4);
    const int A = 4, Z = 2;
    // protons and neutrons in the same function f: f(r1) f(r2) is symmetric, so there is no odd relative l (needs the interference of |0s 1s> and |1s 0s>)
    write_expansion(dir, A, Z, Shell::shells[0], 1, {c, s});
    write_expansion(dir, A, Z, Shell::shells[0], -1, {c, s});
    WSNucleusNP same(&d[0], &d[0], &d[0], A, Z);
    CHECK_NEAR(same.getLPairs(-1), 4., 4e-3);
    CHECK_NEAR(same.getLPairs(1), 0., 1e-10);
    // different functions: neutrons in 0s, protons in the superposition. |0s 0s> and |0s 1s> have different energies, so they do not interfere
    write_expansion(dir, A, Z, Shell::shells[0], -1, {1.});
    WSNucleusNP different(&d[0], &d[0], &d[0], A, Z);
    CHECK(different.getPair(0)->get_number_of_ho_pairs() == 2);
    double factor;
    Pair* pair;
    double odd = 0;
    for (int i = 0; i < different.get_number_of_pairs(); i++) {
        different.getPair(i)->getHoPair(1, &pair, &factor);
        CHECK_NEAR(factor, s, 1e-12);
        odd += s * s * pair->getRelPair(1);
    }
    CHECK(odd > 0.1);
    CHECK_NEAR(different.getLPairs(1), odd, 1e-10);
    // two nuclei with the same A in one directory keep their own functions
    for (int two_t = -1; two_t <= 1; two_t += 2) {
        write_expansion(dir, 3, 1, Shell::shells[0], two_t, {1.});
        write_expansion(dir, 3, 2, Shell::shells[0], two_t, {c, s});
    }
    WSNucleusNP triton(&d[0], &d[0], &d[0], 3, 1), helium(&d[0], &d[0], &d[0], 3, 2);
    CHECK(triton.getPair(0)->get_number_of_ho_pairs() == 1);
    CHECK(helium.getPair(0)->get_number_of_ho_pairs() == 4);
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
        CHECK(w.writeToFile(&d[0], "4_2_") == 0);
        CHECK_NEAR(w.getRadialWF(3.), t == 1 ? 0.325820 : 0.322860, 2e-5); // values of an independent interpolation of the table
        WSexpansion e(&w, A, Z, 45., 25., &d[0]);
        const std::vector<double> c = e.getCoeff();
        double sq = 0;
        for (size_t i = 0; i < c.size(); i++) sq += c[i] * c[i];
        CHECK_NEAR(sq, 1., 1e-5);
        CHECK(c.size() >= 4); // the old stopping rule gave 1 coefficient for the proton
        CHECK(c[0] > 0.997);
    }

    // pairs of the Woods-Saxon nucleus
    std::vector<char> name = cstr("4_2_");
    WSNucleusNP np(&d[0], &d[0], &d[0], A, Z);
    np.n1_p(&name[0], 0, 5);
    CHECK_NEAR(momentum_integral(dir + "/ws_n1_p_0_5.4_2_", 1), 2., 2e-3); // neutrons
    CHECK_NEAR(momentum_integral(dir + "/ws_n1_p_0_5.4_2_", 2), 2., 2e-3); // protons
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

    // exact checks with oscillator functions as input: closed shells, open neutron shell, open shells of both, one nucleon in a shell
    const std::string limit = dir + "/oscillator";
    CHECK(system(("mkdir " + limit).c_str()) == 0);
    compare_with_oscillator<WSNucleusNP, NucleusNP>(limit, 16, 8, 64.);
    compare_with_oscillator<WSNucleusPP, NucleusPP>(limit, 16, 8, 28.);
    compare_with_oscillator<WSNucleusNP, NucleusNP>(limit, 18, 8, 80.);
    compare_with_oscillator<WSNucleusNP, NucleusNP>(limit, 11, 5, 30.);
    compare_with_oscillator<WSNucleusPP, NucleusPP>(limit, 11, 5, 10.);
    compare_with_oscillator<WSNucleusPP, NucleusPP>(limit, 9, 3, 3.);
    superpositions(limit);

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
