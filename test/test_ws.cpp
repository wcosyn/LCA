// Test of the Woods-Saxon side branch (WSWF radial solver, WSexpansion into harmonic-oscillator states)
// for the 16O proton shells 0s1/2, 0p3/2, 0p1/2 (starting energies are the arguments of the Numerov
// matching search: the energy is searched in [E0/1.5, 1.5 E0]).
//
// Checks: the radial wave function is normalised, has no node for n=0, the file round trip
// (WSWF::writeToFile -> WSWF(path)) reproduces it, the momentum density integrates to 1
// (int k^2 n(k) dk), the HO expansion coefficients are normalised, dominated by the lowest HO state
// (overlap > 0.99) and equal those of an independent calculation (python, from the written
// wave function: 4-point interpolation, trapezoid overlap with the HO functions); the spin-orbit splitting makes
// the p3/2 and p1/2 expansions differ. Output goes to a temporary directory.
#include "check.h"
#include "wswf.h"
#include "wsexpansion.h"
#include <gsl/gsl_errno.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {
struct State {
    int n, l, two_j;
    double E0;
    double u3;     ///< u(r=3 fm)
    double c0, c1; ///< HO expansion coefficients 0 and 1 (n = 0, 1)
    int two_t;     ///< 1 proton, -1 neutron
};

void run(const State& s, const std::string& dir) {
    std::cout << "[test] 16O " << (s.two_t == 1 ? "proton" : "neutron") << " n=" << s.n << " l=" << s.l << " 2j=" << s.two_j << std::endl;
    WSWF w(s.E0, 6., 16, 8, s.n, s.l, s.two_j, s.two_t);

    // radial normalisation and absence of nodes
    double norm = 0;
    bool node = false;
    const double h = 0.005;
    double prev = 0;
    for (double r = h / 2; r < 15; r += h) {
        const double u = w.getRadialWF(r);
        norm += u * u * h;
        if (prev * u < 0) node = true;
        prev = u;
    }
    CHECK_NEAR(norm, 1., 1e-3);
    CHECK(!node);
    CHECK_NEAR(w.getRadialWF(3.), s.u3, 2e-5);
    // continuous: the interpolation in the table used to jump at every point (0.0024 fm apart)
    double jump = 0;
    for (double r = 0.02; r < 11.9; r += 1e-4) jump = std::max(jump, std::fabs(w.getRadialWF(r + 1e-4) - w.getRadialWF(r)));
    CHECK(jump < 1.5e-4); // |u'| < 1.5 fm^-3/2

    // file round trip
    std::ostringstream name;
    name << "t" << s.l << s.two_j << (s.two_t == 1 ? "p" : "n");
    CHECK(w.writeToFile(dir.c_str(), name.str().c_str()) == 0);
    std::ostringstream path;
    path << dir << "/WF" << name.str() << s.n << s.l << s.two_j << s.two_t << ".dat";
    WSWF w2(path.str().c_str());
    for (double r = 0.5; r < 8; r += 0.5) CHECK_NEAR(w2.getRadialWF(r), w.getRadialWF(r), 1e-5);

    // momentum density int k^2 n(k) dk = 1 (the tail beyond k = 8 fm^-1 is negligible)
    double nk = 0;
    for (double k = 0.025; k < 8; k += 0.05) nk += 0.05 * k * k * w.calculate_momentum_density(k);
    CHECK_NEAR(nk, 1., 5e-3);

    // expansion in HO states (nu from hbar omega = 45 A^-1/3 - 25 A^-2/3)
    std::vector<char> dirc(dir.begin(), dir.end());
    dirc.push_back('\0');
    WSexpansion e(&w, 16, 8, 45., 25., &dirc[0]);
    const std::vector<double> c = e.getCoeff();
    CHECK(c.size() >= 4);
    double sq = 0;
    for (size_t i = 0; i < c.size(); i++) sq += c[i] * c[i];
    CHECK_NEAR(sq, 1., 1e-5);
    CHECK(c[0] > 0.99);
    CHECK_NEAR(c[0], s.c0, 2e-5);
    CHECK_NEAR(c[1], s.c1, 2e-5);
}
}

int main() {
    gsl_set_error_handler_off();
    char tmpl[] = "/tmp/ws_testXXXXXX";
    const std::string dir = mkdtemp(tmpl);
    run({0, 0, 1, -40., 0.420305, 0.999577, 0.024046, 1}, dir);
    run({0, 1, 3, -20., 0.603370, 0.998600, 0.028878, 1}, dir);
    run({0, 1, 1, -15., 0.598331, 0.997693, -0.005558, 1}, dir);
    // neutrons: no Coulomb potential, so the states are deeper (-36.21, -22.12, -16.93 MeV; the starting energy must be
    // within a factor 1.5 of them).
    run({0, 0, 1, -52., 0.410747, 0.999050, 0.040677, -1}, dir);
    run({0, 1, 3, -24., 0.597826, 0.997817, 0.051256, -1}, dir);
    run({0, 1, 1, -20., 0.593508, 0.997892, 0.021270, -1}, dir);
    return test_report();
}
