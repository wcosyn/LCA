// Unit test: Moshinsky brackets <n l N L; Lambda | n1 l1 n2 l2; Lambda> from RecMosh.
// Coefficients are computed from scratch (empty data dir) and checked against:
//  - orthonormality (unitarity of the transformation, per energy and Lambda),
//  - energy conservation,
//  - analytic low-lying values,
//  - the cached files in data/mosh (read directly, not through RecMosh, because RecMosh
//    keeps a static map keyed only on (n1,l1,n2,l2) and ignores the path).
#include "check.h"
#include "lca_error.h"
#include "recmosh.h"
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <unistd.h>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

struct State { int n1, l1, n2, l2; };

static std::vector<State> states_with_energy(int E, int maxl) {
    std::vector<State> v;
    for (int l1 = 0; l1 <= maxl; l1++) for (int n1 = 0; 2 * n1 + l1 <= E; n1++)
        for (int l2 = 0; l2 <= maxl; l2++) {
            int rem = E - 2 * n1 - l1 - l2;
            if (rem >= 0 && rem % 2 == 0) v.push_back({n1, l1, rem / 2, l2});
        }
    return v;
}

int main() {
    char tmpl[] = "/tmp/recmosh_testXXXXXX"; // empty dir => no cached files used
    const std::string emptydir = mkdtemp(tmpl);

    // guard: pair energies above RecMosh::max_pair_energy throw (the recursion is not unitary there)
    {
        bool threw = false;
        try { RecMosh::createRecMosh(3, 3, 1, 2, emptydir); } // E = 13
        catch (const lca::Error&) { threw = true; }
        CHECK(threw);
        threw = false;
        try { RecMosh::createRecMosh(2, 4, 1, 2, emptydir); } // E = 12, allowed
        catch (const lca::Error&) { threw = true; }
        CHECK(!threw);
    }
    // analytic: <00 N=0 L=0|00 00>=1 for two 0s nucleons
    {
        RecMosh& r = RecMosh::createRecMosh(0, 0, 0, 0, emptydir);
        CHECK_NEAR(r.getCoefficient(0, 0, 0, 0, 0), 1., 1e-12);
    }
    // two 0p nucleons, Lambda=0: |0p 0p;0> = 1/sqrt2 (|nl=0s,N=1s> ...) combos with 1/sqrt2 amplitude
    {
        RecMosh& r = RecMosh::createRecMosh(0, 1, 0, 1, emptydir);
        CHECK_NEAR(r.getCoefficient(0, 0, 1, 0, 0), 1. / std::sqrt(2.), 1e-12);
        CHECK_NEAR(std::fabs(r.getCoefficient(1, 0, 0, 0, 0)), 1. / std::sqrt(2.), 1e-12);
        // energy not conserved -> zero
        CHECK(r.getCoefficient(0, 0, 0, 0, 0) == 0.);
    }

    // orthonormality of the bracket matrix, for each energy and Lambda
    const int maxl = 4;
    for (int E = 0; E <= 5; E++) {
        std::vector<State> st = states_with_energy(E, maxl);
        for (int Lambda = 0; Lambda <= E; Lambda++) {
            // basis of the (n l N L) side: all with 2n+l+2N+L = E, triangle(l,L,Lambda)
            std::vector<std::vector<double> > M;
            for (size_t a = 0; a < st.size(); a++) {
                const State& s = st[a];
                if (Lambda < std::abs(s.l1 - s.l2) || Lambda > s.l1 + s.l2) continue;
                RecMosh& r = RecMosh::createRecMosh(s.n1, s.l1, s.n2, s.l2, emptydir);
                std::vector<double> row;
                for (int l = 0; l <= E; l++) for (int n = 0; 2 * n + l <= E; n++)
                    for (int L = 0; L <= E; L++) {
                        int rem = E - 2 * n - l - L;
                        if (rem < 0 || rem % 2) continue;
                        if (Lambda < std::abs(l - L) || Lambda > l + L) continue;
                        row.push_back(r.getCoefficient(n, l, rem / 2, L, Lambda));
                    }
                M.push_back(row);
            }
            for (size_t a = 0; a < M.size(); a++)
                for (size_t b = 0; b < M.size(); b++) {
                    double dot = 0;
                    for (size_t k = 0; k < M[a].size(); k++) dot += M[a][k] * M[b][k];
                    CHECK_NEAR(dot, a == b ? 1. : 0., 1e-9);
                }
        }
    }

    // compare computed values with the shipped files (full precision since the cache format v2)
    int compared = 0;
    for (int E = 0; E <= 6; E++) {
        for (const State& s : states_with_energy(E, 3)) {
            if (10 * s.n1 + s.l1 > 10 * s.n2 + s.l2) continue; // only these are stored
            std::ostringstream f;
            f << DATA_MOSH_DIR << "/recmosh" << s.n1 << s.l1 << s.n2 << s.l2 << ".dat";
            std::ifstream in(f.str().c_str());
            if (!in) continue;
            std::string header; std::getline(in, header); // "#recmosh 2 <code>"
            CHECK(header.compare(0, 10, "#recmosh 2") == 0);
            int key; double val;
            RecMosh& r = RecMosh::createRecMosh(s.n1, s.l1, s.n2, s.l2, emptydir);
            while (in >> key >> val) {
                int Lambda = (key / 10) % 10, L = (key / 100) % 10, N = (key / 1000) % 10;
                int l = (key / 10000) % 10, n = key / 100000;
                CHECK_NEAR(r.getCoefficient(n, l, N, L, Lambda), val, 1e-13);
                compared++;
            }
        }
    }
    CHECK(compared > 100);
    std::cout << "[test] compared " << compared << " cached brackets" << std::endl;
    rmdir(emptydir.c_str());
    return test_report();
}
