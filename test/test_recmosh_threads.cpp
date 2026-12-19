// Concurrency test of RecMosh (Moshinsky brackets) with a cold cache.
//
// Production code builds pairs in OpenMP loops: each thread calls RecMosh::createRecMosh (inside an omp critical) and
// then RecMosh::getCoefficient outside of it. getCoefficient inserts computed values into its coefficient map and,
// for n1 l1 > n2 l2 and for the recursion, looks up (and creates) other RecMosh objects in the static map. All of
// this used to be unsynchronised, a data race whenever a bracket was not yet cached (empty or incomplete data/mosh).
//
// The test runs all (n1 l1 n2 l2) of one energy range in a parallel loop in a shuffled order against an empty
// directory and checks the unitarity sum  sum_{n l N L} <nl NL;Lambda|n1 l1 n2 l2;Lambda>^2 = 1 for every
// state and Lambda: a corrupted value or a lost insertion breaks it (or crashes). With OMP_NUM_THREADS=8. Before the
// fix (mutex in recmosh.cpp) this failed or crashed in ~20% of the runs (5 of 25), afterwards 0 of 25.
#include "check.h"
#include "recmosh.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <unistd.h>

struct State { int n1, l1, n2, l2; };

int main() {
    char tmpl[] = "/tmp/recmosh_threadsXXXXXX";
    const std::string emptydir = mkdtemp(tmpl);

    std::vector<State> states;
    const int Emax = 6, maxl = 6; // (pair energies up to 12; beyond ~13 the recursion loses unitarity, unphysical for real nuclei)
    for (int l1 = 0; l1 <= maxl; l1++) for (int n1 = 0; 2 * n1 + l1 <= Emax; n1++)
        for (int l2 = 0; l2 <= maxl; l2++) for (int n2 = 0; 2 * n2 + l2 <= Emax; n2++)
            states.push_back({n1, l1, n2, l2}); // both orderings: n1l1 > n2l2 uses the permutation path
    // deterministic shuffle, so that threads meet permuted and direct keys in a mixed order
    unsigned long long lcg = 12345;
    for (size_t i = states.size(); i > 1; i--) {
        lcg = lcg * 6364136223846793005ULL + 1442695040888963407ULL;
        std::swap(states[i - 1], states[(lcg >> 33) % i]);
    }

    std::vector<double> maxdev(states.size(), 0.);
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t s = 0; s < states.size(); s++) {
        const State& st = states[s];
        RecMosh* r;
        #pragma omp critical(recmosh)
        {
            r = &RecMosh::createRecMosh(st.n1, st.l1, st.n2, st.l2, emptydir);
        }
        const int E = 2 * st.n1 + st.l1 + 2 * st.n2 + st.l2;
        double dev = 0;
        for (int Lambda = std::abs(st.l1 - st.l2); Lambda <= st.l1 + st.l2; Lambda++) {
            double sum = 0;
            for (int l = 0; l <= E; l++) for (int n = 0; 2 * n + l <= E; n++)
                for (int L = 0; L <= E; L++) for (int N = 0; 2 * n + l + 2 * N + L <= E; N++) {
                    if (2 * n + l + 2 * N + L != E) continue;
                    if (Lambda < std::abs(l - L) || Lambda > l + L) continue;
                    const double c = r->getCoefficient(n, l, N, L, Lambda);
                    sum += c * c;
                }
            dev = std::max(dev, std::fabs(sum - 1.));
        }
        maxdev[s] = dev;
    }
    double worst = 0;
    for (size_t s = 0; s < states.size(); s++) worst = std::max(worst, maxdev[s]);
    CHECK_NEAR(worst, 0., 1e-9);
    std::cout << "[test] " << states.size() << " states, worst unitarity deviation " << worst << std::endl;
    return test_report();
}
