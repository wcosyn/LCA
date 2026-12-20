// Unit test: pair construction and counting for light nuclei (Nucleus{PP,NN,NP,all}).
// Pair counts use the occupation weights (partially filled shells carry a fractional
// weight), so weighted totals must equal the combinatorial numbers
//   pp: Z(Z-1)/2   nn: N(N-1)/2   np: N*Z   all: A(A-1)/2.
#include "check.h"
#include "nucleusall.h"
#include "nucleusnp.h"
#include "nucleuspp.h"
#include "nucleusnn.h"
#include "paircoef.h"
#include <map>
#include <new>
#include <cstdlib>
#include <cstring>
#include <string>
#include <iostream>
#include <fstream>
#include <unistd.h>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

// total weight of the pairs in a nucleus, summed explicitly over pair objects
static double weight(Nucleus& nuc) {
    double w = 0;
    for (int i = 0; i < nuc.get_number_of_pairs(); i++) w += nuc.getPair(i)->getfnorm();
    return w;
}

static void run(int A, int Z) {
    const int N = A - Z;
    const double tol = 1e-4; // relative-wavefunction expansion is truncated at ~1e-6
    std::cout << "[test] A=" << A << " Z=" << Z << std::endl;
    const std::string in = DATA_MOSH_DIR, out = "/tmp";
    NucleusPP pp(in, out, A, Z);
    NucleusNN nn(in, out, A, Z);
    NucleusNP np(in, out, A, Z);
    Nucleusall all(in, out, A, Z);

    const double npp = Z * (Z - 1) / 2., nnn = N * (N - 1) / 2., nnp = double(N) * Z, nall = A * (A - 1) / 2.;

    // the Pairs.* table starts with the provenance header (comment lines only)
    {
        char tmpl[] = "/tmp/pairs_provXXXXXX";
        const std::string dir = mkdtemp(tmpl);
        Nucleusall nuc(in, dir, A, Z);
        nuc.printPairs();
        std::ifstream f((dir + "/Pairs." + std::to_string(A) + "." + std::to_string(Z) + ".0.0").c_str());
        std::string l1, l2;
        std::getline(f, l1);
        CHECK(l1.compare(0, 14, "# provenance: ") == 0);
        std::string last;
        while (std::getline(f, l2) && l2.compare(0, 14, "# provenance: ") == 0) last = l2;
        CHECK(last.find("omp_max_threads") != std::string::npos); // complete header before the table
    }

    // explicit weights over the pair list
    CHECK_NEAR(weight(pp), npp, tol);
    CHECK_NEAR(weight(nn), nnn, tol);
    CHECK_NEAR(weight(np), nnp, tol);
    CHECK_NEAR(weight(all), nall, tol);
    CHECK_NEAR(npp + nnn + nnp, nall, 1e-12);

    // number of Pair objects is >= weighted count and an integer; equal when all shells closed
    CHECK(pp.get_number_of_pairs() >= npp - tol);
    CHECK(nn.get_number_of_pairs() >= nnn - tol);
    CHECK(np.get_number_of_pairs() >= nnp - tol);
    CHECK(all.get_number_of_pairs() == pp.get_number_of_pairs() + nn.get_number_of_pairs() + np.get_number_of_pairs());

    // pair counts from the relative-state decomposition (-1 = sum over all n,l,S)
    CHECK_NEAR(pp.getlPairs(-1), npp, tol);
    CHECK_NEAR(nn.getlPairs(-1), nnn, tol);
    CHECK_NEAR(np.getlPairs(-1), nnp, tol);
    CHECK_NEAR(all.getlPairs(-1), nall, tol);
    // spin decomposition is complete
    CHECK_NEAR(all.getlPairs(-1, -1, 0) + all.getlPairs(-1, -1, 1), nall, tol);
    // so is the sum over relative l (l<=2*maxshell is plenty for light nuclei)
    double sl = 0;
    for (int l = 0; l <= 12; l++) sl += all.getlPairs(l);
    CHECK_NEAR(sl, nall, tol);
    // ...and over (n,l,S,L): n and L resolved counts never exceed the total
    CHECK(all.getlLPairs(0, 0, 0, 0) <= nall + tol);
    CHECK(all.getlLPairs(0, 0, 0, 0) >= 0.);

    // every pair's expansion in relative/c.m. states is normalised
    for (int i = 0; i < all.get_number_of_pairs(); i++) {
        CHECK_NEAR(all.getPair(i)->getSum(), 1., 1e-6);
        CHECK(all.getPair(i)->getfnorm() > 0. && all.getPair(i)->getfnorm() <= 1. + 1e-12);
    }

    // Paircoef link strengths: the sum of the diagonal ("loop") strengths over all
    // paircoefs is the total weighted number of pairs
    double diag = 0;
    all.get_number_of_paircoefs(); // force construction
    for (auto& kv : all.getPaircoefs()) diag += kv.second.get_value();
    CHECK_NEAR(diag, nall, tol);
    // closed-shell nuclei: paircoefs of pp, nn, np pairs, fewer than the number of (pair,coef) terms
    CHECK(all.get_number_of_paircoefs() > 0);
}

// Regression: Nucleus::tripletcoefsMade was never initialised, so a Nucleus constructed on dirty heap memory (as happens
// in a long-running process / on some machines) could believe its triplet coefficients were already made and report
// none (the 3-body part of tbmd_rel then vanished in a random CI run). Construct on memory filled with 0xFF.
static void uninitialised_flags() {
    void* mem = std::malloc(sizeof(Nucleusall));
    std::memset(mem, 0xFF, sizeof(Nucleusall));
    Nucleusall* nuc = new (mem) Nucleusall(DATA_MOSH_DIR, "/tmp", 4, 2);
    CHECK(nuc->get_number_of_tripletcoefs() > 0);
    CHECK(nuc->get_number_of_paircoefs() > 0);
    nuc->~Nucleusall();
    std::free(mem);
}

int main() {
    // edge cases N=1 or Z=1 (recently fixed), then open-shell and closed-shell nuclei
    run(2, 1);   // 2H: one np pair
    run(3, 1);   // 3H
    run(3, 2);   // 3He
    run(4, 2);   // 4He: closed 0s shell
    run(6, 3);   // 6Li: p shell 2/6 filled
    run(9, 4);   // 9Be: N != Z, open p shell
    run(12, 6);  // 12C: closed 0p3/2
    run(13, 6);  // 13C: single neutron in 0p1/2
    run(16, 8);  // 16O: closed
    uninitialised_flags();
    return test_report();
}
