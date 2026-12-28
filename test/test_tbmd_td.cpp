// Test of the two-dimensional two-nucleon momentum distribution n2(k, P) (lca::PairSumDensity, pair-based).
//
//   test_tbmd_td d | He4     (A=2 and A=4, both well under a few seconds)
//
// lca::PairSumDensity::write evaluates a 100 x 100 grid (0-4.95 fm^-1 in both k and P) and prints the integrals
// int dk dP k^2 P^2 n2 of the mean-field and correlated parts. They must reproduce the norms of
// lca::TwoBodyNorm (number of pairs and the two-body correlated norm) up to the finite grid. The numbers
// pinned below are the values of the current code (the deviation from the norm is truncation:
// mf +0.09% / +0.09%, correlated -0.7% / -0.6%). Output goes to a temporary directory.
#include "check.h"
#include "lca_error.h"
#include "provenance.h"
#include "nucleusall.h"
#include "two_body_norm.h"
#include "nucleus_iso.h"
#include "pair_density.h"
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

// value of a "# <tag> integral is <x>" line of the output file
static double read_integral(const std::string& file, const std::string& tag) {
    std::ifstream in(file.c_str());
    std::string line;
    const std::string key = "# " + tag + " integral is ";
    while (std::getline(in, line))
        if (line.compare(0, key.size(), key) == 0) return atof(line.c_str() + key.size());
    return -1e300;
}

int main(int argc, char** argv) {
    if (argc != 2) { std::cerr << "usage: test_tbmd_td d|He4" << std::endl; return 2; }
    const std::string which = argv[1];
    int A, Z;
    double exp_mf, exp_cor;
    if (which == "d") { A = 2; Z = 1; exp_mf = 1.; exp_cor = 0.127359; }
    else if (which == "He4") { A = 4; Z = 2; exp_mf = 6.; exp_cor = 0.648737; }
    else { std::cerr << "unknown nucleus " << which << std::endl; return 2; }


    char tmpl[] = "/tmp/tbmd_td_testXXXXXX";
    const std::string outdir = mkdtemp(tmpl);

    Nucleusall nucleus(DATA_MOSH_DIR, DATA_MOSH_DIR, A, Z);
    const options::Settings settings; // hard core, all correlations, a = 45, b = 25
    lca::TwoBodyNormParams ntp = {-1, -1, -1, -1, -1, -1};
    lca::TwoBodyNorm nt(&nucleus, settings);
    const double npairs = A * (A - 1) * 0.5;
    const double norm_mf = nt.sum_me(ntp) * npairs;
    const double norm_2b = nt.sum_me_corr_coefs(ntp) * npairs;

    provenance::init(argc, argv);
    provenance::set("name", which);
    NucleusIso iso(DATA_MOSH_DIR, DATA_MOSH_DIR, A, Z);
    const options::PairGrid grid;
    const lca::PairDensity density(iso, settings, grid.k(), grid.P(), 0);
    double imf = 0., icor = 0., itot = 0.; // sum of the files of the pp, nn and np pairs
    std::string file;
    for (const auto& type : {std::make_pair(lca::PairDensity::PP, "11"), std::make_pair(lca::PairDensity::NN, "-1-1"), std::make_pair(lca::PairDensity::NP, "-11")}) {
        lca::PairOutput out;
        out.type = type.first;
        lca::write_pair_density(lca::pair_density_file(outdir, which, settings, grid, out, false), density, nullptr, out, settings, A, Z);
        file = outdir + "/dens_td." + type.second + ".111." + which + ".2b_noterms";
        imf += read_integral(file, "mf");
        icor += read_integral(file, "cor");
        itot += read_integral(file, "tot");
    }
    lca::PairOutput all;
    all.type = lca::PairDensity::ALL;
    bool thrown = false;
    try { lca::pair_density_file(outdir, which, settings, grid, all, false); } catch (const lca::Error&) { thrown = true; }
    CHECK(thrown);

    {   // the file starts with the provenance block (all "# " lines, so readers that skip comments still work)
        std::ifstream in(file.c_str()); std::string line;
        CHECK(std::getline(in, line) && line.compare(0, 16, "# provenance: co") == 0);
        CHECK(line.find("test_tbmd_td") != std::string::npos);
    }
    CHECK_NEAR(imf, exp_mf, 1e-5 * exp_mf);
    CHECK_NEAR(icor, exp_cor, 1e-5 * exp_cor);
    CHECK_NEAR(itot, imf + icor, 1e-5 * itot); // the file carries 6 digits
    // consistency with the norms (the grid stops at 4.95 fm^-1)
    CHECK_NEAR(imf / norm_mf, 1., 1e-5);
    CHECK_NEAR(icor / norm_2b, 1., 2e-2);
    return test_report();
}
