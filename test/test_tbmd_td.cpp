// Test of the two-dimensional two-nucleon momentum distribution n2(k, P) (density_td, pair-based).
//
//   test_tbmd_td d | He4     (A=2 and A=4, both well under a few seconds)
//
// density_td::write evaluates a 100 x 100 grid (0-4.95 fm^-1 in both k and P) and prints the integrals
// int dk dP k^2 P^2 n2 of the mean-field and correlated parts. They must reproduce the norms of
// norm_tb (number of pairs and the two-body correlated norm) up to the finite grid. The numbers
// pinned below are the values of the current code (the deviation from the norm is truncation:
// mf +0.09% / +0.09%, correlated -0.7% / -0.6%). Output goes to a temporary directory.
#include "check.h"
#include "provenance.h"
#include "nucleusall.h"
#include "norm_tb.h"
#include "density_td.h"
#include "wavefunctionp.h"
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
    if (which == "d") { A = 2; Z = 1; exp_mf = 1.00086; exp_cor = 0.127449; }
    else if (which == "He4") { A = 4; Z = 2; exp_mf = 6.00561; exp_cor = 0.649271; }
    else { std::cerr << "unknown nucleus " << which << std::endl; return 2; }

    WavefunctionP::mapwfp.setA(A, 45., 25.);
    WavefunctionP::mapwfp.setpstep(0.05);
    WavefunctionP::mapwfcentralp_Hard.setA(A, 45., 25.);
    WavefunctionP::mapwfcentralp_Hard.setpstep(0.05);
    WavefunctionP::mapwfcentralp_VMC.setA(A, 45., 25.);
    WavefunctionP::mapwfcentralp_VMC.setpstep(0.05);
    WavefunctionP::mapwftensorp.setA(A, 45., 25.);
    WavefunctionP::mapwftensorp.setpstep(0.05);
    WavefunctionP::mapwfspinisospinp.setA(A, 45., 25.);
    WavefunctionP::mapwfspinisospinp.setpstep(0.05);

    char tmpl[] = "/tmp/tbmd_td_testXXXXXX";
    const std::string outdir = mkdtemp(tmpl);

    Nucleusall nucleus(DATA_MOSH_DIR, DATA_MOSH_DIR, A, Z);
    const bool central = true, tensor = true, isospin = true;
    norm_tb::norm_tb_params ntp = {-1, -1, -1, -1, -1, -1};
    norm_tb nt(&nucleus, central, tensor, isospin);
    const double npairs = A * (A - 1) * 0.5;
    const double norm_mf = nt.sum_me(&ntp) * npairs;
    const double norm_2b = nt.sum_me_corr_coefs(&ntp) * npairs;

    provenance::init(argc, argv);
    provenance::set("name", which);
    density_td td(&nucleus, central, tensor, isospin, 1.);
    td.write(outdir.c_str(), which.c_str());
    const std::string file = outdir + "/dens_td.00.111." + which;
    const double imf = read_integral(file, "mf"), icor = read_integral(file, "cor"), itot = read_integral(file, "tot");

    {   // the file starts with the provenance block (all "# " lines, so readers that skip comments still work)
        std::ifstream in(file.c_str()); std::string line;
        CHECK(std::getline(in, line) && line.compare(0, 16, "# provenance: co") == 0);
        CHECK(line.find("test_tbmd_td") != std::string::npos);
    }
    CHECK_NEAR(imf, exp_mf, 2e-4 * exp_mf);
    CHECK_NEAR(icor, exp_cor, 2e-3 * exp_cor);
    CHECK_NEAR(itot, imf + icor, 1e-5 * itot); // the file carries 6 digits
    // consistency with the norms (the grid stops at 4.95 fm^-1)
    CHECK_NEAR(imf / norm_mf, 1., 2e-3);
    CHECK_NEAR(icor / norm_2b, 1., 2e-2);
    return test_report();
}
