// Test of the two-body relative momentum distribution (density_rel), same setup as main/tbmd_rel.cpp
// (all correlations, hard core, hbar*omega = 45 A^-1/3 - 25 A^-2/3, qmax = 10, no selection).
//
//   test_tbmd_rel d    (A=2, ~0.3 s)   and   test_tbmd_rel He4   (A=4, ~40 s with 8 threads; dominated by the 3-body part)
//
// The distribution is normalised to the number of pairs: the integral of each part (mean field, two-body
// correlated, three-body correlated) must equal the corresponding norm of norm_tb, up to the truncation of
// the finite momentum grid. This pins in particular
//  - the Pair::getCoeff(i, Newcoef**, double*) overload, which used to abort the driver,
//  - the HO normalisation ho_norm(nu, n, l) of the momentum-space wave functions (a wrong power of nu
//    makes the mean-field integral come out as nu^(9/2) instead of 1).
// The numbers pinned below are the values of the current code (the deviations from 1 are grid truncation).
// Output goes to a temporary directory.
#include "check.h"
#include "provenance.h"
#include "nucleusall.h"
#include "norm_tb.h"
#include "density_rel.h"
#include "wavefunctionp.h"
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <unistd.h>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

int main(int argc, char** argv) {
    if (argc != 2) { std::cerr << "usage: test_tbmd_rel d|He4" << std::endl; return 2; }
    const std::string which = argv[1];
    int A, Z;
    // expected (integral / norm) for mf, 2b, 3b; negative = part absent
    double exp_mf, exp_2b, exp_3b;
    if (which == "d") { A = 2; Z = 1; exp_mf = 1.0004; exp_2b = 0.99229; exp_3b = -1; }
    else if (which == "He4") { A = 4; Z = 2; exp_mf = 1.00042; exp_2b = 0.99263; exp_3b = 0.99919; }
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

    char tmpl[] = "/tmp/tbmd_rel_testXXXXXX";
    const std::string outdir = mkdtemp(tmpl);

    Nucleusall nucleus(DATA_MOSH_DIR, DATA_MOSH_DIR, A, Z);
    const bool central = true, tensor = true, isospin = true;
    const double norm = 1.;
    norm_tb::norm_tb_params ntp = {-1, -1, -1, -1, -1, -1};
    norm_tb nt(&nucleus, central, tensor, isospin);
    const double npairs = A * (A - 1) * 0.5;
    const double norm_mf = nt.sum_me(&ntp) / norm * npairs;
    const double norm_2b = nt.sum_me_corr_coefs(&ntp) / norm * npairs;
    const double norm_3b = nt.sum_me_3b_corr_coefs(&ntp) / norm * npairs;
    {
        // call-order independence: a fresh nucleus asked for the 3b norm FIRST must agree
        // (getTripletcoef used to test pairsMade, so tripletcoefs were re-accumulated)
        Nucleusall nuc2(DATA_MOSH_DIR, DATA_MOSH_DIR, A, Z);
        norm_tb nt2(&nuc2, central, tensor, isospin);
        norm_tb::norm_tb_params ntp2 = {-1, -1, -1, -1, -1, -1};
        const double first_3b = nt2.sum_me_3b_corr_coefs(&ntp2) / norm * npairs;
        CHECK_NEAR(first_3b, norm_3b, 1e-9);
    }
    CHECK_NEAR(norm_mf, npairs, 1e-9); // closed shells: the mean-field norm is the number of pairs
    CHECK(norm_2b > 0);

    double intmf = 0, int2b = 0, int3b = 0;
    provenance::init(argc, argv);
    density_rel rel(&nucleus, central, tensor, isospin, norm, 10);
    rel.write(outdir.c_str(), which.c_str(), -1, -1, -1, -1, -1, -1, &intmf, &int2b, &int3b);

    {   // provenance block at the top of the output file
        std::ifstream in((outdir + "/dens_rel.00.111." + which + ".-1-1-1-1.-1-1").c_str());
        std::string line;
        CHECK(std::getline(in, line) && line.compare(0, 16, "# provenance: co") == 0);
        CHECK(line.find("test_tbmd_rel") != std::string::npos);
    }
    CHECK_NEAR(intmf / norm_mf, exp_mf, 2e-4);
    CHECK_NEAR(int2b / norm_2b, exp_2b, 2e-4);
    if (exp_3b > 0) {
        CHECK(norm_3b > 0);
        CHECK_NEAR(int3b / norm_3b, exp_3b, 2e-4);
    } else {
        CHECK_NEAR(norm_3b, 0., 1e-12);
        CHECK_NEAR(int3b, 0., 1e-12);
    }
    // every part is normalised to its norm within 1% (the 1/nu^(9/2) failure mode is a factor 40)
    CHECK_NEAR(intmf / norm_mf, 1., 0.01);
    CHECK_NEAR(int2b / norm_2b, 1., 0.01);

    std::string cmd = "rm -rf " + outdir;
    if (system(cmd.c_str()) != 0) std::cerr << "could not remove " << outdir << std::endl;
    return test_report();
}
