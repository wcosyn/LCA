/**
 * @file tbmd_rel.cpp
 * @brief Relative two-nucleon momentum distribution n2(k12) (density_rel): mean-field, two-body and three-body part.
 *
 * Hard-core central, tensor and spin-isospin correlations. The distribution is not divided by the LCA norm; the integral of every part
 * is printed next to the corresponding norm of norm_tb (number of pairs for the mean field), they should agree up to the k grid.
 */
#include "cliargs.h"
#include "density_rel.h"
#include "driver.h"
#include "norm_tb.h"
#include "provenance.h"
#include <iostream>
#include <memory>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    driver::NucleusSpec spec;
    driver::PairSelection sel;
    driver::parse_or_fail("tbmd_rel A Z name [pairs=all|pp|nn|np] [nA=] [lA=] [nB=] [lB=] [S=0|1] [T=0|1]\n"
                          "        nA, lA, nB, lB select the correlated pairs, S, T the pairs whose momentum is measured (default -1: all);\n"
                          "        in the three-body part pairs= selects the triplets (pp: ppp, nn: nnn, np: ppn and pnn), not the measured pair", [&] {
        cli::check_argc(argc, 3, 10);
        spec = driver::parse_nucleus(argv, 1);
        sel = driver::parse_pair_selection(argv, 4, argc, true);
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, sel);
    const int qmax = 10;
    provenance::set("qmax", qmax);
    driver::setup_wavefunctions(spec.A);

    const std::unique_ptr<Nucleus> nucleus = driver::make_pair_nucleus(spec, sel.pairs);
    const double npairs = spec.A * (spec.A - 1) * 0.5;
    norm_tb nt(nucleus.get(), options::Correlations());
    norm_tb_params ntp = {sel.nA, sel.lA, sel.nB, sel.lB, sel.S, sel.T};
    const double norm_mf = nt.sum_me(ntp) * npairs;
    const double norm_2b = nt.sum_me_corr_coefs(ntp) * npairs;
    const double norm_3b = nt.sum_me_3b_corr_coefs(ntp) * npairs;
    std::cout << "[tbmd_rel] selected normalisation mf\t" << norm_mf << std::endl;
    std::cout << "[tbmd_rel] selected normalisation 2b corr\t" << norm_2b << std::endl;
    std::cout << "[tbmd_rel] selected normalisation 3b corr\t" << norm_3b << std::endl;
    std::cout << "[tbmd_rel] total \t" << norm_mf + norm_2b + norm_3b << std::endl;

    double intmf, int2b, int3b;
    density_rel rel(nucleus.get(), options::Correlations(), 1., qmax);
    rel.write(".", spec.name.c_str(), sel.nA, sel.lA, sel.nB, sel.lB, sel.S, sel.T, &intmf, &int2b, &int3b);

    std::cout << "[tbmd_rel]   \tnorm\t\tintegral\tintegral/norm" << std::endl;
    std::cout << "[tbmd_rel] mf\t" << norm_mf << "\t\t" << intmf << "\t" << intmf / norm_mf << std::endl;
    std::cout << "[tbmd_rel] 2b\t" << norm_2b << "\t" << int2b << "\t" << int2b / norm_2b << std::endl;
    std::cout << "[tbmd_rel] 3b\t" << norm_3b << "\t" << int3b << "\t" << int3b / norm_3b << std::endl;
    return 0;
}
