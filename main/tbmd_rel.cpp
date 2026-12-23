/**
 * @file tbmd_rel.cpp
 * @brief Relative two-nucleon momentum distribution n2(k12) (density_rel): mean-field, two-body and three-body part.
 *
 * The integral of every part is printed next to the corresponding norm of norm_tb (number of pairs for the mean field), they should agree up to the
 * k grid. The distribution is divided by the LCA norm (driver::pair_norm) with normalised=yes only.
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
    driver::PairRun run;
    run.settings.qmax = density_rel::QMAX;
    driver::parse_or_fail("tbmd_rel A Z name [pairs=all|pp|nn|np] [nA=] [lA=] [nB=] [lB=] [S=0|1] [T=0|1]\n"
                          "        [central=hardcore|vmc] [a=45] [b=25] [correlations=all|central,tensor,spinisospin] [qmax=10] [normalised=no|yes] [kmax=4.9] [kstep=0.1]\n"
                          "        nA, lA, nB, lB select the correlated pairs, S, T the pairs whose momentum is measured (default -1: all);\n"
                          "        in the three-body part pairs= selects the triplets (pp: ppp, nn: nnn, np: ppn and pnn), not the measured pair;\n"
                          "        normalised=yes divides by the norm of the nucleus: all parts of all pairs together integrate to A(A-1)/2 (pairs=all only)", [&] {
        cli::check_argc(argc, 3, 18);
        spec = driver::parse_nucleus(argv, 1);
        run = driver::parse_pair_run(argv, 4, argc, {"pairs", "nA", "lA", "nB", "lB", "S", "T", "central", "a", "b", "correlations", "qmax", "normalised", "kmax", "kstep"}, run);
        if (run.settings.grid.kmax > density_rel::K_LIMIT) throw cli::Error("kmax must be at most " + std::to_string((int)density_rel::K_LIMIT));
        cli::check_grid(run.settings.grid, spec.A, false);
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, run);
    provenance::set("qmax", run.settings.qmax);
    const driver::PairSelection& sel = run.sel;
    const double norm = run.normalised ? driver::pair_norm(spec, run.settings) : 1.;
    if (run.normalised) std::cout << "[tbmd_rel] divided by the norm " << norm << std::endl;

    const std::unique_ptr<Nucleus> nucleus = driver::make_pair_nucleus(spec, sel.pairs);
    const double npairs = spec.A * (spec.A - 1) * 0.5 / norm;
    norm_tb nt(nucleus.get(), run.settings);
    norm_tb_params ntp = {sel.nA, sel.lA, sel.nB, sel.lB, sel.S, sel.T};
    const double norm_mf = nt.sum_me(ntp) * npairs;
    const double norm_2b = nt.sum_me_corr_coefs(ntp) * npairs;
    const double norm_3b = nt.sum_me_3b_corr_coefs(ntp) * npairs;
    std::cout << "[tbmd_rel] selected normalisation mf\t" << norm_mf << std::endl;
    std::cout << "[tbmd_rel] selected normalisation 2b corr\t" << norm_2b << std::endl;
    std::cout << "[tbmd_rel] selected normalisation 3b corr\t" << norm_3b << std::endl;
    std::cout << "[tbmd_rel] total \t" << norm_mf + norm_2b + norm_3b << std::endl;

    double intmf, int2b, int3b;
    density_rel rel(nucleus.get(), run.settings, norm);
    rel.write(".", spec.name.c_str(), sel.nA, sel.lA, sel.nB, sel.lB, sel.S, sel.T, &intmf, &int2b, &int3b);

    std::cout << "[tbmd_rel]   \tnorm\t\tintegral\tintegral/norm" << std::endl;
    std::cout << "[tbmd_rel] mf\t" << norm_mf << "\t\t" << intmf << "\t" << intmf / norm_mf << std::endl;
    std::cout << "[tbmd_rel] 2b\t" << norm_2b << "\t" << int2b << "\t" << int2b / norm_2b << std::endl;
    std::cout << "[tbmd_rel] 3b\t" << norm_3b << "\t" << int3b << "\t" << int3b / norm_3b << std::endl;
    return 0;
}
