/**
 * @file tbmd_rel_triplets.cpp
 * @brief Relative two-nucleon momentum distribution n2(k) from three-nucleon states (lca::TripletRelativeDensity): the slow reference of tbmd_rel.
 *
 * It is kept for the checks. S= and T= select the measured pair here (measured_S= and measured_T= in tbmd_rel).
 *
 * The integral of every part is printed next to the corresponding norm of lca::TwoBodyNorm (number of pairs for the mean field), they should agree up to the
 * k grid. The distribution is divided by the LCA norm (driver::pair_norm) with normalised=yes only.
 */
#include "cliargs.h"
#include "triplet_relative_density.h"
#include "driver.h"
#include "two_body_norm.h"
#include "provenance.h"
#include <iostream>
#include <memory>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    driver::NucleusSpec spec;
    driver::PairRun run;
    run.settings.qmax = lca::TripletRelativeDensity::QMAX;
    driver::parse_or_fail("tbmd_rel_triplets A Z name [pairs=all|pp|nn|np] [nA=] [lA=] [nB=] [lB=] [S=0|1] [T=0|1]\n"
                          "        [central=hardcore|vmc] [a=45] [b=25] [correlations=all|none|central,tensor,spinisospin] [qmax=10] [normalised=no|yes] [kmax=4.9] [kstep=0.1] [parts=all|2b|3b]\n"
                          "        slow calculation with three-nucleon states, reference for tbmd_rel;\n"
                          "        nA, lA, nB, lB select the correlated pairs, S, T the pairs whose momentum is measured (default -1: all);\n"
                          "        in the three-body part pairs= selects the triplets (pp: ppp, nn: nnn, np: ppn and pnn), not the measured pair;\n"
                          "        normalised=yes divides by the norm of the nucleus: all parts of all pairs together integrate to A(A-1)/2 (pairs=all only);\n"
                          "        parts=2b: without the three-body part (much faster), parts=3b: the three-body part only", [&] {
        cli::check_argc(argc, 3, 19);
        spec = driver::parse_nucleus(argv, 1);
        run = driver::parse_pair_run(argv, 4, argc, {"pairs", "nA", "lA", "nB", "lB", "S", "T", "central", "a", "b", "correlations", "qmax", "normalised", "kmax", "kstep", "parts"}, run);
        if (run.normalised && run.sel.pairs != "all") throw cli::Error("normalised=yes needs pairs=all: pairs= selects triplets in the three-body part, use tbmd_td for the norm per pair type");
        if (run.settings.grid.kmax > lca::TripletRelativeDensity::K_LIMIT) throw cli::Error("kmax must be at most " + std::to_string((int)lca::TripletRelativeDensity::K_LIMIT));
        cli::check_grid(run.settings.grid, spec.A, false);
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, run);
    provenance::set("qmax", run.settings.qmax);
    const driver::PairSelection& sel = run.sel;
    const double norm = run.normalised ? driver::pair_norm(spec, run.settings) : 1.;
    if (run.normalised) std::cout << "[tbmd_rel_triplets] divided by the norm " << norm << std::endl;

    const std::unique_ptr<Nucleus> nucleus = driver::make_pair_nucleus(spec, sel.pairs);
    const double npairs = spec.A * (spec.A - 1) * 0.5 / norm;
    lca::TwoBodyNorm nt(nucleus.get(), run.settings);
    lca::TwoBodyNormParams ntp = {sel.nA, sel.lA, sel.nB, sel.lB, sel.S, sel.T};
    const double norm_mf = run.two_body ? nt.sum_me(ntp) * npairs : 0.;
    const double norm_2b = run.two_body ? nt.sum_me_corr_coefs(ntp) * npairs : 0.;
    const double norm_3b = run.three_body ? nt.sum_me_3b_corr_coefs(ntp) * npairs : 0.;
    std::cout << "[tbmd_rel_triplets] selected normalisation mf\t" << norm_mf << std::endl;
    std::cout << "[tbmd_rel_triplets] selected normalisation 2b corr\t" << norm_2b << std::endl;
    std::cout << "[tbmd_rel_triplets] selected normalisation 3b corr\t" << norm_3b << std::endl;
    std::cout << "[tbmd_rel_triplets] total \t" << norm_mf + norm_2b + norm_3b << std::endl;

    double intmf, int2b, int3b;
    lca::TripletRelativeDensity rel(nucleus.get(), run.settings, norm);
    rel.write(".", spec.name.c_str(), sel.nA, sel.lA, sel.nB, sel.lB, sel.S, sel.T, &intmf, &int2b, &int3b, run.two_body, run.three_body);

    std::cout << "[tbmd_rel_triplets]   \tnorm\t\tintegral\tintegral/norm" << std::endl;
    if (run.two_body) std::cout << "[tbmd_rel_triplets] mf\t" << norm_mf << "\t\t" << intmf << "\t" << intmf / norm_mf << std::endl;
    if (run.two_body) std::cout << "[tbmd_rel_triplets] 2b\t" << norm_2b << "\t" << int2b << "\t" << int2b / norm_2b << std::endl;
    if (run.three_body) std::cout << "[tbmd_rel_triplets] 3b\t" << norm_3b << "\t" << int3b << "\t" << int3b / norm_3b << std::endl;
    return 0;
}
