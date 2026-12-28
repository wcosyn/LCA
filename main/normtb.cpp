/**
 * @file normtb.cpp
 * @brief Norms of the two-body operator (lca::TwoBodyNorm): mean-field, two-body and three-body part, and the correlated one-body norm / (A-1),
 *        which must equal the two-body part.
 */
#include "cliargs.h"
#include "driver.h"
#include "norm_iso_ob.h"
#include "two_body_norm.h"
#include "nucleus_iso.h"
#include "provenance.h"
#include <iostream>
#include <memory>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    driver::NucleusSpec spec;
    spec.A = 12; spec.Z = 6; spec.name = "norm";
    driver::PairRun run;
    driver::parse_or_fail("normtb [A Z [central=hardcore|vmc] [a=45] [b=25] [correlations=all|none|central,tensor,spinisospin]]   (default 12C)", [&] {
        cli::check_argc(argc, 0, 6);
        if (argc == 2) throw cli::Error("give both A and Z");
        if (argc >= 3) {
            spec.A = cli::parse_int(argv[1], "A", 2, 300);
            spec.Z = cli::parse_int(argv[2], "Z", 0, 300);
            cli::check_nucleus(spec.A, spec.Z);
            run = driver::parse_pair_run(argv, 3, argc, {"central", "a", "b", "correlations"});
        }
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, run);
    std::cout << provenance::header(); // stdout only: the lines start with '# ', so the output can be piped to a file
    const std::unique_ptr<Nucleus> nucleus = driver::make_pair_nucleus(spec, "all");
    lca::TwoBodyNorm nt(nucleus.get(), run.settings);
    lca::TwoBodyNormParams ntp = {-1, -1, -1, -1, -1, -1}; // nA,lA,nB,lB,S,T
    // lca::TwoBodyNorm::sum_me calculates \sum_{a1,a2} \sum_{AB} C_{a1,a2}^{A} C_{a1,a2}^{B} \delta_{AB} * 2/(A*(A-1))
    std::cout << "[normtb] lca::TwoBodyNorm::sum_me               = " << nt.sum_me(ntp) << std::endl;
    std::cout << "[normtb] lca::TwoBodyNorm::sum_me_corr_coefs    = " << nt.sum_me_corr_coefs(ntp) << std::endl;
    std::cout << "[normtb] lca::TwoBodyNorm::sum_me_3b_corr_coefs = " << nt.sum_me_3b_corr_coefs(ntp) << std::endl;

    const std::unique_ptr<NucleusIso> iso = driver::make_nucleus(spec, run.settings);
    norm_iso_ob no(iso.get(), IsoMatrixElement(1., 1., 1., 1.), run.settings);
    lca::RelativeSelection nop = {-1, -1, -1, -1};
    const IsoMatrixElement corr = no.sum_me_corr(nop);
    const double ob = corr.getValue(0) + corr.getValue(1) + corr.getValue(2) + corr.getValue(3);
    std::cout << "[normtb] norm_iso_ob::sum_me_corr               = " << ob << std::endl;
    std::cout << "[normtb] norm_iso_ob::sum_me_corr/(A-1)         = " << ob / (spec.A - 1.) << std::endl;
    return 0;
}
