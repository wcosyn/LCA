/**
 * @file tbmd_td.cpp
 * @brief Two-dimensional two-nucleon momentum distribution n2(k12, P12) (density_td).
 *
 * Work in progress: the three-body part of the correlated distribution is not implemented, and the class runs on one thread. Hard-core
 * central, tensor and spin-isospin correlations. The distribution is not divided by the LCA norm; the integrals of the mean-field and the
 * two-body part are written at the end of the file and should agree with the printed norms of norm_tb up to the grid.
 */
#include "cliargs.h"
#include "density_td.h"
#include "driver.h"
#include "norm_tb.h"
#include <iostream>
#include <memory>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    driver::NucleusSpec spec;
    driver::PairSelection sel;
    driver::parse_or_fail("tbmd_td A Z name [pairs=all|pp|nn|np]   (no three-body part yet)", [&] {
        cli::check_argc(argc, 3, 4);
        spec = driver::parse_nucleus(argv, 1);
        sel = driver::parse_pair_selection(argv, 4, argc, false);
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, sel);
    driver::setup_wavefunctions(spec.A);

    const std::unique_ptr<Nucleus> nucleus = driver::make_pair_nucleus(spec, sel.pairs);
    const double npairs = spec.A * (spec.A - 1) * 0.5;
    norm_tb nt(nucleus.get(), true, true, true);
    norm_tb::norm_tb_params ntp = {-1, -1, -1, -1, -1, -1};
    std::cout << "[tbmd_td] normalisation mf\t" << nt.sum_me(&ntp) * npairs << std::endl;
    std::cout << "[tbmd_td] normalisation 2b corr\t" << nt.sum_me_corr_coefs(&ntp) * npairs << std::endl;
    std::cout << "[tbmd_td] the three-body part is not implemented" << std::endl;
    density_td(nucleus.get(), true, true, true, 1.).write(".", spec.name.c_str());
    return 0;
}
