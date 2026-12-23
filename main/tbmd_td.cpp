/**
 * @file tbmd_td.cpp
 * @brief Two-dimensional two-nucleon momentum distribution n2(k12, P12) (density_td).
 *
 * Work in progress: the three-body part of the correlated distribution is not implemented. The integrals of the mean-field and the
 * two-body part are written at the end of the file and should agree with the printed norms of norm_tb up to the grid. The distribution is
 * divided by the LCA norm (driver::pair_norm, it includes the three-body part) with normalised=yes only.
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
    driver::PairRun run;
    driver::parse_or_fail("tbmd_td A Z name [pairs=all|pp|nn|np] [central=hardcore|vmc] [a=45] [b=25] [correlations=all|central,tensor,spinisospin]\n"
                          "        [normalised=no|yes] [kmax=4.95] [kstep=0.05] [Pmax=4.95] [Pstep=0.05]   (no three-body part yet; normalised=yes with pairs=all only)", [&] {
        cli::check_argc(argc, 3, 13);
        spec = driver::parse_nucleus(argv, 1);
        run = driver::parse_pair_run(argv, 4, argc, {"pairs", "central", "a", "b", "correlations", "normalised", "kmax", "kstep", "Pmax", "Pstep"});
        run.settings.grid = options::Grid(); // the grids of tbmd_td are in run.grid
        try { run.grid.P(); } catch (const std::invalid_argument& e) { throw cli::Error(e.what()); }
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, run);
    const double norm = run.normalised ? driver::pair_norm(spec, run.settings) : 1.;
    if (run.normalised) std::cout << "[tbmd_td] divided by the norm " << norm << std::endl;

    const std::unique_ptr<Nucleus> nucleus = driver::make_pair_nucleus(spec, run.sel.pairs);
    const double npairs = spec.A * (spec.A - 1) * 0.5 / norm;
    norm_tb nt(nucleus.get(), run.settings);
    norm_tb_params ntp = {-1, -1, -1, -1, -1, -1};
    std::cout << "[tbmd_td] normalisation mf\t" << nt.sum_me(ntp) * npairs << std::endl;
    std::cout << "[tbmd_td] normalisation 2b corr\t" << nt.sum_me_corr_coefs(ntp) * npairs << std::endl;
    std::cout << "[tbmd_td] the three-body part is not implemented" << std::endl;
    density_td(nucleus.get(), run.settings, norm).write(".", spec.name.c_str(), run.grid);
    return 0;
}
