/**
 * @file tbmd_td.cpp
 * @brief Two-nucleon momentum distribution n2(k, P), and with Kmax= its dependence on the angle between k and P as multipoles (lca::PairDensity).
 *
 * Work in progress: the three-body part of the correlated distribution is not implemented. The integrals of the mean-field and the
 * two-body part are written at the end of the file and should agree with the printed norms up to the grid. The distribution is
 * divided by the LCA norm (driver::pair_norm, it includes the three-body part) with normalised=yes only.
 */
#include "cliargs.h"
#include "driver.h"
#include "norm_iso_ob.h"
#include "pair_density.h"
#include <algorithm>
#include <iostream>
#include <memory>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    driver::NucleusSpec spec;
    driver::PairRun run;
    driver::parse_or_fail("tbmd_td A Z name [pairs=all|pp|nn|np] [central=hardcore|vmc] [a=45] [b=25] [correlations=all|central,tensor,spinisospin]\n"
                          "        [normalised=no|yes] [kmax=4.95] [kstep=0.05] [Pmax=4.95] [Pstep=0.05] [Kmax=0]\n"
                          "        Kmax=2, 4, ...: adds the multipoles K = 2 ... Kmax of the angle between k and P, n2(k,P,theta) = 1/2 sum_K n_K(k,P) P_K(cos theta)\n"
                          "        (no three-body part yet; normalised=yes with pairs=all only)", [&] {
        cli::check_argc(argc, 3, 14);
        spec = driver::parse_nucleus(argv, 1);
        run = driver::parse_pair_run(argv, 4, argc, {"pairs", "central", "a", "b", "correlations", "normalised", "kmax", "kstep", "Pmax", "Pstep", "Kmax"});
        run.settings.grid = options::Grid(); // the grids of tbmd_td are in run.grid
        try { run.grid.P(); } catch (const std::invalid_argument& e) { throw cli::Error(e.what()); }
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, run);
    const double norm = run.normalised ? driver::pair_norm(spec, run.settings) : 1.;
    if (run.normalised) std::cout << "[tbmd_td] divided by the norm " << norm << std::endl;

    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus(spec);
    int Kmax = run.Kmax;
    const int largest = lca::PairDensity::largest_multipole(*nucleus, run.settings.corr.tensor);
    if (Kmax > largest) {
        std::cout << "[tbmd_td] the multipoles K > " << largest << " vanish" << std::endl;
        Kmax = largest;
    }
    const std::vector<std::string>& names = lca::PairDensity::names();
    const lca::PairDensity::Type type = lca::PairDensity::Type(std::find(names.begin(), names.end(), run.sel.pairs) - names.begin());

    // numbers of pairs and their correlated norms C = A/2 times the channels of the one-body norm (two nucleons per pair, one-body operator / (A-1))
    norm_iso_ob no(nucleus.get(), IsoMatrixElement(1., 1., 1., 1.), run.settings);
    const IsoMatrixElement c = no.sum_me_corr({-1, -1, -1, -1});
    const int N = spec.A - spec.Z;
    const double pairs[4] = {0.5 * spec.A * (spec.A - 1), 0.5 * spec.Z * (spec.Z - 1), 0.5 * N * (N - 1), double(N) * spec.Z};
    const double corr[4] = {c.getValue(0) + c.getValue(1) + c.getValue(2) + c.getValue(3), c.getValue(0), c.getValue(1), c.getValue(2) + c.getValue(3)};
    std::cout << "[tbmd_td] normalisation mf\t" << pairs[type] / norm << std::endl;
    std::cout << "[tbmd_td] normalisation 2b corr\t" << corr[type] * spec.A / 2. / norm << std::endl;
    std::cout << "[tbmd_td] the three-body part is not implemented" << std::endl;

    const lca::PairDensity density(*nucleus, run.settings, run.grid.k(), run.grid.P(), Kmax);
    lca::write_pair_density(lca::pair_density_file(".", spec.name, type, run.settings, run.grid, Kmax, run.normalised), density, type, run.settings, spec.A, spec.Z, norm);
    return 0;
}
