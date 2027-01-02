/**
 * @file tbmd_rel.cpp
 * @brief Relative two-nucleon momentum distribution n2(k) per type of the measured pair (lca::RelativeDensity): mean field, two-body and three-body part.
 *
 * It is the distribution of tbmd_td integrated over P and the angle, with the same norms and selections. tbmd_rel_triplets is the former calculation with
 * three-nucleon states.
 */
#include "cliargs.h"
#include "triplet_relative_density.h"
#include "driver.h"
#include "driver_steps.h"
#include "relative_density.h"
#include <memory>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    driver::NucleusSpec spec;
    driver::PairRun run;
    run.each_allowed = true;
    run.sel.pairs = "each";
    driver::parse_or_fail("tbmd_rel A Z name [pairs=each|pp|nn|np] [parts=all|2b|3b] [central=hardcore|vmc] [a=45] [b=25] [correlations=all|none|central,tensor,spinisospin] [meanfield=ho|ws|wsfit] [quanta=]\n"
                          "        [normalised=no|yes] [kmax=4.9] [kstep=0.1] [triplets=yes|no] [terms=yes|no] [nA=] [lA=] [nB=] [lB=] [S=0|1] [T=0|1] [measured_S=0|1|each] [measured_T=0|1|each]\n"
                          "        type of the measured pair, pairs=each (default): the files of pp, nn and np from one calculation; add them for all pairs (python: lca.add_pairs);\n"
                          "        parts=2b: without the three-body part (fast for heavy nuclei), parts=3b: the three-body part only;\n"
                          "        nA=, lA=, nB=, lB=, S=, T=: only these states of the correlated pair (n, l of bra and ket before the correlation operator acts);\n"
                          "        measured_S=, measured_T=: only measured pairs with this total spin and isospin (in the three-body part the measured pair is not\n"
                          "        the correlated one; former names mS=, mT=);\n"
                          "        each: S (T) = 0 and 1 in files of their own, measured_S=each measured_T=each takes hardly longer than one of the four combinations;\n"
                          "        triplets=no: leaves out the columns with the three-body part split by correlated pair + spectator, 3b[pp+p], 3b[np+p], ...;\n"
                          "        terms=no: leaves out the columns per correlation function;\n"
                          "        normalised=yes: pp, nn and np pairs are each divided by their own norm and integrate to the number of pairs;\n"
                          "        without it the files have the norms and how to apply them in the header", [&] {
        cli::check_argc(argc, 3, 25);
        spec = driver::parse_nucleus(argv, 1);
        run = driver::parse_pair_run(argv, 4, argc, {"pairs", "parts", "nA", "lA", "nB", "lB", "S", "T", "measured_S", "measured_T", "central", "a", "b", "correlations", "meanfield", "quanta", "normalised", "kmax", "kstep", "triplets", "terms"}, run);
        if (run.settings.grid.kmax > lca::TripletRelativeDensity::K_LIMIT) throw cli::Error("kmax must be at most " + std::to_string((int)lca::TripletRelativeDensity::K_LIMIT));
        cli::check_grid(run.settings.grid, spec.A, false);
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, run);
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus(spec, run.settings);
    std::vector<driver::PairCalculation> calculations = driver::compute_tbmd_rel(*nucleus, run, run.measured_pairs(), run.settings.grid.k());
    driver::write_tbmd_rel(calculations, spec, run);
    return 0;
}
