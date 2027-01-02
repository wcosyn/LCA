/**
 * @file tbmd_td.cpp
 * @brief Two-nucleon momentum distribution n2(k, P): mean field, two-body part (lca::PairDensity) and three-body part (lca::SpectatorDensity).
 *
 * With Kmax= or angles= also its dependence on the angle between k and P. The integrals are written at the end of the file and should agree with the
 * printed norms up to the grid. With normalised=yes the pp, nn and np pairs are each divided by their own norm (driver::pair_norms), which
 * always includes the three-body part.
 */
#include "cliargs.h"
#include "triplet_relative_density.h"
#include "driver.h"
#include "driver_steps.h"
#include "pair_density.h"
#include <memory>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    driver::NucleusSpec spec;
    driver::PairRun run;
    run.each_allowed = true;
    options::Grid relative; // of n2(k)
    run.sel.pairs = "each";
    driver::parse_or_fail("tbmd_td A Z name [pairs=each|pp|nn|np] [parts=all|2b|3b] [central=hardcore|vmc] [a=45] [b=25] [correlations=all|none|central,tensor,spinisospin] [meanfield=ho|ws|wsfit] [quanta=] [cm=no|yes]\n"
                          "        [normalised=no|yes] [kmax=4.95] [kstep=0.05] [Pmax=4.95] [Pstep=0.05] [Kmax=0] [odd=no|yes] [angles=0,30,90] [separation=] [triplets=yes|no] [terms=yes|no] [relative=no|yes]\n"
                          "        [nA=] [lA=] [nB=] [lB=] [S=0|1] [T=0|1] [measured_S=0|1|each] [measured_T=0|1|each]\n"
                          "        type of the measured pair, pairs=each (default): the files of pp, nn and np from one calculation; add them for all pairs (python: lca.add_pairs);\n"
                          "        parts=2b: without the three-body part (fast for heavy nuclei), parts=3b: the three-body part only;\n"
                          "        Kmax=2, 4, ...: adds the multipoles K = 2 ... Kmax of the angle theta between k and P, n2(k,P,theta) = 1/2 sum_K n_K(k,P) P_K(cos theta);\n"
                          "        angles=: adds n2(k,P,theta) at these angles [degrees];\n"
                          "        odd=yes: np pairs with k = (k_n-k_p)/2 (neutron minus proton): also the odd K, and the angles theta and 180-theta differ\n"
                          "        (theta < 90: the neutron is the faster one); without it the average of both;\n"
                          "        separation=2.5: adds the part of the mean field and of the two-body part from pairs with |r1-r2| < 2.5 fm (mf_close, corr_close);\n"
                          "        nA=, lA=, nB=, lB=, S=, T=: only these states of the correlated pair (n, l of bra and ket before the correlation operator acts);\n"
                          "        measured_S=, measured_T=: only measured pairs with this total spin and isospin (in the three-body part the measured pair is not\n"
                          "        the correlated one; former names mS=, mT=);\n"
                          "        each: S (T) = 0 and 1 in files of their own, measured_S=each measured_T=each takes hardly longer than one of the four combinations;\n"
                          "        triplets=no: leaves out the columns with the three-body part split by correlated pair + spectator, 3b[pp+p], 3b[np+p], ...;\n"
                          "        terms=no: leaves out the correlated part per correlation function (central, tensor, spiniso and the interference terms);\n"
                          "        relative=yes: also writes the files of tbmd_rel, n2(k), with hardly any extra time (kmax=, kstep= then hold for both, without them each has its own default);\n"
                          "        cm=yes: without the motion of the centre of mass of the nucleus, P is relative to the nucleus at rest (n2(k) does not change);\n"
                          "        with meanfield=ws an approximation (correction of the oscillator with the same radius), A >= 3;\n"
                          "        normalised=yes: pp, nn and np pairs are each divided by their own norm and integrate to the number of pairs;\n"
                          "        without it the files have the norms and how to apply them in the header", [&] {
        cli::check_argc(argc, 3, 30);
        spec = driver::parse_nucleus(argv, 1);
        run = driver::parse_pair_run(argv, 4, argc, {"pairs", "parts", "nA", "lA", "nB", "lB", "S", "T", "measured_S", "measured_T", "central", "a", "b", "correlations", "meanfield", "quanta", "cm", "normalised", "kmax", "kstep", "Pmax", "Pstep", "Kmax", "odd", "angles", "separation", "triplets", "terms", "relative"}, run);
        relative = run.settings.grid;
        if (run.relative) {
            if (relative.kmax > lca::TripletRelativeDensity::K_LIMIT) throw cli::Error("kmax must be at most " + std::to_string((int)lca::TripletRelativeDensity::K_LIMIT) + " with relative=yes");
            cli::check_grid(relative, spec.A, false);
        }
        if (run.settings.cm && spec.A < 3) throw cli::Error("cm=yes: the pair momentum of a nucleus with two nucleons at rest is zero");
        run.settings.grid = options::Grid(); // the grids of tbmd_td are in run.grid
        try { run.grid.P(); } catch (const std::invalid_argument& e) { throw cli::Error(e.what()); }
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, run);
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus(spec, run.settings);
    driver::PairDistributions both = driver::compute_tbmd(*nucleus, run, run.measured_pairs(), run.grid.k(), run.grid.P(), run.relative ? relative.k() : std::vector<double>());
    for (driver::PairCalculation& calculation : both.grid) {
        calculation.record();
        for (int type = 0; type < 3; type++) {
            if (run.sel.pairs != "each" && run.sel.pairs != lca::PairDensity::names()[lca::PairDensity::PP + type])
                continue;
            calculation.select(type);
            const lca::PairOutput& out = calculation.out;
            driver::print_pair_norms("tbmd_td", calculation.integrals, out, run.three_body);
            lca::write_pair_density(lca::pair_density_file(".", spec.name, run.settings, run.grid, out, run.three_body), calculation.table(), *calculation.density, calculation.three.get(), out, run.settings, spec.A, spec.Z);
        }
    }
    run.settings.grid = relative;
    driver::write_tbmd_rel(both.relative, spec, run);
    return 0;
}
