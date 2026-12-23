/**
 * @file tbmd_rel.cpp
 * @brief Relative two-nucleon momentum distribution n2(k) per type of the measured pair (lca::RelativeDensity): mean field, two-body and three-body part.
 *
 * It is the distribution of tbmd_td integrated over P and the angle, with the same norms and selections. tbmd_rel_triplets is the former calculation with
 * three-nucleon states.
 */
#include "cliargs.h"
#include "density_rel.h"
#include "driver.h"
#include "relative_density.h"
#include <iostream>
#include <memory>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    driver::NucleusSpec spec;
    driver::PairRun run;
    run.each_allowed = true;
    run.sel.pairs = "each";
    driver::parse_or_fail("tbmd_rel A Z name [pairs=each|pp|nn|np] [parts=all|2b|3b] [central=hardcore|vmc] [a=45] [b=25] [correlations=all|central,tensor,spinisospin]\n"
                          "        [normalised=no|yes] [kmax=4.9] [kstep=0.1] [triplets=yes|no] [terms=yes|no] [nA=] [lA=] [nB=] [lB=] [S=0|1] [T=0|1]\n"
                          "        type of the measured pair, pairs=each (default): the files of pp, nn and np from one calculation; add them for all pairs (python: lca.add_pairs);\n"
                          "        parts=2b: without the three-body part (fast for heavy nuclei), parts=3b: the three-body part only;\n"
                          "        nA=, lA=, nB=, lB=, S=, T=: only these states of the correlated pair (n, l of bra and ket before the correlation operator acts);\n"
                          "        triplets=no: leaves out the columns with the three-body part split by correlated pair + spectator, 3b[pp+p], 3b[np+p], ...;\n"
                          "        terms=no: leaves out the columns per correlation function, which take most of the time;\n"
                          "        normalised=yes: pp, nn and np pairs are each divided by their own norm and integrate to the number of pairs;\n"
                          "        without it the files have the norms and how to apply them in the header", [&] {
        cli::check_argc(argc, 3, 21);
        spec = driver::parse_nucleus(argv, 1);
        run = driver::parse_pair_run(argv, 4, argc, {"pairs", "parts", "nA", "lA", "nB", "lB", "S", "T", "central", "a", "b", "correlations", "normalised", "kmax", "kstep", "triplets", "terms"}, run);
        if (run.settings.grid.kmax > density_rel::K_LIMIT) throw cli::Error("kmax must be at most " + std::to_string((int)density_rel::K_LIMIT));
        cli::check_grid(run.settings.grid, spec.A, false);
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, run);
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus(spec);
    lca::PairOutput out; // the type is set for every file
    out.normalised = run.normalised;
    out.two_body = run.two_body;
    out.triplets = run.triplets && run.three_body;
    out.selection = run.sel;
    const driver::PairNorms norms = driver::pair_norms(spec, run.settings);
    // with a selection the file has less than all pairs; it is divided by the norm of all of them
    const driver::PairNorms in_file = run.sel.any() ? driver::selected_integrals(spec, run.settings, run.sel) : norms;

    const std::vector<double> ks = run.settings.grid.k();
    const lca::RelativeDensity density(*nucleus, run.settings, ks, run.three_body, run.sel);
    std::unique_ptr<lca::CorrelationTerms> terms;
    if (run.terms) terms = std::make_unique<lca::CorrelationTerms>(*nucleus, run.settings, ks, run.two_body, run.three_body, run.sel);

    for (int type = 0; type < 3; type++) {
        out.type = lca::PairDensity::Type(lca::PairDensity::PP + type);
        if (run.sel.pairs != "each" && run.sel.pairs != lca::PairDensity::names()[out.type]) continue;
        if (out.normalised) out.norm = norms.relative(type);
        else out.notes = driver::norm_notes(norms, type, run.sel.any() ? &in_file : nullptr);
        driver::print_pair_norms("tbmd_rel", in_file, out, run.three_body);
        lca::write_relative_density(lca::relative_density_file(".", spec.name, run.settings, out, run.three_body, run.terms), density, run.three_body, terms.get(), out, run.settings, spec.A, spec.Z);
    }
    return 0;
}
