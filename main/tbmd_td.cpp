/**
 * @file tbmd_td.cpp
 * @brief Two-nucleon momentum distribution n2(k, P): mean field, two-body part (lca::PairDensity) and three-body part (lca::SpectatorDensity).
 *
 * With Kmax= or angles= also its dependence on the angle between k and P. The integrals are written at the end of the file and should agree with the
 * printed norms up to the grid. With normalised=yes the pp, nn and np pairs are each divided by their own norm (driver::pair_norms), which
 * always includes the three-body part.
 */
#include "cliargs.h"
#include "driver.h"
#include "pair_density.h"
#include "spectator_density.h"
#include <algorithm>
#include <iostream>
#include <memory>

/// Prints the integrals of the parts of one pair type, after the division by out.norm
static void print_norms(const driver::PairNorms& norms, const lca::PairOutput& out, bool three_body) {
    const std::vector<std::string>& names = lca::PairDensity::names();
    const int type = out.type - lca::PairDensity::PP;
    std::cout << "[tbmd_td] " << names[out.type] << " pairs" << std::endl;
    if (out.normalised) std::cout << "[tbmd_td] divided by the norm " << out.norm << std::endl;
    std::cout << "[tbmd_td] normalisation mf\t" << norms.pairs[type] / out.norm << std::endl;
    std::cout << "[tbmd_td] normalisation 2b corr\t" << norms.two_body[type] / out.norm << std::endl;
    std::cout << "[tbmd_td] normalisation 3b corr\t" << norms.three_body[type] / out.norm << (three_body ? "" : " (not in the file)") << std::endl;
    for (int i = 0; i < lca::SpectatorChannel::COUNT && out.triplets; i++) {
        const lca::SpectatorChannel c = lca::SpectatorChannel::at(i);
        if (c.type() == type) std::cout << "[tbmd_td] normalisation 3b, correlated pair + spectator " << c.name() << "\t" << norms.channels[i] / out.norm << std::endl;
    }
}

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    driver::NucleusSpec spec;
    driver::PairRun run;
    run.each_allowed = true;
    run.sel.pairs = "each";
    driver::parse_or_fail("tbmd_td A Z name [pairs=each|pp|nn|np] [parts=all|2b|3b] [central=hardcore|vmc] [a=45] [b=25] [correlations=all|central,tensor,spinisospin]\n"
                          "        [normalised=no|yes] [kmax=4.95] [kstep=0.05] [Pmax=4.95] [Pstep=0.05] [Kmax=0] [angles=0,30,90] [triplets=yes|no]\n"
                          "        [nA=] [lA=] [nB=] [lB=] [S=0|1] [T=0|1]\n"
                          "        type of the measured pair, pairs=each (default): the files of pp, nn and np from one calculation; add them for all pairs (python: lca.add_pairs);\n"
                          "        parts=2b: without the three-body part (fast for heavy nuclei), parts=3b: the three-body part only;\n"
                          "        Kmax=2, 4, ...: adds the multipoles K = 2 ... Kmax of the angle theta between k and P, n2(k,P,theta) = 1/2 sum_K n_K(k,P) P_K(cos theta);\n"
                          "        angles=: adds n2(k,P,theta) at these angles [degrees];\n"
                          "        nA=, lA=, nB=, lB=, S=, T=: only these states of the correlated pair (n, l of bra and ket before the correlation operator acts);\n"
                          "        triplets=no: leaves out the columns with the three-body part split by correlated pair + spectator, 3b[pp+p], 3b[np+p], ...;\n"
                          "        normalised=yes: pp, nn and np pairs are each divided by their own norm and integrate to the number of pairs;\n"
                          "        without it the files have the norms and how to apply them in the header", [&] {
        cli::check_argc(argc, 3, 23);
        spec = driver::parse_nucleus(argv, 1);
        run = driver::parse_pair_run(argv, 4, argc, {"pairs", "parts", "nA", "lA", "nB", "lB", "S", "T", "central", "a", "b", "correlations", "normalised", "kmax", "kstep", "Pmax", "Pstep", "Kmax", "angles", "triplets"}, run);
        run.settings.grid = options::Grid(); // the grids of tbmd_td are in run.grid
        try { run.grid.P(); } catch (const std::invalid_argument& e) { throw cli::Error(e.what()); }
        cli::check_data_dir();
    });
    driver::begin_pair_run(argc, argv, spec, run);
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus(spec);
    lca::PairOutput out; // the type is set for every file
    out.Kmax = run.Kmax;
    out.angles = run.angles;
    out.normalised = run.normalised;
    out.two_body = run.two_body;
    out.triplets = run.triplets && run.three_body;
    out.selection = run.sel;
    const int largest = lca::PairDensity::largest_multipole(*nucleus, run.settings.corr.tensor);
    if (out.Kmax > largest) {
        std::cout << "[tbmd_td] the multipoles K > " << largest << " of the mean field and the two-body part vanish" << std::endl;
        if (!run.three_body) out.Kmax = largest;
    }
    const driver::PairNorms norms = driver::pair_norms(spec, run.settings);
    // with a selection the file has less than all pairs; it is divided by the norm of all of them
    const driver::PairNorms in_file = run.sel.any() ? driver::selected_integrals(spec, run.settings, run.sel) : norms;

    const std::vector<double> ks = run.grid.k(), Ps = run.grid.P();
    const lca::PairDensity density(*nucleus, run.settings, ks, Ps, std::max(out.Kmax, out.angles.empty() ? 0 : largest), run.sel);
    std::unique_ptr<lca::SpectatorDensity> three;
    if (run.three_body) three = std::make_unique<lca::SpectatorDensity>(*nucleus, run.settings, ks.back() + 0.5 * Ps.back(), run.sel);

    for (int type = 0; type < 3; type++) {
        out.type = lca::PairDensity::Type(lca::PairDensity::PP + type);
        if (run.sel.pairs != "each" && run.sel.pairs != lca::PairDensity::names()[out.type]) continue;
        if (out.normalised) out.norm = norms.relative(type);
        else out.notes = driver::norm_notes(norms, type, run.sel.any() ? &in_file : nullptr);
        print_norms(in_file, out, run.three_body);
        lca::write_pair_density(lca::pair_density_file(".", spec.name, run.settings, run.grid, out, run.three_body), density, three.get(), out, run.settings, spec.A, spec.Z);
    }
    return 0;
}
