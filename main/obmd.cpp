/**
 * @file obmd.cpp
 * @brief One-body momentum distribution n1(p) of a nucleus for all isospin channels (density_iso_ob3).
 */
#include "cliargs.h"
#include "driver.h"
#include "driver_steps.h"
#include "nucleus_iso.h"
#include "paths.h"
#include "provenance.h"
#include <string>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    const std::string usage = "obmd A Z name p|n|all iso hardcore|vmc outputdir [a=45] [b=25] [qmax=18] [correlations=all|central,tensor,spinisospin] [layout=tree|legacy] [meanfield=ho|ws] [quanta=] [kmax=4.9] [kstep=0.1] [nA=] [lA=] [nB=] [lB=] [S=0|1] [T=0|1] [shells=no|yes|pairs] [cm=no|yes]\n"
                              "        nA, lA (bra), nB, lB (ket), S, T keep only these pair states (before the correlation operator), the file names then end with the selection;\n"
                              "        shells=yes: also obmd_shells.dat, a table of all pairs of shells, and n(k) by shell in obmd_shells.all_p.dat, .all_n.dat; pairs: n(k) of every pair of shells too;\n"
                              "        cm=yes removes the motion of the centre of mass (meanfield=ws: exactly from the mean field, approximately from the correlated part, A >= 3, not with a selection or shells=; shells= needs A >= 3);\n"
                              "       (all isospin channels are computed in one run; the arguments `p|n|all iso` have no effect and are kept so that existing scripts work;\n"
                              "        hardcore|vmc may also be written hard|soft or 1|0, or given as central=hardcore|vmc anywhere on the line instead of the positional argument;\n"
                              "        two numbers `a b` are accepted instead of the key=value options; run from a directory such that ../data/mosh resolves;\n"
                              "        writes <outputdir>/<name>/<settings>/obmd.<channel>.dat; layout=legacy: the old names <outputdir>/dens_iso_ob5.*, see include/output_layout.h)";
    cli::RunOptions run;
    driver::NucleusSpec spec;
    lca::StateSelection selection;
    std::string nucleon, pairs, outputdir, shells = "no";
    driver::parse_or_fail(usage, [&] {
        cli::take_central_key(argc, argv, 6); // central=hardcore|vmc may replace the positional argument
        cli::check_argc(argc, 7, 24);
        spec = driver::parse_nucleus(argv, 1);
        nucleon = argv[4];
        cli::parse_choice(nucleon, "nucleon type (4th argument)", {"n", "all", "p"});
        pairs = argv[5];
        for (const char* removed : {"pp", "nn", "np", "pn", "all"})
            if (pairs == removed) throw cli::Error("the pair type '" + pairs + "' (5th argument) was removed, use iso: it writes a file for every isospin channel (the old modes are in the git tag legacy-final)");
        cli::parse_choice(pairs, "pair type (5th argument)", {"iso"});
        const options::Central central = cli::parse_central(argv[6]);
        outputdir = argv[7];
        run = cli::parse_run_options(argv, 8, argc, {"kmax", "kstep"}, &selection, &shells, true);
        cli::check_grid(run.grid, spec.A, false);
        if (shells != "no" && run.mean_field != options::MeanField::Oscillator && selection.any()) throw cli::Error("shells=" + shells + " with a selection of pair states is only there for meanfield=ho");
        if (run.cm && run.mean_field != options::MeanField::Oscillator && spec.A < 3) throw cli::Error("cm=yes with meanfield=ws needs A >= 3");
        if (run.cm && shells != "no" && run.mean_field != options::MeanField::Oscillator) throw cli::Error("cm=yes with shells=" + shells + " is only there for meanfield=ho");
        if (run.cm && shells != "no" && spec.A < 3) throw cli::Error("cm=yes with shells=" + shells + " needs A >= 3");
        run.central = central;
        cli::check_dir(outputdir, "output directory");
        cli::check_data_dir();
    });
    driver::begin_run(argc, argv, spec, run);
    provenance::set("nucleon type", nucleon);
    provenance::set("pair type", pairs);
    provenance::set("output directory", outputdir);

    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus(spec, run);
    NucleusIso& nuc = *nucleus;
    const driver::Norms norms = driver::compute_norms(nuc, run);
    driver::write_obmd(nuc, spec, run, norms, outputdir, selection);
    if (shells != "no")
        driver::write_obmd_shells(nuc, spec, run, norms, outputdir, shells == "pairs", selection);
}
