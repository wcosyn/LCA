/**
 * @file obdens.cpp
 * @brief Density rho(r) of a nucleus for all isospin channels (density_iso_ob3::compute_density()).
 */
#include "cliargs.h"
#include "driver.h"
#include "driver_steps.h"
#include "nucleus_iso.h"
#include "provenance.h"
#include <memory>
#include <string>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    const std::string usage = "obdens A Z name hardcore|vmc outputdir [a=45] [b=25] [correlations=all|none|central,tensor,spinisospin] [meanfield=ho|ws|wsfit] [quanta=] [rmax=15] [rstep=0.1] [nA=] [lA=] [nB=] [lB=] [S=0|1] [T=0|1] [cm=no|yes] [charge=no|yes]\n"
                              "        density rho(r) of the protons and neutrons, per isospin channel and correlation function; int r^2 rho(r) dr is the number of nucleons;\n"
                              "        nA, lA (bra), nB, lB (ket), S, T keep only these pair states (before the correlation operator), the file names then end with the selection;\n"
                              "        cm=yes removes the motion of the centre of mass (meanfield=ws: approximately from the correlated part and selections, A >= 3); charge=yes: also obdens.charge.dat, the charge density, with the rms charge radius;\n"
                              "       (hardcore|vmc may also be written hard|soft or 1|0, or given as central=hardcore|vmc anywhere on the line instead of the positional argument;\n"
                              "        writes <outputdir>/<name>/<settings>/obdens.<channel>.dat)";
    cli::RunOptions run;
    driver::NucleusSpec spec;
    lca::StateSelection selection;
    std::string outputdir;
    bool charge = false;
    driver::parse_or_fail(usage, [&] {
        charge = cli::take_switch(argc, argv, "charge");
        cli::take_central_key(argc, argv, 4);
        cli::check_argc(argc, 5, 20);
        spec = driver::parse_nucleus(argv, 1);
        run = cli::parse_run_options(argv, 6, argc, {"rmax", "rstep"}, &selection, nullptr, true);
        run.central = cli::parse_central(argv[4]);
        if (run.layout != options::Layout::Tree) throw cli::Error("obdens has the tree layout only");
        cli::check_density_grid(run.grid);
        if (run.cm && run.mean_field != options::MeanField::Oscillator && spec.A < 3) throw cli::Error("cm=yes with meanfield=ws needs A >= 3");
        if (charge && selection.any()) throw cli::Error("charge=yes: the charge density is there for the sum over all pair states only");
        if (charge && spec.Z == 0) throw cli::Error("charge=yes: there is no charge density without protons");
        outputdir = argv[5];
        cli::check_dir(outputdir, "output directory");
        cli::check_data_dir();
    });
    driver::begin_run(argc, argv, spec, run);
    provenance::set("output directory", outputdir);
    std::unique_ptr<NucleusIso> nuc = driver::make_nucleus(spec, run);
    const driver::Norms norms = driver::compute_norms(*nuc, run);
    driver::write_obdens(*nuc, spec, run, norms, outputdir, selection);
    if (charge) driver::write_charge(*nuc, spec, run, norms, outputdir);
}
