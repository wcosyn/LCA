/**
 * @file spectral.cpp
 * @brief Spectral function P(p, E) of the protons and neutrons of a nucleus (lca::SpectralFunction).
 */
#include "cliargs.h"
#include "driver.h"
#include "driver_steps.h"
#include "nucleus_iso.h"
#include "provenance.h"
#include <cmath>
#include <memory>
#include <string>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    const std::string usage = "spectral A Z name hardcore|vmc outputdir [a=45] [b=25] [correlations=all|none|central,tensor,spinisospin] [kmax=4.9] [kstep=0.1] [Emax=600] [Estep=1] [energies=file] [pke=no|yes] [cm=no|yes] [meanfield=ho|ws|wsfit] [quanta=N]\n"
                              "        spectral function P(p,E) of the protons and neutrons: one hole (by shell) and two holes with a nucleon in the continuum; the integral over E is the\n"
                              "        momentum distribution of obmd; A >= 3;\n"
                              "        cm=yes: without the motion of the centre of mass of the nucleus (meanfield=ws: approximately, the integral over E is obmd);\n"
                              "        meanfield=ws: Woods-Saxon functions, expanded in oscillator functions with up to quanta quanta;\n"
                              "        energies=file: changes of the energies of the holes, one per line: '0s1/2 p mean=38 width=8 shape=auto|bw|gauss' [MeV, full width at half maximum],\n"
                              "        'separation p|n 15.9', 'threshold pp|nn|np 27.4'. Defaults: measured masses, Woods-Saxon eigenvalues, shape=auto (the header of the output has the table);\n"
                              "       (hardcore|vmc may also be written hard|soft or 1|0, or given as central=hardcore|vmc anywhere on the line instead of the positional argument;\n"
                              "        pke=yes: also spectral_pke.p.dat, spectral_pke.n.dat, tables for event generators (GENIE, NuWro) in MeV;\n"
                              "        writes <outputdir>/<name>/<settings>/spectral.p.dat and spectral.n.dat)";
    cli::RunOptions run;
    driver::NucleusSpec spec;
    driver::SpectralOptions options;
    std::string outputdir;
    driver::parse_or_fail(usage, [&] {
        std::string value;
        if (cli::take_value(argc, argv, "Emax", value)) options.Emax = cli::parse_double(value, "Emax", 0.1, 3000.);
        if (cli::take_value(argc, argv, "Estep", value)) options.Estep = cli::parse_double(value, "Estep", 0.1, 3000.);
        cli::take_value(argc, argv, "energies", options.energies);
        options.pke = cli::take_switch(argc, argv, "pke");
        if (options.Emax < options.Estep) throw cli::Error("Emax must not be smaller than Estep");
        if (std::fabs(options.Emax / options.Estep - std::round(options.Emax / options.Estep)) > 1e-6) throw cli::Error("Emax must be a multiple of Estep");
        cli::take_central_key(argc, argv, 4);
        cli::check_argc(argc, 5, 14);
        spec = driver::parse_nucleus(argv, 1);
        if (spec.A < 3) throw cli::Error("the spectral function needs at least three nucleons");
        run = cli::parse_run_options(argv, 6, argc, {"kmax", "kstep"}, nullptr, nullptr, true);
        run.central = cli::parse_central(argv[4]);
        if (run.layout != options::Layout::Tree) throw cli::Error("spectral has the tree layout only");
        outputdir = argv[5];
        cli::check_dir(outputdir, "output directory");
        cli::check_data_dir();
    });
    driver::begin_run(argc, argv, spec, run);
    provenance::set("output directory", outputdir);
    std::unique_ptr<NucleusIso> nuc = driver::make_nucleus(spec, run);
    driver::write_spectral(*nuc, spec, run, driver::compute_norms(*nuc, run), outputdir, options);
}
