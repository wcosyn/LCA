#include "cliargs.h"
#include "log.h"
#include "lca_error.h"
#include "paths.h"
#include "provenance.h"
#include "output_layout.h"
#include "driver.h"
#include "driver_steps.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include "kinenergy_iso_ob.h"
#include "isomatrixelement.h"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    const std::string usage = "kinenergy A Z name hardcore|vmc outputdir [a=45] [b=25] [correlations=all|none|central,tensor,spinisospin] [layout=tree|legacy] [meanfield=ho|ws|wsfit] [quanta=] [cm=no|yes]\n"
        "       one-body kinetic energy per nucleon (MeV) in the LCA, mean field and correlated, per isospin channel\n"
        "       (hardcore|vmc may also be written hard|soft or 1|0, or given as central=hardcore|vmc anywhere on the line instead of the positional argument; the integral over the momentum is analytic, no k grid; qmax is not used;\n"
        "        cm=yes removes the kinetic energy of the centre of mass, with meanfield=ws with its second moment in the mean field;\n"
        "        writes <outputdir>/<name>/<settings>/kinenergy.dat; layout=legacy: <outputdir>/kinenergy_iso.<name>.<settings>.dat)";
    driver::NucleusSpec spec;
    std::string outputdir;
    cli::RunOptions run;
    driver::parse_or_fail(usage, [&] {
        cli::take_central_key(argc, argv, 4); // central=hardcore|vmc may replace the positional argument
        cli::check_argc(argc, 5, 12);
        spec = driver::parse_nucleus(argv, 1);
        run = cli::parse_run_options(argv, 6, argc, {}, nullptr, nullptr, true);
        run.central = cli::parse_central(argv[4]);
        outputdir = argv[5];
        cli::check_dir(outputdir, "output directory");
        cli::check_data_dir();
    });
    driver::begin_run(argc, argv, spec, run);
    provenance::set("output directory", outputdir);

    std::unique_ptr<NucleusIso> nuc = driver::make_nucleus(spec, run);
    driver::write_kinenergy(*nuc, spec, run, driver::compute_norms(*nuc, run), outputdir);
    return 0;
}
