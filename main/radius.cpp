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
#include "rms_iso_ob.h"
#include "isomatrixelement.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

/**
 * @brief Norms and rms radii of one nucleus in the LCA (any A, Z), the per-nucleus counterpart of `normob_iso` and `rms_calc`
 *        (which have fixed nucleus lists).
 *
 * Writes, for the all-nucleon / proton / neutron sums, the mean-field norm, the correlated norm and their sum, and the rms
 * radius in the independent-particle model (IPM, unit norm) and in the LCA (LCA3 definition: every isospin channel is divided by
 * its own norm, see the manual), plus the four pair channels.
 */
int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    const std::string usage = "radius A Z name hardcore|vmc outputdir [a=45] [b=25] [correlations=all|none|central,tensor,spinisospin] [layout=tree|legacy] [meanfield=ho|ws|wsfit] [quanta=] [cm=no|yes]\n"
        "       norms and rms radii of one nucleus (any A, Z): mean-field, correlated and total norm and the IPM and LCA3 radii of the all-nucleon, proton and neutron sums\n"
        "       (hardcore|vmc may also be written hard|soft or 1|0, or given as central=hardcore|vmc anywhere on the line instead of the positional argument; qmax is not used;\n"
        "        cm=yes removes the motion of the centre of mass from the radii, with meanfield=ws with its second moments in the mean field;\n"
        "        writes <outputdir>/<name>/<settings>/radius.dat; layout=legacy: <outputdir>/radius.<name>.<settings>.dat)";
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
    driver::write_radius(*nuc, spec, run, driver::compute_norms(*nuc, run), outputdir);
    return 0;
}
