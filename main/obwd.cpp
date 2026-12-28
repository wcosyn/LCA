#include "wigner_iso_ob3.h"
#include "log.h"
#include "paths.h"
#include "integration_params.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include <string>
#include <cstdlib>
#include <cassert>
#include <sstream>
#include "threej.h"
#include "cliargs.h"
#include "provenance.h"
#include "output_layout.h"
#include "driver.h"
#include "driver_steps.h"


int main(int argc,char* argv[]){
    driver::start(argc, argv);
    const std::string usage = "obwd A Z name hardcore|vmc [a=45] [b=25] [qmax=18] [correlations=all|none|central,tensor,spinisospin] [layout=tree|legacy] [meanfield=ho|ws|wsfit] [quanta=] [kmax=4.9] [kstep=0.1] [rmax=] [rstep=] [cm=no|yes] [nA=] [lA=] [nB=] [lB=] [S=0|1] [T=0|1]\n"
        "        nA, lA (bra), nB, lB (ket), S, T keep only these pair states (before the correlation operator), the file names then end with the selection; qmax has no effect;\n"
        "        cm=yes: k and r relative to the centre of mass of the nucleus (A >= 3; meanfield=ws: exactly from the mean field, approximately from the correlated part and for selections);\n"
        "       (hardcore|vmc may also be written hard|soft or 1|0, or given as central=hardcore|vmc anywhere on the line instead of the positional argument; legacy: two numbers `a b` instead of the key=value options;\n"
        "        run from a directory such that ../data/mosh resolves; output is written to the current directory,\n"
        "        ./<name>/<settings>/obwd.<channel>.dat; layout=legacy: the old names ./wigner_iso_ob2.*, see include/output_layout.h)";
    cli::RunOptions run; options::Central central;
    driver::NucleusSpec spec;
    lca::StateSelection selection;
    driver::parse_or_fail(usage, [&] {
        cli::take_central_key(argc, argv, 4); // central=hardcore|vmc may replace the positional argument
        cli::check_argc(argc, 4, 22);
        spec = driver::parse_nucleus(argv, 1);
        central = cli::parse_central(argv[4]);
        run = cli::parse_run_options(argv, 5, argc, {"kmax", "kstep", "rmax", "rstep"}, &selection, nullptr, true); run.central = central;
        if (run.cm && spec.A < 3) throw cli::Error("cm=yes: the Wigner distribution needs A >= 3");
        cli::check_grid(run.grid, spec.A, true);
        cli::check_data_dir();
    });
    driver::begin_run(argc, argv, spec, run);
    provenance::set("radial integral", integration::describe(integration::com_fixed));
    provenance::set("correlation function integrals", integration::describe_cf());

    std::unique_ptr<NucleusIso> nuc = driver::make_nucleus(spec, run);
    driver::write_obwd(*nuc, spec, run, driver::compute_norms(*nuc, run), ".", selection);
}
