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


void ob(std::string name, NucleusIso *nuc, const options::Settings& s){

    IsoMatrixElement norm_all = driver::total_norm(*nuc, s); // mean field + correlated norm per isospin channel

    wigner_iso_ob3 dob3(nuc,norm_all,s); // nucleus, norm, settings (s.qmax: see below)
    /* qmax is the maximum value of q in the sum in Eq. D.37 in Maartens thesis
     * note that this equation is incorrect/incomplete, see manual
     */
    double mf,corr;
    if (s.layout == options::Layout::Tree) dob3.write_files(layout::tree_files("obwd", ".", name, s), mf, corr);
    else dob3.write(".",name,mf,corr,-1,-1,-1,-1); // outputdir, outputname, nA,lA,nB,lB,t,mean field integral,corr integral
}

int main(int argc,char* argv[]){
    provenance::handle_version(argc, argv);
    lca::logger::init(argc, argv);
    const std::string usage = "obwd A Z name hardcore|vmc [a=45] [b=25] [qmax=10] [correlations=all|central,tensor,spinisospin] [layout=legacy|tree]\n"
        "       (hardcore|vmc may also be written hard|soft or 1|0, or given as central=hardcore|vmc anywhere on the line instead of the positional argument; legacy: two numbers `a b` instead of the key=value options;\n"
        "        run from a directory such that ../data/mosh resolves; output is written to the current directory,\n"
        "        layout=tree: ./<name>/<settings>/obwd.<channel>.dat, see include/output_layout.h)";
    cli::RunOptions run; options::Central central;
    driver::NucleusSpec spec;
    try {
        cli::take_central_key(argc, argv, 4); // central=hardcore|vmc may replace the positional argument
        cli::check_argc(argc, 4, 8);
        spec = driver::parse_nucleus(argv, 1);
        central = cli::parse_central(argv[4]);
        run = cli::parse_run_options(argv, 5, argc); run.central = central;
        cli::check_data_dir();
    } catch (cli::Error& e) { cli::fail(e, usage); }
    provenance::init(argc, argv);
    paths::setup();
    driver::record_run(spec, run);
    provenance::set("radial integral", integration::describe(integration::wigner_fixed));
    provenance::set("correlation function integrals", integration::describe_cf());

    std::unique_ptr<NucleusIso> nuc = driver::make_nucleus(spec);
    ob(spec.name,nuc.get(),run);
    provenance::write_json(layout::json_stem("obwd", ".", spec.name, run));
    lca::logger::info() << "[obwd] Wigner distributions of " << spec.name << " written to the current directory (" << (run.layout == options::Layout::Tree ? "tree layout: ./" + spec.name + "/" + run.tag() : std::string("wigner_iso_ob2*")) << ")" << std::endl;
}
