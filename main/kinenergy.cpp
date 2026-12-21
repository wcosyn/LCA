#include "cliargs.h"
#include "log.h"
#include "lca_error.h"
#include "paths.h"
#include "provenance.h"
#include "output_layout.h"
#include "driver.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include "kinenergy_iso_ob.h"
#include "isomatrixelement.h"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

int main(int argc, char* argv[]) {
    provenance::handle_version(argc, argv);
    lca::logger::init(argc, argv);
    const std::string usage = "kinenergy A Z name hardcore|vmc outputdir [a=45] [b=25] [correlations=all|central,tensor,spinisospin] [layout=legacy|tree]\n"
        "       one-body kinetic energy per nucleon (MeV) in the LCA, mean field and correlated, per isospin channel\n"
        "       (hardcore|vmc may also be written hard|soft or 1|0, or given as central=hardcore|vmc anywhere on the line instead of the positional argument; the integral over the momentum is analytic, no k grid; qmax is not used;\n"
        "        legacy layout writes <outputdir>/kinenergy_iso.<name>.<settings>.dat, tree layout <outputdir>/<name>/<settings>/kinenergy.dat)";
    driver::NucleusSpec spec;
    std::string outputdir;
    cli::RunOptions run;
    try {
        cli::take_central_key(argc, argv, 4); // central=hardcore|vmc may replace the positional argument
        cli::check_argc(argc, 5, 9);
        spec = driver::parse_nucleus(argv, 1);
        run = cli::parse_run_options(argv, 6, argc);
        run.central = cli::parse_central(argv[4]);
        outputdir = argv[5];
        cli::check_dir(outputdir, "output directory");
        cli::check_data_dir();
    } catch (cli::Error& e) { cli::fail(e, usage); }
    provenance::init(argc, argv);
    paths::setup();
    driver::record_run(spec, run);
    provenance::set("output directory", outputdir);

    const int A = spec.A, Z = spec.Z, N = A - Z;
    const std::string& name = spec.name;
    std::unique_ptr<NucleusIso> nuc = driver::make_nucleus(spec);
    const IsoMatrixElement norm = driver::total_norm(*nuc, run);

    kinenergy_iso_ob kin(nuc.get(), norm, run);
    kinenergy_iso_ob::kin_ob_params kp = {-1, -1, -1, -1};
    const IsoMatrixElement mf = kin.sum_me_coefs(&kp), co = kin.sum_me_corr(&kp); // channel normalised (hbar^2/2m, summed over all A nucleons)
    const double hb2m = 20.7498; // hbar^2/2m [MeV fm^2], the value used throughout the code

    // Rows: the four pair channels (contributions to the kinetic energy per nucleon of the whole nucleus, they add up to `all`) and the
    // proton / neutron / all-nucleon sums. Every isospin channel is divided by its own norm (the LCA3 definition of rms_calc),
    // IPM = mean field with the unit norm. all_p / all_n are per proton / per neutron, all per nucleon.
    struct Row { const char* ch; int idx; double per; };
    const Row rows[] = {{"pp", 0, double(A)}, {"nn", 1, double(A)}, {"np_p", 2, double(A)}, {"np_n", 3, double(A)},
                        {"all_p", 4, double(Z)}, {"all_n", 5, double(N)}, {"all", 6, double(A)}};
    std::ostringstream body;
    body << std::setprecision(8);
    body << "# columns: channel  T_IPM  T_LCA  T_mf  T_corr   [MeV]\n"
         << "#   pp nn np_p np_n: contribution of the pair channel to the kinetic energy per nucleon of the nucleus (they add up to `all`)\n"
         << "#   all_p / all_n / all: kinetic energy per proton / per neutron / per nucleon\n"
         << "#   T_IPM mean field with unit norm; T_LCA = T_mf + T_corr, each channel normalised with its own norm (T_mf: mean field part, T_corr: correlated part)\n";
    for (const Row& r : rows) {
        double ipm = 0, lca = 0, mfp = 0, cop = 0;
        if (r.per > 0) {
            ipm = (mf * norm).getValue(r.idx) * hb2m / r.per;
            mfp = mf.getValue(r.idx) * hb2m / r.per;
            cop = co.getValue(r.idx) * hb2m / r.per;
            lca = mfp + cop;
        }
        if (r.per > 0) body << r.ch << "\t" << ipm << "\t" << lca << "\t" << mfp << "\t" << cop << "\n";
        else body << r.ch << "\tnan\tnan\tnan\tnan\n";
        lca::logger::info() << std::setw(6) << r.ch << "  IPM " << ipm << "  LCA " << lca << "  (mean field " << mfp << ", correlated " << cop << ") MeV" << std::endl;
    }

    const std::string stem = layout::json_stem("kinenergy", outputdir, name, run);
    const std::string file = run.layout == options::Layout::Tree ? layout::run_dir(outputdir, name, run) + "/kinenergy.dat"
                                                                  : outputdir + "/kinenergy_iso." + name + "." + run.tag() + ".dat";
    std::ofstream out;
    lca::open_out(out, file);
    out << provenance::header() << body.str();
    lca::close_out(out, file);
    provenance::write_json(stem);
    lca::logger::info() << "written " << file << std::endl;
    return 0;
}
