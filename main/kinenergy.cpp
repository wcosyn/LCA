#include "cliargs.h"
#include "log.h"
#include "lca_error.h"
#include "paths.h"
#include "provenance.h"
#include "output_layout.h"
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
        "       (hardcore|vmc may also be written hard|soft or 1|0; the integral over the momentum is analytic, no k grid; qmax is not used;\n"
        "        legacy layout writes <outputdir>/kinenergy_iso.<name>.<settings>.dat, tree layout <outputdir>/<name>/<settings>/kinenergy.dat)";
    int A, Z;
    std::string name, outputdir;
    cli::RunOptions run;
    try {
        cli::check_argc(argc, 5, 9);
        A = cli::parse_int(argv[1], "A", 1, 300);
        Z = cli::parse_int(argv[2], "Z", 0, 300);
        cli::check_nucleus(A, Z);
        name = cli::check_name(argv[3]);
        run = cli::parse_run_options(argv, 6, argc);
        run.central = cli::parse_central(argv[4]);
        outputdir = argv[5];
        cli::check_dir(outputdir, "output directory");
        cli::check_data_dir();
    } catch (cli::Error& e) { cli::fail(e, usage); }
    provenance::init(argc, argv);
    paths::setup();
    provenance::set("A", A);
    provenance::set("Z", Z);
    provenance::set("name", name);
    provenance::set_settings(run);
    provenance::set("output directory", outputdir);

    const int N = A - Z;
    NucleusIso nuc(paths::cache_dir(), paths::cache_dir(), A, Z);
    const double d = double(A) * (A - 1);
    // pair weights of the channels as in rms_iso / obmd (a nucleus with Z = 1 or N = 1 has no pp or nn pairs: placeholder 1)
    const IsoMatrixElement prenorm(Z > 1 ? Z * (Z - 1.) / d : 1., N > 1 ? N * (N - 1.) / d : 1., double(N) * Z / d, double(N) * Z / d);
    norm_iso_ob no(&nuc, prenorm, run);
    norm_iso_ob::norm_ob_params nob = {-1, -1, -1, -1};
    const IsoMatrixElement norm = no.sum_me_coefs(&nob) + no.sum_me_corr(&nob);

    kinenergy_iso_ob kin(&nuc, norm, run);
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
