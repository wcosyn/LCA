#include "driver_steps.h"
#include "density_iso_ob3.h"
#include "integration_params.h"
#include "kinenergy_iso_ob.h"
#include "lca_error.h"
#include "log.h"
#include "norm_iso_ob.h"
#include "output_layout.h"
#include "provenance.h"
#include "rms_iso_ob.h"
#include "wigner_iso_ob3.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace driver {

Norms compute_norms(NucleusIso& nuc, const options::Settings& s) {
    norm_iso_ob no(&nuc, pair_weights(nuc.getA(), nuc.getZ()), s);
    norm_iso_ob::norm_ob_params nob = {-1, -1, -1, -1};
    Norms n;
    n.mf = no.sum_me_coefs(&nob);
    n.corr = no.sum_me_corr(&nob);
    n.total = n.mf + n.corr;
    return n;
}

void write_radius(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir) {
    const int A = spec.A, Z = spec.Z, N = A - Z;
    const IsoMatrixElement &norm_mf = norms.mf, &norm_corr = norms.corr, &norm = norms.total;
    rms_iso_ob rms(&nuc, norm, s);
    rms_iso_ob::rms_ob_params rp = {-1, -1, -1, -1};
    const IsoMatrixElement ra = rms.sum_me_coefs(&rp), rca = rms.sum_me_corr(&rp);
    const double rIPM = std::sqrt((ra * norm).getValue(6));
    const double rLCA = std::sqrt((ra + rca).getValue(6));
    const double rIPMp = Z > 0 ? std::sqrt((ra * norm).getValue(4) * A / Z) : NAN;
    const double rLCAp = Z > 0 ? std::sqrt((ra + rca).getValue(4) * A / Z) : NAN;
    const double rIPMn = N > 0 ? std::sqrt((ra * norm).getValue(5) * A / N) : NAN;
    const double rLCAn = N > 0 ? std::sqrt((ra + rca).getValue(5) * A / N) : NAN;

    std::ostringstream body;
    body << std::setprecision(10);
    body << "# norms: species  mean_field  correlated  total   (all nucleons, protons, neutrons; IsoMatrixElement::norm / norm_p / norm_n)\n"
         << "norm_all\t" << norm_mf.norm(A, Z) << "\t" << norm_corr.norm(A, Z) << "\t" << norm.norm(A, Z) << "\n";
    if (Z > 0) body << "norm_p\t" << norm_mf.norm_p(A, Z) << "\t" << norm_corr.norm_p(A, Z) << "\t" << norm.norm_p(A, Z) << "\n";
    if (N > 0) body << "norm_n\t" << norm_mf.norm_n(A, Z) << "\t" << norm_corr.norm_n(A, Z) << "\t" << norm.norm_n(A, Z) << "\n";
    body << "# pair channels of the norm: channel  mean_field  correlated  total  (as used by the operators, pair weights included)\n";
    const char* ch[4] = {"pp", "nn", "np_p", "np_n"};
    for (int i = 0; i < 4; i++)
        body << "norm_" << ch[i] << "\t" << norm_mf.getValue(i) << "\t" << norm_corr.getValue(i) << "\t" << norm.getValue(i) << "\n";
    body << "# rms radii [fm]: species  r_IPM  r_LCA3   (LCA3: every isospin channel divided by its own norm, the definition)\n"
         << "rms_all\t" << rIPM << "\t" << rLCA << "\n"
         << "rms_p\t" << rIPMp << "\t" << rLCAp << "\n"
         << "rms_n\t" << rIPMn << "\t" << rLCAn << "\n";
    lca::logger::info() << "norm " << norm.norm(A, Z) << "  r_IPM " << rIPM << "  r_LCA3 " << rLCA << " fm  (p " << rLCAp << ", n " << rLCAn << ")" << std::endl;

    const std::string stem = layout::json_stem("radius", outputdir, spec.name, s);
    const std::string file = s.layout == options::Layout::Tree ? layout::run_dir(outputdir, spec.name, s) + "/radius.dat"
                                                                : outputdir + "/radius." + spec.name + "." + s.tag() + ".dat";
    std::ofstream out;
    lca::open_out(out, file);
    out << provenance::header() << body.str();
    lca::close_out(out, file);
    provenance::write_json(stem);
    lca::logger::info() << "written " << file << std::endl;
}

void write_kinenergy(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& run, const Norms& norms, const std::string& outputdir) {
    const int A = spec.A, Z = spec.Z, N = A - Z;
    const std::string& name = spec.name;
    const IsoMatrixElement& norm = norms.total;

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
}

void write_obmd(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir) {
    density_iso_ob3 dob3(&nuc, norms.total, s); // nucleus, norm, settings
    /* qmax is the maximum value of q in the sum in Eq. D.37 in Maartens thesis
     * note that this equation is incorrect/incomplete, see manual
     */
    double mf, corr;
    if (s.layout == options::Layout::Tree) dob3.write_files(layout::tree_files("obmd", outputdir, spec.name, s), mf, corr);
    else dob3.write(outputdir, spec.name, mf, corr, -1, -1, -1, -1, s.hard()); // outputdir, outputname, nA,lA,nB,lB,t,mean field integral,corr integral
    provenance::write_json(layout::json_stem("obmd", outputdir, spec.name, s));
    lca::logger::info() << "[obmd] momentum distributions of " << spec.name << " written to " << outputdir << std::endl;
}

void write_obwd(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir) {
    wigner_iso_ob3 dob3(&nuc, norms.total, s); // nucleus, norm, settings (s.qmax: see write_obmd)
    double mf, corr;
    if (s.layout == options::Layout::Tree) dob3.write_files(layout::tree_files("obwd", outputdir, spec.name, s), mf, corr);
    else dob3.write(outputdir, spec.name, mf, corr, -1, -1, -1, -1); // outputdir, outputname, nA,lA,nB,lB,t,mean field integral,corr integral
    provenance::write_json(layout::json_stem("obwd", outputdir, spec.name, s));
    lca::logger::info() << "[obwd] Wigner distributions of " << spec.name << " written to " << outputdir << " ("
                        << (s.layout == options::Layout::Tree ? "tree layout: " + outputdir + "/" + spec.name + "/" + s.tag() : std::string("wigner_iso_ob2*")) << ")" << std::endl;
}

} // namespace driver
