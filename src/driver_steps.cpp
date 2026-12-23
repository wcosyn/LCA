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
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace driver {

namespace {
/** @brief Record a grid in the provenance. @param key name of the entry @param unit unit of the values @param values the grid, at least two points */
void record_grid(const std::string& key, const std::string& unit, const std::vector<double>& values) {
    std::ostringstream s;
    s << values.size() << " points from 0 to " << values.back() << " " << unit << ", step " << values[1];
    provenance::set(key, s.str());
}
}

Norms compute_norms(NucleusIso& nuc, const options::Settings& s) {
    norm_iso_ob no(&nuc, pair_weights(nuc.getA(), nuc.getZ()), s);
    lca::RelativeSelection nob = {-1, -1, -1, -1};
    Norms n;
    n.mf = no.sum_me_coefs(nob);
    n.corr = no.sum_me_corr(nob);
    n.total = n.mf + n.corr;
    return n;
}

Radii compute_radii(NucleusIso& nuc, const options::Settings& s, const Norms& norms) {
    const int A = nuc.getA(), Z = nuc.getZ(), N = A - Z;
    const IsoMatrixElement& norm = norms.total;
    rms_iso_ob rms(&nuc, norm, s);
    lca::RelativeSelection rp = {-1, -1, -1, -1};
    const IsoMatrixElement ra = rms.sum_me_coefs(rp), rca = rms.sum_me_corr(rp);
    // nucleons: number of nucleons of the species, A for all; index: see IsoMatrixElement::getValue
    auto radius = [&](int index, int nucleons) {
        if (nucleons == 0) return Radii::Species{NAN, NAN};
        const double weight = double(A) / nucleons;
        return Radii::Species{std::sqrt((ra * norm).getValue(index) * weight), std::sqrt((ra + rca).getValue(index) * weight)};
    };
    return {radius(6, A), radius(4, Z), radius(5, N)};
}

std::array<KineticEnergy, 7> compute_kinenergy(NucleusIso& nuc, const options::Settings& s, const Norms& norms) {
    const int A = nuc.getA(), Z = nuc.getZ(), N = A - Z;
    kinenergy_iso_ob kin(&nuc, norms.total, s);
    lca::RelativeSelection kp = {-1, -1, -1, -1};
    const IsoMatrixElement mf = kin.sum_me_coefs(kp), co = kin.sum_me_corr(kp); // channel normalised (hbar^2/2m, summed over all A nucleons)
    const double hb2m = 20.7498; // hbar^2/2m [MeV fm^2], the value used throughout the code
    // all_p / all_n are per proton / per neutron, the others per nucleon
    const double per[7] = {double(A), double(A), double(A), double(A), double(Z), double(N), double(A)};
    std::array<KineticEnergy, 7> rows;
    for (int i = 0; i < 7; i++) {
        if (per[i] <= 0) continue; // no such nucleons: stays nan
        rows[i].ipm = (mf * norms.total).getValue(i) * hb2m / per[i];
        rows[i].mf = mf.getValue(i) * hb2m / per[i];
        rows[i].corr = co.getValue(i) * hb2m / per[i];
        rows[i].lca = rows[i].mf + rows[i].corr;
    }
    return rows;
}

void write_radius(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir) {
    const int A = spec.A, Z = spec.Z, N = A - Z;
    const IsoMatrixElement &norm_mf = norms.mf, &norm_corr = norms.corr, &norm = norms.total;
    const Radii radii = compute_radii(nuc, s, norms);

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
         << "rms_all\t" << radii.all.ipm << "\t" << radii.all.lca << "\n"
         << "rms_p\t" << radii.p.ipm << "\t" << radii.p.lca << "\n"
         << "rms_n\t" << radii.n.ipm << "\t" << radii.n.lca << "\n";
    lca::logger::info() << "norm " << norm.norm(A, Z) << "  r_IPM " << radii.all.ipm << "  r_LCA3 " << radii.all.lca << " fm  (p " << radii.p.lca << ", n " << radii.n.lca << ")" << std::endl;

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
    const std::string& name = spec.name;
    // Rows: the four pair channels (contributions to the kinetic energy per nucleon of the whole nucleus, they add up to `all`) and the
    // proton / neutron / all-nucleon sums. Every isospin channel is divided by its own norm (the LCA3 definition of rms_calc),
    // IPM = mean field with the unit norm.
    const std::array<KineticEnergy, 7> rows = compute_kinenergy(nuc, run, norms);
    const std::vector<std::string>& channels = layout::channels();
    std::ostringstream body;
    body << std::setprecision(8);
    body << "# columns: channel  T_IPM  T_LCA  T_mf  T_corr   [MeV]\n"
         << "#   pp nn np_p np_n: contribution of the pair channel to the kinetic energy per nucleon of the nucleus (they add up to `all`)\n"
         << "#   all_p / all_n / all: kinetic energy per proton / per neutron / per nucleon\n"
         << "#   T_IPM mean field with unit norm; T_LCA = T_mf + T_corr, each channel normalised with its own norm (T_mf: mean field part, T_corr: correlated part)\n";
    for (size_t i = 0; i < rows.size(); i++) {
        const KineticEnergy& r = rows[i];
        if (std::isnan(r.lca)) body << channels[i] << "\tnan\tnan\tnan\tnan\n";
        else body << channels[i] << "\t" << r.ipm << "\t" << r.lca << "\t" << r.mf << "\t" << r.corr << "\n";
        lca::logger::info() << std::setw(6) << channels[i] << "  IPM " << r.ipm << "  LCA " << r.lca << "  (mean field " << r.mf << ", correlated " << r.corr << ") MeV" << std::endl;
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

void write_obmd(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, const lca::StateSelection& selection) {
    density_iso_ob3 dob3(&nuc, norms.total, s); // nucleus, norm, settings
    if (s.layout == options::Layout::Tree) dob3.select(selection);
    if (selection.any()) provenance::set("selection", selection.describe().substr(1));
    record_grid("momentum grid", "fm^-1", s.grid.k());
    provenance::set("integrals", "Gauss-Legendre over the Fourier variable and the relative and c.m. momentum (lca::OneBodyDensity)");
    double mf, corr;
    if (s.layout == options::Layout::Tree) dob3.write_files(layout::tree_files("obmd", outputdir, spec.name, s, selection), mf, corr);
    else dob3.write(outputdir, spec.name, mf, corr, selection.nA, selection.lA, selection.nB, selection.lB); // the old names have only n and l
    provenance::write_json(layout::json_stem("obmd", outputdir, spec.name, s, selection));
    lca::logger::info() << "[obmd] momentum distributions of " << spec.name << " written to " << outputdir << std::endl;
}

void write_obwd(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, const lca::StateSelection& selection) {
    record_grid("momentum grid", "fm^-1", s.grid.k());
    record_grid("radius grid", "fm", s.grid.r(spec.A));
    wigner_iso_ob3 dob3(&nuc, norms.total, s); // nucleus, norm, settings
    if (s.layout == options::Layout::Tree) dob3.select(selection);
    if (selection.any()) provenance::set("selection", selection.describe().substr(1));
    double mf, corr;
    if (s.layout == options::Layout::Tree) dob3.write_files(layout::tree_files("obwd", outputdir, spec.name, s, selection), mf, corr);
    else dob3.write(outputdir, spec.name, mf, corr, selection.nA, selection.lA, selection.nB, selection.lB); // the old names have only n and l
    provenance::write_json(layout::json_stem("obwd", outputdir, spec.name, s, selection));
    lca::logger::info() << "[obwd] Wigner distributions of " << spec.name << " written to " << outputdir << " ("
                        << (s.layout == options::Layout::Tree ? "tree layout: " + outputdir + "/" + spec.name + "/" + s.tag() : std::string("wigner_iso_ob2*")) << ")" << std::endl;
}

void PairCalculation::select(int type) {
    out.type = lca::PairDensity::Type(lca::PairDensity::PP + type);
    if (out.normalised)
        out.norm = norms.relative(type);
    else
        out.notes = norm_notes(norms, type, out.selection.any() ? &integrals : nullptr);
}

namespace {
/** @brief The parts of a PairCalculation that both distributions have: norms and columns. @param nuc the nucleus @param run what is calculated @return them */
PairCalculation start_pairs(const NucleusIso& nuc, const PairRun& run) {
    const NucleusSpec spec{nuc.getA(), nuc.getZ(), ""};
    PairCalculation c;
    c.norms = pair_norms(spec, run.settings);
    // with a selection there is less than all pairs; it is divided by the norm of all of them
    c.integrals = run.sel.any() ? selected_integrals(spec, run.settings, run.sel) : c.norms;
    c.three_body = run.three_body;
    c.out.normalised = run.normalised;
    c.out.two_body = run.two_body;
    c.out.triplets = run.triplets && run.three_body;
    c.out.selection = run.sel;
    return c;
}
} // namespace

PairCalculation compute_tbmd_td(const NucleusIso& nuc, const PairRun& run, const std::vector<double>& k, const std::vector<double>& P) {
    PairCalculation c = start_pairs(nuc, run);
    c.out.Kmax = run.Kmax;
    c.out.angles = run.angles;
    c.out.terms = run.terms;
    const int largest = lca::PairDensity::largest_multipole(nuc, run.settings.corr.tensor);
    if (c.out.Kmax > largest) {
        lca::logger::info() << "[tbmd_td] the multipoles K > " << largest << " of the mean field and the two-body part vanish" << std::endl;
        if (!run.three_body)
            c.out.Kmax = largest;
    }
    c.density = std::make_unique<lca::PairDensity>(nuc, run.settings, k, P, std::max(c.out.Kmax, c.out.angles.empty() ? 0 : largest), run.sel);
    if (run.terms)
        c.terms = std::make_unique<lca::PairTerms>(nuc, run.settings, k, P, run.sel);
    if (run.three_body) {
        const lca::SpectatorDensity spectator(nuc, run.settings, k.back() + 0.5 * P.back(), run.sel, run.terms);
        c.three = std::make_unique<lca::SpectatorGrid>(spectator, k, P, c.out.Kmax, c.out.angles, run.terms);
    }
    return c;
}

PairCalculation compute_tbmd_rel(const NucleusIso& nuc, const PairRun& run, const std::vector<double>& k) {
    PairCalculation c = start_pairs(nuc, run);
    c.relative = std::make_unique<lca::RelativeDensity>(nuc, run.settings, k, run.three_body, run.sel, run.terms);
    return c;
}

} // namespace driver
