#include "driver_steps.h"
#include "spectral_function.h"
#include "density_at_rest.h"
#include "density_iso_ob3.h"
#include "form_factors.h"
#include "hole_strength.h"
#include "integration_params.h"
#include "kinenergy_iso_ob.h"
#include "lca_error.h"
#include "log.h"
#include "norm_iso_ob.h"
#include "oscillator_reference.h"
#include "output_layout.h"
#include "provenance.h"
#include "pair_waves.h"
#include "pairs_at_rest.h"
#include "parts_at_rest.h"
#include "paths.h"
#include "rms_iso_ob.h"
#include "shell.h"
#include "sphbessel.h"
#include "wigner_iso_ob3.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <map>
#include <utility>
#include <sstream>
#include <tuple>

namespace driver {

namespace {
/** @brief Record a grid in the provenance. @param key name of the entry @param unit unit of the values @param values the grid, at least two points */
void record_grid(const std::string& key, const std::string& unit, const std::vector<double>& values) {
    std::ostringstream s;
    s << values.size() << " points from 0 to " << values.back() << " " << unit << ", step " << values[1];
    provenance::set(key, s.str());
}
}

Norms compute_norms(NucleusIso& nuc, const options::Settings& settings) {
    options::Settings s = settings;
    s.cm = false; // no effect on the norm, but not every mean field has it
    norm_iso_ob no(&nuc, pair_weights(nuc.getA(), nuc.getZ()), s);
    lca::RelativeSelection nob = {-1, -1, -1, -1};
    Norms n;
    n.mf = no.sum_me_coefs(nob);
    n.corr = no.sum_me_corr(nob);
    n.total = n.mf + n.corr;
    return n;
}

namespace {
/**
 * @brief What the motion of the centre of mass adds to <r^2> (sign = -1) or <p^2> (sign = +1) of a nucleon.
 * @param nuc the nucleus
 * @param s settings
 * @param sign see MeanField::centre_of_mass()
 * @return [fm^2] or [fm^-2]; 0 without the option cm
 */
lca::MeanField::Centre centre_of_mass(const NucleusIso& nuc, const options::Settings& s, int sign) {
    const lca::MeanField& field = nuc.mean_field();
    if (!s.cm) return {0., 0., 0.};
    const double nu = field.oscillator() ? s.nu(nuc.getA()) : field.nu();
    lca::MeanField::Centre c = field.centre_of_mass(nuc.getA(), nuc.getZ(), sign);
    const double unit = sign < 0 ? 1. / nu : nu;
    return {c.all * unit, c.p * unit, c.n * unit};
}

/** @brief The settings for operators whose value is corrected afterwards. @param s settings @return without cm */
options::Settings moving(options::Settings s) {
    s.cm = false;
    return s;
}

/** @brief Write into the provenance how the motion of the centre of mass was removed for functions that are not those of the oscillator. @param s settings @param how the method */
void record_centre(const options::Settings& s, const std::string& how) {
    if (s.cm && s.mean_field != options::MeanField::Oscillator) provenance::set("centre of mass", "motion of the nucleus removed " + how);
}
const std::string MOMENTS = "with the second moments of the centre of mass in the mean field";
const std::string PARTS = "approximately, strengths of the shells and correlated parts from the oscillator with the same radius, sum as obmd";
const std::string DENSITY = "exactly from the mean field, approximately from the correlated part (oscillator with the same radius)";
const std::string SELECTED = "approximately, correction of the oscillator with the same radius";
const std::string SHELLS = "approximately, numbers of pairs and corrections from the oscillator with the same radius, sum as obmd";
} // namespace

Radii compute_radii(NucleusIso& nuc, const options::Settings& s, const Norms& norms) {
    const int A = nuc.getA(), Z = nuc.getZ(), N = A - Z;
    const IsoMatrixElement& norm = norms.total;
    rms_iso_ob rms(&nuc, norm, moving(s));
    lca::RelativeSelection rp = {-1, -1, -1, -1};
    const IsoMatrixElement ra = rms.sum_me_coefs(rp), rca = rms.sum_me_corr(rp);
    const lca::MeanField::Centre centre = centre_of_mass(nuc, s, -1);
    // nucleons: number of nucleons of the species, A for all; index: see IsoMatrixElement::getValue
    auto radius = [&](int index, int nucleons, double centre) {
        if (nucleons == 0) return Radii::Species{NAN, NAN};
        const double weight = double(A) / nucleons;
        return Radii::Species{std::sqrt((ra * norm).getValue(index) * weight - centre), std::sqrt((ra + rca).getValue(index) * weight - centre)};
    };
    return {radius(6, A, centre.all), radius(4, Z, centre.p), radius(5, N, centre.n)};
}

std::array<KineticEnergy, 7> compute_kinenergy(NucleusIso& nuc, const options::Settings& s, const Norms& norms) {
    const int A = nuc.getA(), Z = nuc.getZ(), N = A - Z;
    kinenergy_iso_ob kin(&nuc, norms.total, moving(s));
    lca::RelativeSelection kp = {-1, -1, -1, -1};
    const IsoMatrixElement mf = kin.sum_me_coefs(kp), co = kin.sum_me_corr(kp); // channel normalised (hbar^2/2m, summed over all A nucleons)
    const double hb2m = 20.7498; // hbar^2/2m [MeV fm^2], the value used throughout the code
    // all_p / all_n are per proton / per neutron, the others per nucleon
    const double per[7] = {double(A), double(A), double(A), double(A), double(Z), double(N), double(A)};
    const lca::MeanField::Centre centre = centre_of_mass(nuc, s, 1);
    // <p^2> of the centre of mass for the nucleons of every channel, divided over the two parts as the norm
    const IsoMatrixElement motion = IsoMatrixElement(Z * (Z - 1.) * centre.p, N * (N - 1.) * centre.n, double(N) * Z * centre.p, double(N) * Z * centre.n) * (hb2m / (A - 1));
    std::array<KineticEnergy, 7> rows;
    for (int i = 0; i < 7; i++) {
        if (per[i] <= 0) continue; // no such nucleons: stays nan
        rows[i].ipm = (mf * norms.total).getValue(i) * hb2m / per[i];
        rows[i].mf = mf.getValue(i) * hb2m / per[i];
        rows[i].corr = co.getValue(i) * hb2m / per[i];
        if (s.cm) {
            rows[i].ipm -= motion.getValue(i) / per[i];
            rows[i].mf -= (motion * norms.mf / norms.total).getValue(i) / per[i];
            rows[i].corr -= (motion * norms.corr / norms.total).getValue(i) / per[i];
        }
        rows[i].lca = rows[i].mf + rows[i].corr;
    }
    return rows;
}

void write_radius(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir) {
    const int A = spec.A, Z = spec.Z, N = A - Z;
    const IsoMatrixElement &norm_mf = norms.mf, &norm_corr = norms.corr, &norm = norms.total;
    const Radii radii = compute_radii(nuc, s, norms);
    record_centre(s, MOMENTS);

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
    record_centre(run, MOMENTS);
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
    record_centre(s, selection.any() ? SELECTED : DENSITY);
    record_grid("momentum grid", "fm^-1", s.grid.k());
    provenance::set("integrals", "Gauss-Legendre over the Fourier variable and the relative momentum, c.m. motion from its values at a few nodes (lca::OneBodyDensity)");
    double mf, corr;
    if (s.layout == options::Layout::Tree) dob3.write_files(layout::tree_files("obmd", outputdir, spec.name, s, selection), mf, corr);
    else dob3.write(outputdir, spec.name, mf, corr, selection.nA, selection.lA, selection.nB, selection.lB); // the old names have only n and l
    provenance::write_json(layout::json_stem("obmd", outputdir, spec.name, s, selection));
    lca::logger::info() << "[obmd] momentum distributions of " << spec.name << " written to " << outputdir << std::endl;
}

namespace {
typedef lca::ShellPart::Terms Terms;

/** @brief sum += factor*x for the mean field and the correlated terms, with a factor for each. */
void add(Terms& sum, const Terms& x, double mean_field, double correlated) {
    sum.mf += mean_field * x.mf;
    for (int t = 0; t < lca::ShellPart::TERMS; t++)
        sum.terms[t] += correlated * x.terms[t];
}

/** @brief Divides the parts of a split by pairs of shells by the norms of their channels. @param parts the parts @param norms the norms @param A mass number */
void normalise(std::vector<lca::ShellPart>& parts, const IsoMatrixElement& norms, int A) {
    for (lca::ShellPart& part : parts) {
        const double norm = norms.getValue(part.channel);
        for (Terms& x : part.n) x.scale(1. / norm / (A - 1), 1. / norm);
        part.norm.scale(1. / norm / (A - 1), 1. / norm);
        part.high.scale(1. / norm / (A - 1), 1. / norm);
    }
}

/**
 * @brief The split by pairs of shells without the motion of the centre of mass for a mean field that is not an oscillator: lca::PartsAtRest for every pair of shells.
 * @param nuc the nucleus @param s settings @param norms its norms @param k [fm^-1] momenta @param cut [fm^-1] lower limit of the integrals `high`
 * @return the parts, normalised. The numbers of pairs are those of the oscillator
 */
std::vector<lca::ShellPart> pairs_of_shells_at_rest(const NucleusIso& nuc, const options::Settings& s, const Norms& norms, const std::vector<double>& k, double cut) {
    typedef lca::PartsAtRest::Part Part;
    const int COLUMNS = 1 + lca::ShellPart::TERMS;
    const int A = nuc.getA(), Z = nuc.getZ();
    const lca::OscillatorReference reference(nuc, s);
    const lca::Nodes below = lca::gauss_legendre(60, 0., cut);
    std::vector<double> wanted = k;
    wanted.insert(wanted.end(), below.x.begin(), below.x.end());
    const lca::PartsAtRest at_rest(nuc, reference, wanted, lca::Space::Momentum);
    const std::vector<double>& points = at_rest.points();
    const std::vector<lca::ShellPair> shells = lca::shell_pairs(A, Z);
    const double nu = reference.settings.nu(A);
    // the nucleus and the oscillator with the motion and without it
    std::vector<lca::ShellPart> x[3] = {lca::ShellPairDensity(nuc, moving(s), points, cut).parts(),
                                        lca::ShellPairDensity(shells, paths::cache_dir(), reference.settings, nu, points, cut).parts(),
                                        lca::ShellPairDensity(shells, paths::cache_dir(), reference.settings, nu, points, cut, {}, 1., A).parts()};
    const IsoMatrixElement reference_norms = compute_norms(*reference.nucleus, reference.settings).total;
    for (int i = 0; i < 3; i++) {
        normalise(x[i], i == 0 ? norms.total : reference_norms, A);
        std::sort(x[i].begin(), x[i].end(), [](const lca::ShellPart& a, const lca::ShellPart& b) { return std::tie(a.channel, a.i1, a.i2) < std::tie(b.channel, b.i1, b.i2); });
    }
    const auto entry = [](Terms& t, int column) -> double& { return column == 0 ? t.mf : t.terms[column - 1]; };
    std::vector<double> whole[4][3]; // mean field of a channel
    for (int i = 0; i < 3; i++) {
        if (x[i].size() != x[0].size()) throw lca::Error("split by shells: the pairs of shells of the oscillator are different");
        for (int channel = 0; channel < 4; channel++) whole[channel][i].assign(points.size(), 0.);
        for (const lca::ShellPart& part : x[i])
            for (size_t ip = 0; ip < points.size(); ip++) whole[part.channel][i][ip] += part.n[ip].mf;
    }
    std::vector<lca::ShellPart> result = x[2]; // channels, shells and numbers of pairs
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t ipart = 0; ipart < result.size(); ipart++) {
        lca::ShellPart& part = result[ipart];
        const std::vector<double>* const mf = whole[part.channel];
        const lca::PartsAtRest::MeanFields mean_field = {lca::Species(part.channel % 2), {mf[0], at_rest.integral(mf[0])}, {mf[1], at_rest.integral(mf[1])}, {mf[2], at_rest.integral(mf[2])}};
        part.n.assign(k.size(), Terms{0., {}});
        for (int column = 0; column < COLUMNS; column++) {
            std::vector<double> values[3];
            for (int i = 0; i < 3; i++)
                for (Terms& t : x[i][ipart].n) values[i].push_back(entry(t, column));
            const Part own = {values[0], at_rest.integral(values[0])}, moving = {values[1], at_rest.integral(values[1])}, rest = {values[2], at_rest.integral(values[2])};
            const std::vector<double> n = column == 0 ? at_rest.correct_mean_field(mean_field, mean_field.own, own, moving, rest) : at_rest.correct(mean_field, own, moving, rest.values);
            for (size_t ik = 0; ik < k.size(); ik++) entry(part.n[ik], column) = n[at_rest.position(k[ik])];
            const double norm = entry(x[0][ipart].norm, column) + entry(x[2][ipart].norm, column) - entry(x[1][ipart].norm, column);
            double low = 0.;
            for (size_t i = 0; i < below.x.size(); i++) low += below.w[i] * below.x[i] * below.x[i] * n[at_rest.position(below.x[i])];
            entry(part.norm, column) = norm;
            entry(part.high, column) = norm - low;
        }
    }
    return result;
}
} // namespace

ShellSplit compute_shell_split(NucleusIso& nuc, const options::Settings& s, const Norms& norms, const std::vector<double>& k, double cut, const lca::StateSelection& selection) {
    const int A = nuc.getA(), Z = nuc.getZ(), N = A - Z;
    nuc.check(moving(s)); // own method for cm
    const bool oscillator = nuc.mean_field().oscillator();
    if (!oscillator && selection.any()) throw lca::Error("the split by pairs of shells with a selection of pair states is only there for the oscillator mean field");
    ShellSplit result;
    result.k = k;
    result.cut = cut;
    const bool approximate = lca::OscillatorReference::needed(nuc, s);
    if (approximate) result.pairs = pairs_of_shells_at_rest(nuc, s, norms, k, cut);
    else result.pairs = oscillator ? lca::ShellPairDensity(lca::shell_pairs(A, Z), paths::cache_dir(), s, s.nu(A), k, cut, selection, 1., s.cm ? A : 0).parts() : lca::ShellPairDensity(nuc, s, k, cut).parts();
    std::map<std::pair<bool, int>, ShellSplit::Single> shells; // neutrons (true) after protons
    const bool by_function = s.cm && !selection.any();         // mean field of a shell from its function relative to the centre of mass
    if (!approximate) normalise(result.pairs, norms.total, A);
    for (const lca::ShellPart& part : result.pairs) {
        const double norm = norms.total.getValue(part.channel);
        const auto to = [&](bool neutron, int shell, double mean_field, double correlated) {
            const Terms zero{0., {}};
            ShellSplit::Single& single = shells.insert({{neutron, shell}, {!neutron, shell, std::vector<Terms>(k.size(), zero), zero, zero}}).first->second;
            for (size_t i = 0; i < k.size(); i++)
                add(single.n[i], part.n[i], mean_field, correlated);
            add(single.norm, part.norm, mean_field, correlated);
            add(single.high, part.high, mean_field, correlated);
        };
        if (part.channel < 2) {
            const double mean_field = !by_function && (selection.any() || N == 0 || Z == 0) ? 0.5 : 0.; // otherwise from the np pairs
            to(part.channel == 1, part.i1, mean_field, 0.5);
            to(part.channel == 1, part.i2, mean_field, 0.5);
        } else {
            // The mean field of all protons in this shell is that of their np pairs times (Z-1)/N for the pp pairs, apart from the norms
            const bool neutron = part.channel == 3;
            const int same = neutron ? N : Z, other = neutron ? Z : N;
            const double like = selection.any() || same < 2 ? 0. : (same - 1.) / other * norm / norms.total.getValue(neutron ? 1 : 0);
            to(neutron, neutron ? part.i1 : part.i2, by_function ? 0. : 1. + like, 1.);
        }
    }
    if (by_function) {
        const lca::Occupation occupied = lca::shell_occupation(A, Z);
        const lca::MeanField& field = nuc.mean_field();
        const double nu = oscillator ? s.nu(A) : field.nu(), t = 1. - 1. / A;
        const lca::Nodes below = lca::gauss_legendre(80, 0., cut), above = lca::gauss_legendre(160, cut, options::Grid::K_LIMIT);
        std::vector<double> points = k;
        points.insert(points.end(), below.x.begin(), below.x.end());
        points.insert(points.end(), above.x.begin(), above.x.end());
        for (const bool neutron : {false, true}) {
            const int same = neutron ? N : Z, other = neutron ? Z : N;
            if (same == 0) continue;
            const std::vector<double> numbers = lca::shell_numbers_at_rest(neutron ? occupied.neutrons : occupied.protons, A);
            // the pairs with like and unlike nucleons, each divided by its own norm
            const double weight = ((same > 1 ? (same - 1.) / norms.total.getValue(neutron ? 1 : 0) : 0.) + (other > 0 ? other / norms.total.getValue(neutron ? 3 : 2) : 0.)) / (A - 1);
            // the functions of the shells at p/sqrt(t): for the oscillator those with nu t
            const lca::Species species = lca::Species(neutron);
            std::vector<std::vector<double>> n(numbers.size());
            for (size_t i = 0; i < numbers.size(); i++)
                for (double p : points) n[i].push_back(numbers[i] * weight * std::pow(t, -1.5) * std::pow(lca::momentum_function(field.expansion(species, i), Shell::shells[i].getL(), nu, p / std::sqrt(t)), 2));
            if (!oscillator) { // the sum is known exactly
                const lca::DensityAtRest exact(field, A, Z, nu, lca::Space::Momentum);
                for (size_t ip = 0; ip < points.size(); ip++) {
                    double sum = 0.;
                    for (const auto& one : n) sum += one[ip];
                    const double whole = same * weight * exact.density(species, points[ip]);
                    for (auto& one : n) one[ip] = lca::OscillatorReference::scale(one[ip], whole, sum);
                }
            }
            for (size_t i = 0; i < numbers.size(); i++) {
                ShellSplit::Single& single = shells.at({neutron, i});
                double low = 0., high = 0.;
                for (size_t ik = 0; ik < k.size(); ik++) single.n[ik].mf = n[i][ik];
                for (size_t ip = 0; ip < below.x.size(); ip++) low += below.w[ip] * below.x[ip] * below.x[ip] * n[i][k.size() + ip];
                for (size_t ip = 0; ip < above.x.size(); ip++) high += above.w[ip] * above.x[ip] * above.x[ip] * n[i][k.size() + below.x.size() + ip];
                single.norm.mf = low + high;
                single.high.mf = high;
            }
        }
    }
    for (auto& shell : shells)
        result.shells.push_back(std::move(shell.second));
    return result;
}

void write_obdens(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, const lca::StateSelection& selection) {
    density_iso_ob3 density(&nuc, norms.total, s);
    density.select(selection);
    if (selection.any()) provenance::set("selection", selection.describe().substr(1));
    record_centre(s, selection.any() ? SELECTED : DENSITY);
    record_grid("radius grid", "fm", s.grid.density_r());
    provenance::set("integrals", "Gauss-Legendre over the relative position and the Fourier variable, c.m. motion from its values at a few nodes (lca::OneBodyDensity)");
    density.write_density_files(layout::tree_files("obdens", outputdir, spec.name, s, selection));
    provenance::write_json(layout::json_stem("obdens", outputdir, spec.name, s, selection));
    lca::logger::info() << "[obdens] densities of " << spec.name << " written to " << outputdir << std::endl;
}

ChargeDensity compute_charge(NucleusIso& nuc, const options::Settings& s, const Norms& norms, const std::vector<double>& r) {
    typedef lca::ObDistribution D;
    // Fourier transform of the densities, times the form factors, and back
    const lca::Nodes x = lca::gauss_legendre(240, 0., options::Grid::R_LIMIT), q = lca::gauss_legendre(240, 0., 15.);
    density_iso_ob3 density(&nuc, norms.total, s);
    const D rho = density.compute_density(x.x);
    ChargeDensity result;
    result.r = r;
    for (int c = 0; c < D::COLUMNS; c++) {
        std::vector<double> F(q.x.size(), 0.);
        for (size_t iq = 0; iq < q.x.size(); iq++) {
            const double proton = lca::charge_form_factor(true, q.x[iq]), neutron = lca::charge_form_factor(false, q.x[iq]);
            for (size_t i = 0; i < x.x.size(); i++)
                F[iq] += x.w[i] * x.x[i] * x.x[i] * lca::sph_bessel_jl(0, q.x[iq] * x.x[i]) * (proton * rho.values[4][c][i] + neutron * rho.values[5][c][i]);
        }
        result.values[c].assign(r.size(), 0.);
        for (size_t ir = 0; ir < r.size(); ir++)
            for (size_t iq = 0; iq < q.x.size(); iq++)
                result.values[c][ir] += 2. / M_PI * q.w[iq] * q.x[iq] * q.x[iq] * lca::sph_bessel_jl(0, q.x[iq] * r[ir]) * F[iq];
    }
    const Radii radii = compute_radii(nuc, s, norms);
    const double nucleons = lca::charge_radius_squared(true) + double(nuc.getN()) / nuc.getZ() * lca::charge_radius_squared(false);
    result.ipm = std::sqrt(radii.p.ipm * radii.p.ipm + nucleons);
    result.lca = std::sqrt(radii.p.lca * radii.p.lca + nucleons);
    return result;
}

void write_charge(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir) {
    if (spec.Z == 0) throw lca::Error("there is no charge density without protons");
    const std::vector<double> r = s.grid.density_r();
    const ChargeDensity charge = compute_charge(nuc, s, norms, r);
    record_centre(s, DENSITY);
    const std::string file = layout::run_dir(outputdir, spec.name, s) + "/obdens.charge.dat";
    std::ofstream out;
    lca::open_out(out, file);
    out << provenance::header() << std::setprecision(6)
        << "# A = " << spec.A << "  Z = " << spec.Z << "\n"
        << "# norm = ";
    for (int i = 0; i < 4; i++) out << norms.total.getValue(i) << " ";
    out << norms.total.norm_p(spec.A, spec.Z) << " " << norms.total.norm_n(spec.A, spec.Z) << " " << norms.total.norm(spec.A, spec.Z) << "\n"
        << "# charge density: densities of the protons and neutrons (obdens.all_p.dat, obdens.all_n.dat) folded with the charge distributions of the nucleons\n"
        << "# (form factors of Kelly, Phys. Rev. C 70, 068202, and the Darwin-Foldy factor; without spin-orbit and meson-exchange currents)\n"
        << "# rms charge radius [fm]: IPM " << charge.ipm << "  LCA " << charge.lca << "\n"
        << "# the integral of r^2 rho(r) dr is Z: divide by 4 pi for the charge in units of e per fm^3\n"
        << "# r[fm] mf corr total central tensor spin/iso ce/te ce/si te/si\n"
        << std::scientific;
    const int digits = options::grid_precision(r);
    for (size_t i = 0; i < r.size(); i++) {
        out << std::setprecision(digits) << r[i] << std::setprecision(3);
        for (const std::vector<double>& column : charge.values) out << "   " << std::setw(10) << column[i];
        out << "\n";
    }
    lca::close_out(out, file);
    lca::logger::info() << "[obdens] charge density written to " << file << ", rms charge radius IPM " << charge.ipm << "  LCA " << charge.lca << " fm" << std::endl;
}

void write_spectral(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, const SpectralOptions& options) {
    const lca::HoleEnergies energies = lca::HoleEnergies::standard(spec.A, spec.Z, s.nu(spec.A), options.energies);
    const std::vector<double> p = s.grid.k();
    record_centre(s, PARTS);
    record_grid("momentum grid", "fm^-1", p);
    provenance::set("energies", options.energies.empty() ? "defaults" : options.energies);
    const lca::SpectralFunction spectral(nuc, s, norms.total, energies, p, options.Estep, int(std::lround(options.Emax / options.Estep)));
    const size_t nE = spectral.E().size();
    for (int t = 0; t < 2; t++) {
        if ((t == 0 ? spec.Z : spec.A - spec.Z) == 0) continue;
        const lca::SpectralFunction::Species& x = spectral.species(t);
        const std::string file = layout::run_dir(outputdir, spec.name, s) + (t == 0 ? "/spectral.p.dat" : "/spectral.n.dat");
        double lost = 0.;
        for (size_t ip = 0; ip < p.size(); ip++) lost = std::max(lost, 1. - spectral.integral(t, ip) / x.n[ip]);
        std::ofstream out;
        lca::open_out(out, file);
        out << provenance::header() << "# A = " << spec.A << "  Z = " << spec.Z << "\n"
            << "# spectral function of the " << (t == 0 ? "protons" : "neutrons") << " P(p,E) [fm^3/MeV], averages over bins of E; int p^2 dp dE P is their number\n"
            << "# E: removal energy, separation energy plus excitation energy of the A-1 system (its recoil is not included), centre of the bin\n"
            << "# 1h, 2h: one hole and two holes; 1h[shell]: by the shell of the hole; 2h[" << (t == 0 ? "p" : "n") << "], 2h[" << (t == 0 ? "n" : "p") << "]: by the species of the second nucleon\n"
            << "# the integral over E is the momentum distribution (obmd); above the last bin: at most " << std::setprecision(3) << 100. * lost << "% of it, at the largest p\n"
            << "# energies of the holes [MeV], in the format of the option energies= :\n"
            << energies.table("#   ") << "# p[fm^-1] E[MeV] total 1h 2h";
        for (size_t i = 0; i < x.one.size(); i++) out << " 1h[" << Shell::shells[i].name() << "]";
        out << " 2h[" << (t == 0 ? "p" : "n") << "] 2h[" << (t == 0 ? "n" : "p") << "]\n";
        const int digits = options::grid_precision(p);
        for (size_t ip = 0; ip < p.size(); ip++)
            for (size_t i = 0; i < nE; i++) {
                const double one = x.one_hole(ip, i, nE), two = x.two_holes(ip, i, nE);
                out << std::defaultfloat << std::setprecision(digits) << p[ip] << " " << std::setprecision(8) << spectral.E()[i] << std::scientific << std::setprecision(4) << " " << one + two << " " << one << " " << two;
                for (const std::vector<double>& shell : x.one) out << " " << shell[ip * nE + i];
                out << " " << x.two[0][ip * nE + i] << " " << x.two[1][ip * nE + i] << "\n";
            }
        lca::close_out(out, file);
        lca::logger::info() << "[spectral] written to " << file << std::endl;
    }
    provenance::write_json(layout::run_dir(outputdir, spec.name, s) + "/spectral");
    if (!options.pke) return;
    const double hbarc = 197.327, dp = 10.; // [MeV fm], [MeV]
    std::vector<double> centres;
    for (int i = 0; i == 0 || i * dp < p.back() * hbarc - 1e-9; i++) centres.push_back((i + 0.5) * dp / hbarc);
    const lca::SpectralFunction table(nuc, s, norms.total, energies, centres, options.Estep, int(nE));
    for (int t = 0; t < 2; t++) {
        if ((t == 0 ? spec.Z : spec.A - spec.Z) == 0) continue;
        const std::string file = layout::run_dir(outputdir, spec.name, s) + (t == 0 ? "/spectral_pke.p.dat" : "/spectral_pke.n.dat");
        std::ofstream out;
        lca::open_out(out, file);
        out << nE << " " << centres.size() << "\n0 0\n" << options.Emax << " " << centres.size() * dp << "\n";
        for (size_t ip = 0; ip < centres.size(); ip++) {
            out << std::defaultfloat << std::setprecision(8) << (ip + 0.5) * dp << "\n";
            for (size_t i = 0; i < nE; i++) {
                const double P = table.species(t).one_hole(ip, i, nE) + table.species(t).two_holes(ip, i, nE);
                out << std::defaultfloat << std::setprecision(8) << table.E()[i] << " " << std::scientific << std::setprecision(4) << P / (4. * M_PI * hbarc * hbarc * hbarc) << (i % 4 == 3 || i + 1 == nE ? "\n" : "  ");
            }
        }
        lca::close_out(out, file);
        lca::logger::info() << "[spectral] written to " << file << std::endl;
    }
}

void write_obmd_shells(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, bool pair_columns, const lca::StateSelection& selection) {
    const double cut = 2.;
    const ShellSplit split = compute_shell_split(nuc, s, norms, s.grid.k(), cut, selection);
    if (selection.any())
        provenance::set("selection", selection.describe().substr(1));
    record_centre(s, SHELLS);
    record_grid("momentum grid", "fm^-1", s.grid.k());
    const std::string stem = layout::json_stem("obmd_shells", outputdir, spec.name, s, selection);
    const char* const terms = "central tensor spin/iso ce/te ce/si te/si";
    const auto name = [](const lca::ShellPart& part, bool first) { // with the species
        const bool proton = part.channel == 0 || (part.channel > 1 && !first);
        return (proton ? "p" : "n") + Shell::shells[first ? part.i1 : part.i2].name();
    };

    // table: one row per pair of shells, np with the proton and the neutron together
    struct Row {
        std::string type, first, second;
        double pairs;
        Terms norm, high;
    };
    std::vector<Row> rows;
    std::map<std::pair<int, int>, size_t> np;
    double high = 0., all = 0.;
    for (const lca::ShellPart& part : split.pairs) {
        if (part.channel == 3) {
            Row& row = rows[np.at({part.i1, part.i2})];
            add(row.norm, part.norm, 1., 1.);
            add(row.high, part.high, 1., 1.);
        } else {
            if (part.channel == 2)
                np[{part.i1, part.i2}] = rows.size();
            rows.push_back({part.channel == 0 ? "pp" : part.channel == 1 ? "nn"
                                                                         : "np",
                            name(part, true), name(part, false), part.pairs, part.norm, part.high});
        }
        high += part.high.mf + part.high.corr();
        all += part.norm.mf + part.norm.corr();
    }
    // float: np pairs with interchanged shells are equal up to rounding errors, they stay in the order of the shells
    std::stable_sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) { return float(a.high.mf + a.high.corr()) > float(b.high.mf + b.high.corr()); });
    std::ofstream out;
    lca::open_out(out, stem + ".dat");
    out << provenance::header()
        << "# One-body momentum distribution by pair of shells (of the two nucleons before the correlation operator), n counts from 0, every channel divided by its own norm.\n"
        << (s.cm ? "# Relative to the centre of mass of the nucleus: a pair of shells is the state of the pair without the motion of the nucleus that is closest to the two shells (lca::PairsAtRest).\n" : "")
        << (s.cm && s.mean_field != options::MeanField::Oscillator ? "# This division is an approximation: numbers of pairs of the oscillator with the same radius, corrections of lca::PartsAtRest.\n" : "")
        << "# pairs: number of pairs; mf, corr: integral of k^2 n(k) over all k, the parts of the mean field and of the correlations (together they add up to the number of nucleons);\n"
        << "# high: the same integral for k > " << cut << " fm^-1, mf + corr; share: its part of all pairs of shells [%], the rows are in this order; sum: of the shares up to this row [%];\n"
        << "# " << terms << ": the correlated part of high per correlation function\n"
        << "# sum of all rows: " << std::setprecision(8) << all << " (mf + corr), " << high << " (high)\n"
        << "# type shell1 shell2 pairs mf corr high share sum " << terms << "\n";
    double sum = 0.;
    for (const Row& row : rows) {
        const double h = row.high.mf + row.high.corr();
        sum += h;
        out << row.type << "  " << std::left << std::setw(7) << row.first << " " << std::setw(7) << row.second << std::right << std::fixed << std::setprecision(3) << std::setw(9) << row.pairs
            << std::scientific << std::setprecision(4) << " " << std::setw(12) << row.norm.mf << " " << std::setw(12) << row.norm.corr() << " " << std::setw(12) << h
            << std::fixed << std::setprecision(3) << std::setw(9) << 100. * h / high << std::setw(9) << 100. * sum / high << std::scientific << std::setprecision(4);
        for (double t : row.high.terms)
            out << " " << std::setw(12) << t;
        out << "\n";
    }
    lca::close_out(out, stem + ".dat");

    // files with columns: momentum, then mean field and correlated part of every entry
    const std::vector<std::string> files = layout::tree_files("obmd_shells", outputdir, spec.name, s, selection);
    const int digits = options::grid_precision(split.k);
    typedef std::pair<std::string, const std::vector<Terms>*> Column;
    const auto write_columns = [&](const std::string& file, const std::string& what, const std::vector<Column>& columns) {
        std::ofstream f;
        lca::open_out(f, file);
        f << provenance::header() << "# " << what << "\n# k [fm^-1], then the mean field mf and the correlated part corr of n(k) [fm^3]; n counts from 0\n# k";
        for (const Column& c : columns)
            f << " mf[" << c.first << "] corr[" << c.first << "]";
        f << "\n"
          << std::scientific;
        for (size_t i = 0; i < split.k.size(); i++) {
            f << std::setprecision(digits) << split.k[i] << std::setprecision(4);
            for (const Column& c : columns)
                f << " " << (*c.second)[i].mf << " " << (*c.second)[i].corr();
            f << "\n";
        }
        lca::close_out(f, file);
    };
    for (bool proton : {true, false}) {
        std::vector<Column> columns;
        for (const ShellSplit::Single& single : split.shells)
            if (single.proton == proton)
                columns.push_back({(proton ? "p" : "n") + Shell::shells[single.shell].name(), &single.n});
        const std::string who = proton ? "protons" : "neutrons";
        write_columns(files[proton ? 4 : 5], "Momentum distribution of the " + who + " by shell (before the correlation operator); the columns add up to obmd." + layout::channels()[proton ? 4 : 5] + (selection.any() ? ". pp and nn pairs: half for each of the two shells" : ". Correlated part of pp and nn pairs: half for each of the two shells"), columns);
    }
    for (int channel = 0; pair_columns && channel < 4; channel++) {
        std::vector<Column> columns;
        for (const lca::ShellPart& part : split.pairs)
            if (part.channel == channel)
                columns.push_back({name(part, true) + "-" + name(part, false), &part.n});
        write_columns(files[channel], "Momentum distribution of the channel " + layout::channels()[channel] + " by pair of shells (before the correlation operator); the columns add up to obmd." + layout::channels()[channel], columns);
    }
    provenance::write_json(stem);
    lca::logger::info() << "[obmd] " << rows.size() << " pairs of shells written to " << stem << ".dat" << std::endl;
    for (size_t i = 0; i < std::min<size_t>(5, rows.size()); i++)
        lca::logger::info() << "       " << rows[i].type << " " << rows[i].first << " " << rows[i].second << "  " << std::setprecision(3) << 100. * (rows[i].high.mf + rows[i].high.corr()) / high << "% of k > " << cut << " fm^-1" << std::endl;
}

void write_obwd(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, const lca::StateSelection& selection) {
    record_grid("momentum grid", "fm^-1", s.grid.k());
    record_grid("radius grid", "fm", s.grid.r(spec.A));
    record_centre(s, selection.any() ? SELECTED : DENSITY);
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
        out.notes = norm_notes(norms, type, out.selection.any() || out.measured.any() ? &integrals : nullptr);
}

lca::PairTable PairCalculation::table() const {
    if (relative) return lca::relative_table(*relative, three_body, out);
    lca::PairTable result = lca::pair_table(*density, three.get(), out);
    if (!moving) return result;
    // the oscillator, normalised, with all columns that are needed here
    const int type = out.type - lca::PairDensity::PP;
    const auto columns = [&](const PairCalculation& c, bool all) {
        lca::PairOutput wanted = out;
        wanted.Kmax = c.out.Kmax;
        wanted.two_body = wanted.two_body || all;
        if (all) wanted.terms = wanted.triplets = false;
        if (all) {
            wanted.separation = c.density->separation();
            wanted.angles = c.out.angles;
            wanted.odd = c.out.odd;
        }
        wanted.norm = c.norms.relative(type);
        return lca::pair_table(*c.density, c.three.get(), wanted);
    };
    const lca::PairTable h = columns(*moving, false), rest = columns(*at_rest, false), h_all = columns(all_moving ? *all_moving : *moving, true), rest_all = columns(all_at_rest ? *all_at_rest : *at_rest, true);
    const auto find = [](const lca::PairTable& t, const std::string& name) -> const std::vector<double>* {
        const auto found = std::find(t.columns.begin(), t.columns.end(), name);
        return found == t.columns.end() ? nullptr : &t.values[found - t.columns.begin()];
    };
    const double norm = norms.relative(type) / out.norm; // of the columns of the result
    const auto starts = [](const std::string& name, const std::string& start) { return name.compare(0, start.size(), start) == 0; };
    for (size_t c = 0; c < result.columns.size(); c++) {
        const std::string& name = result.columns[c];
        std::vector<double>& value = result.values[c];
        if (starts(name, "total")) { // mf, corr and 3b come before it
            std::fill(value.begin(), value.end(), 0.);
            for (const char* part : {"mf", "corr", "3b"})
                if (const std::vector<double>* x = find(result, part + name.substr(5)))
                    std::transform(value.begin(), value.end(), x->begin(), value.begin(), std::plus<double>());
            continue;
        }
        const char* positive = starts(name, "mf") ? "mf" : "total";
        const std::vector<double> *a = find(h, name), *b = find(rest, name); // a multipole can vanish for the oscillator only
        const std::vector<double>&down = *find(h_all, positive), &up = *find(rest_all, positive);
        for (size_t i = 0; i < value.size(); i++)
            value[i] = lca::OscillatorReference::correct(value[i], b ? norm * (*b)[i] : 0., a ? norm * (*a)[i] : 0., lca::OscillatorReference::ratio(up[i], down[i]));
    }
    return result;
}

void PairCalculation::record() const {
    if (out.measured.any())
        provenance::set("measured", out.measured.describe().substr(1));
}

namespace {
/** @brief The parts of a PairCalculation that both distributions have: norms and columns. @param nuc the nucleus @param run what is calculated @return them */
PairCalculation start_pairs(const NucleusIso& nuc, const PairRun& run) {
    PairCalculation c;
    c.norms = pair_norms(nuc, run.settings);
    // with a selection there is less than all pairs; it is divided by the norm of all of them
    c.integrals = run.sel.any() || run.measured.any() ? selected_integrals(nuc, run.settings, run.sel.with(run.measured)) : c.norms;
    c.three_body = run.three_body;
    c.out.normalised = run.normalised;
    c.out.two_body = run.two_body;
    c.out.triplets = run.triplets && run.three_body;
    c.out.selection = run.sel;
    c.out.measured = run.measured;
    return c;
}

/** @brief With a selection of the measured pair the integrals of the three-body part do not follow from counting spectators. @param c the calculation @param run what is calculated @param channels the integrals, null if the part is not calculated */
void set_measured_integrals(PairCalculation& c, const PairRun& run, const lca::SpectatorDensity::Channels* channels) {
    if (!run.measured.any())
        return;
    c.integrals.three_body.fill(channels ? 0. : std::nan(""));
    for (int i = 0; i < lca::SpectatorChannel::COUNT; i++) {
        c.integrals.channels[i] = channels ? (*channels)[i] : std::nan("");
        c.integrals.three_body[lca::SpectatorChannel::at(i).type()] += c.integrals.channels[i];
    }
}
} // namespace

namespace {
/** @brief n2(k, P) with a three-body part that is there already. @param nuc the nucleus @param run what is calculated @param measured the selections of the measured pair @param spectators the three-body part for each of them, empty without it @param k relative momenta @param P pair momenta @return a calculation for every selection */
std::vector<PairCalculation> grids(const NucleusIso& nuc, const PairRun& run, const std::vector<lca::MeasuredPair>& measured, const std::vector<lca::SpectatorDensity>& spectators, const std::vector<double>& k, const std::vector<double>& P) {
    const int largest = lca::PairDensity::largest_multipole(nuc, run.settings.corr.tensor, run.odd);
    if (run.Kmax > largest)
        lca::logger::info() << "[tbmd_td] the multipoles K > " << largest << " of the mean field and the two-body part vanish" << std::endl;
    std::vector<PairCalculation> result;
    for (size_t i = 0; i < measured.size(); i++) {
        PairRun one = run;
        one.measured = measured[i];
        PairCalculation c = start_pairs(nuc, one);
        c.out.Kmax = run.three_body ? run.Kmax : std::min(run.Kmax, largest);
        c.out.odd = run.odd;
        c.out.angles = run.angles;
        c.out.terms = run.terms;
        c.out.separation = run.separation;
        const lca::StateSelection both = run.sel.with(measured[i]);
        c.density = std::make_unique<lca::PairDensity>(nuc, run.settings, k, P, std::max(c.out.Kmax, c.out.angles.empty() ? 0 : largest), both, run.odd, run.terms, run.separation);
        set_measured_integrals(c, one, run.three_body ? &spectators[i].channel_norms() : nullptr);
        if (run.three_body)
            c.three = std::make_unique<lca::SpectatorGrid>(spectators[i], k, P, c.out.Kmax, c.out.angles, run.terms, run.odd);
        result.push_back(std::move(c));
    }
    return result;
}

/** @brief n2(k) with a three-body part that is there already. @param nuc the nucleus @param run what is calculated @param measured the selections of the measured pair @param spectators the three-body part for each of them, empty without it @param k relative momenta @return a calculation for every selection */
std::vector<PairCalculation> relatives(const NucleusIso& nuc, const PairRun& run, const std::vector<lca::MeasuredPair>& measured, const std::vector<lca::SpectatorDensity>& spectators, const std::vector<double>& k) {
    std::vector<PairCalculation> result;
    for (size_t i = 0; i < measured.size(); i++) {
        PairRun one = run;
        one.measured = measured[i];
        PairCalculation c = start_pairs(nuc, one);
        c.relative = std::make_unique<lca::RelativeDensity>(nuc, run.settings, k, run.three_body ? &spectators[i] : nullptr, run.sel, run.terms, measured[i]);
        set_measured_integrals(c, one, run.three_body ? &c.relative->channel_norms() : nullptr);
        result.push_back(std::move(c));
    }
    return result;
}
} // namespace

PairCalculation compute_tbmd_td(const NucleusIso& nuc, const PairRun& run, const std::vector<double>& k, const std::vector<double>& P) {
    return std::move(compute_tbmd_td(nuc, run, {run.measured}, k, P).front());
}

std::vector<PairCalculation> compute_tbmd_td(const NucleusIso& nuc, const PairRun& run, const std::vector<lca::MeasuredPair>& measured, const std::vector<double>& k, const std::vector<double>& P) {
    return compute_tbmd(nuc, run, measured, k, P, {}).grid;
}

PairCalculation compute_tbmd_rel(const NucleusIso& nuc, const PairRun& run, const std::vector<double>& k) {
    return std::move(compute_tbmd_rel(nuc, run, {run.measured}, k).front());
}

std::vector<PairCalculation> compute_tbmd_rel(const NucleusIso& nuc, const PairRun& run, const std::vector<lca::MeasuredPair>& measured, const std::vector<double>& k) {
    if (lca::OscillatorReference::needed(nuc, run.settings)) { // n2(k) is not corrected
        PairRun one = run;
        one.settings.cm = false;
        return compute_tbmd_rel(nuc, one, measured, k);
    }
    std::vector<lca::SpectatorDensity> spectators;
    lca::SpectatorDensity::Accuracy accuracy;
    accuracy.relative_only = true;
    if (run.three_body)
        spectators = lca::SpectatorDensity::calculate(nuc, run.settings, 2. * k.back(), measured, accuracy, run.sel, run.terms);
    return relatives(nuc, run, measured, spectators, k);
}

PairDistributions compute_tbmd(const NucleusIso& nuc, const PairRun& run, const std::vector<lca::MeasuredPair>& measured, const std::vector<double>& k, const std::vector<double>& P, const std::vector<double>& k_relative) {
    if (lca::OscillatorReference::needed(nuc, run.settings)) {
        const lca::OscillatorReference reference(nuc, run.settings);
        PairRun one = run;
        one.settings.cm = false;
        PairDistributions result = compute_tbmd(nuc, one, measured, k, P, k_relative);
        for (const bool cm : {false, true}) {
            one.settings = reference.with(cm);
            PairDistributions oscillator = compute_tbmd(*reference.nucleus, one, measured, k, P, {});
            for (size_t i = 0; i < measured.size(); i++)
                (cm ? result.grid[i].at_rest : result.grid[i].moving) = std::make_unique<PairCalculation>(std::move(oscillator.grid[i]));
            if (!run.sel.any() && std::none_of(measured.begin(), measured.end(), [](const lca::MeasuredPair& m) { return m.any(); })) continue;
            PairRun whole = one; // all pairs, only the K = 0 columns mf and total
            whole.sel = PairSelection();
            whole.Kmax = 0;
            whole.odd = whole.terms = whole.triplets = false;
            whole.angles.clear();
            whole.two_body = true;
            const std::shared_ptr<const PairCalculation> all = std::make_shared<PairCalculation>(std::move(compute_tbmd(*reference.nucleus, whole, {lca::MeasuredPair()}, k, P, {}).grid.front()));
            for (PairCalculation& c : result.grid) (cm ? c.all_at_rest : c.all_moving) = all;
        }
        return result;
    }
    std::vector<lca::SpectatorDensity> spectators;
    const double pmax = std::max(k.back() + 0.5 * P.back(), k_relative.empty() ? 0. : 2. * k_relative.back());
    if (run.three_body)
        spectators = lca::SpectatorDensity::calculate(nuc, run.settings, pmax, measured, lca::SpectatorDensity::Accuracy(), run.sel, run.terms);
    PairDistributions result;
    result.grid = grids(nuc, run, measured, spectators, k, P);
    if (!k_relative.empty())
        result.relative = relatives(nuc, run, measured, spectators, k_relative);
    return result;
}

void write_tbmd_rel(std::vector<PairCalculation>& calculations, const NucleusSpec& spec, const PairRun& run) {
    for (PairCalculation& calculation : calculations) {
        calculation.record();
        for (int type = 0; type < 3; type++) {
            if (run.sel.pairs != "each" && run.sel.pairs != lca::PairDensity::names()[lca::PairDensity::PP + type])
                continue;
            calculation.select(type);
            const lca::PairOutput& out = calculation.out;
            print_pair_norms("tbmd_rel", calculation.integrals, out, run.three_body);
            lca::write_relative_density(lca::relative_density_file(".", spec.name, run.settings, out, run.three_body, run.terms), *calculation.relative, run.three_body, out, run.settings, spec.A, spec.Z);
        }
    }
}

} // namespace driver
