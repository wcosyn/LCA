#include "driver.h"
#include "driver_steps.h"
#include "cliargs.h"
#include "norm_iso_ob.h"
#include "lca_error.h"
#include "log.h"
#include "nucleusall.h"
#include "nucleusnn.h"
#include "nucleusnp.h"
#include "nucleuspp.h"
#include "paths.h"
#include "projected_links.h"
#include "provenance.h"
#include "spectator_density.h"
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <map>
#include <memory>

namespace driver {

namespace {
/**
 * @brief Smallest link strength that is kept for a mean field that is not the oscillator.
 *
 * 1e-6 per nucleon: the mean-field norm of 16O is 3e-5 too small. For heavy nuclei the cut is larger to limit the number of links: 1e-5 per nucleon for A = 200,
 * where the norm is 4e-4 and the radius 2e-4 too small (relative).
 * @param A mass number @return the strength
 */
double link_cut(int A) { return 1e-6 * A * std::max(1., A / 20.); }
}

void start(int& argc, char** argv) {
    provenance::handle_version(argc, argv);
    lca::logger::init(argc, argv);
}

void begin_run(int argc, char** argv, const NucleusSpec& spec, const options::Settings& s) {
    provenance::init(argc, argv);
    paths::setup();
    record_run(spec, s);
}

NucleusSpec parse_nucleus(char** argv, int first) {
    NucleusSpec n;
    n.A = cli::parse_int(argv[first], "A", 1, 300);
    n.Z = cli::parse_int(argv[first + 1], "Z", 0, 300);
    cli::check_nucleus(n.A, n.Z);
    n.name = cli::check_name(argv[first + 2]);
    return n;
}

IsoMatrixElement pair_weights(int A, int Z, bool placeholder) {
    const int N = A - Z;
    const double d = double(A) * (A - 1);
    const double pp = Z * (Z - 1.) / d, nn = N * (N - 1.) / d, np = double(N) * Z / d;
    if (placeholder) return IsoMatrixElement(Z > 1 ? pp : 1., N > 1 ? nn : 1., np, np);
    return IsoMatrixElement(pp, nn, np, np);
}

IsoMatrixElement total_norm(NucleusIso& nuc, const options::Settings& s) {
    return compute_norms(nuc, s).total;
}

std::unique_ptr<NucleusIso> make_nucleus(const NucleusSpec& spec, const options::Settings& s) {
    if (s.mean_field == options::MeanField::Oscillator) return std::make_unique<NucleusIso>(paths::cache_dir(), paths::cache_dir(), spec.A, spec.Z);
    const int quanta = s.largest_quanta(spec.A, spec.Z);
    const lca::WoodsSaxon w = s.woods_saxon();
    const auto field = std::make_shared<const lca::MeanField>(lca::MeanField::woods_saxon(spec.A, spec.Z, s.nu(spec.A), quanta, w, s.field_name()));
    std::ostringstream parameters;
    parameters << "V " << w.V;
    if (w.V_surface != 0.) parameters << (w.V_surface > 0. ? " + " : " - ") << std::fabs(w.V_surface) << " A^(-1/3)";
    parameters << " MeV, kappa " << w.kappa << ", R " << w.radius << " A^(1/3) + " << w.offset << " fm, a " << w.a << " fm, lambda " << w.lambda << ", R_so " << w.radius_so << " A^(1/3) fm";
    provenance::set("Woods-Saxon potential", parameters.str());
    provenance::set("Woods-Saxon functions", "expanded in oscillator functions up to " + std::to_string(quanta) + " quanta");
    for (const lca::Species species : {lca::Species::Proton, lca::Species::Neutron}) {
        std::ostringstream energies;
        energies << std::fixed << std::setprecision(2);
        for (int shell = 0; shell < (int)Shell::shells.size() && !std::isnan(field->energy(species, shell)); shell++)
            energies << (shell ? ", " : "") << Shell::shells[shell].name() << " " << field->energy(species, shell);
        const std::string label = species == lca::Species::Proton ? "proton" : "neutron";
        provenance::set("Woods-Saxon energies [MeV] " + label, energies.str());
        if (!energies.str().empty()) lca::logger::info() << "[mean field] Woods-Saxon energies [MeV], " << label << "s: " << energies.str() << std::endl;
    }
    return std::make_unique<NucleusIso>(paths::cache_dir(), paths::cache_dir(), spec.A, spec.Z, field, link_cut(spec.A));
}

void record_run(const NucleusSpec& spec, const options::Settings& s) {
    provenance::set("A", spec.A);
    provenance::set("Z", spec.Z);
    provenance::set("name", spec.name);
    provenance::set_settings(s);
}

std::vector<lca::MeasuredPair> PairRun::measured_pairs() const {
    std::vector<lca::MeasuredPair> all;
    for (int S = 0; S < (each_S ? 2 : 1); S++)
        for (int T = 0; T < (each_T ? 2 : 1); T++) {
            lca::MeasuredPair m = measured;
            if (each_S) m.S = S;
            if (each_T) m.T = T;
            all.push_back(m);
        }
    return all;
}

PairRun parse_pair_run(char** argv, int first, int argc, const std::vector<std::string>& keys, PairRun run) {
    // former names of two options, still read for existing scripts
    const std::vector<std::pair<std::string, std::string>> former = {{"mS", "measured_S"}, {"mT", "measured_T"}};
    std::vector<std::string> known = keys;
    for (const auto& name : former)
        if (std::find(keys.begin(), keys.end(), name.second) != keys.end()) known.push_back(name.first);
    std::map<std::string, std::string> given = cli::parse_keyvalues(argv, first, argc, known);
    for (const auto& name : former) {
        const auto old = given.find(name.first);
        if (old == given.end()) continue;
        if (given.count(name.second)) throw cli::Error("option '" + name.second + "' given twice ('" + name.first + "' is its former name)");
        given[name.second] = old->second;
        given.erase(name.first);
    }
    cli::apply_run_options(given, run.settings, true); // cm is an option of tbmd_td only
    PairSelection& sel = run.sel;
    cli::apply_selection(given, sel);
    const std::map<std::string, double*> momenta = {{"kmax", &run.grid.kmax}, {"kstep", &run.grid.kstep}, {"Pmax", &run.grid.Pmax}, {"Pstep", &run.grid.Pstep}};
    for (const auto& option : given) {
        const std::string &key = option.first, &value = option.second;
        if (key == "pairs") {
            if (run.each_allowed && value == "all") throw cli::Error("no file for all pairs: add the files of the pp, nn and np pairs (pairs=each), in python lca.add_pairs");
            if (run.each_allowed) cli::parse_choice(value, key, {"pp", "nn", "np", "each"});
            else cli::parse_choice(value, key, {"all", "pp", "nn", "np"});
            sel.pairs = value;
        } else if (key == "measured_S") {
            run.each_S = value == "each";
            if (!run.each_S) run.measured.S = cli::parse_int(value, key, 0, 1);
        } else if (key == "measured_T") {
            run.each_T = value == "each";
            if (!run.each_T) run.measured.T = cli::parse_int(value, key, 0, 1);
        } else if (key == "normalised") {
            cli::parse_choice(value, key, {"yes", "no"});
            run.normalised = value == "yes";
        } else if (key == "relative") {
            cli::parse_choice(value, key, {"yes", "no"});
            run.relative = value == "yes";
        } else if (key == "Kmax") {
            run.Kmax = cli::parse_int(value, key, 0, 40);
        } else if (key == "odd") {
            cli::parse_choice(value, key, {"yes", "no"});
            run.odd = value == "yes";
        } else if (key == "angles") {
            std::istringstream list(value);
            for (std::string angle; std::getline(list, angle, ',');) run.angles.push_back(cli::parse_double(angle, key, 0., 180.));
            if (run.angles.empty() || run.angles.size() > 20) throw cli::Error("angles must be 1 to 20 angles in degrees, separated by commas");
            std::sort(run.angles.begin(), run.angles.end());
            run.angles.erase(std::unique(run.angles.begin(), run.angles.end()), run.angles.end());
        } else if (key == "separation") {
            run.separation = cli::parse_double(value, key, 0.1, options::Grid::R_LIMIT);
        } else if (key == "parts") {
            cli::parse_choice(value, key, {"all", "2b", "3b"});
            run.two_body = value != "3b";
            run.three_body = value != "2b";
        } else if (key == "triplets") {
            cli::parse_choice(value, key, {"yes", "no"});
            run.triplets = value == "yes";
        } else if (momenta.count(key)) {
            *momenta.at(key) = cli::parse_double(value, key, 1e-3, options::PairGrid::LIMIT);
        }
    }
    if (run.Kmax % 2 && !run.odd) throw cli::Error("Kmax must be even: the odd multipoles vanish, except for np pairs with odd=yes");
    if (run.odd && run.Kmax == 0 && run.angles.empty()) throw cli::Error("odd=yes needs Kmax= or angles=");
    if (run.odd && (sel.pairs == "pp" || sel.pairs == "nn")) throw cli::Error("odd=yes is for np pairs, the odd multipoles of pp and nn vanish");
    if (run.odd && (run.measured.T >= 0 || run.each_T)) throw cli::Error("odd=yes has no meaning for pairs with a given isospin measured_T=: they are not a neutron and a proton that can be told apart");
    if (run.separation > 0. && !run.two_body) throw cli::Error("separation= divides the mean field and the two-body part, which parts=3b leaves out");
    if (given.count("terms")) run.terms = cli::parse_choice(given.at("terms"), "terms", {"yes", "no"}) == 0;
    if (given.count("triplets") && run.triplets && !run.three_body) throw cli::Error("triplets=yes splits the three-body part, which parts=2b leaves out");
    return run;
}

/// The integrals of the four parts from the correlated norms per pair type
static PairNorms integrals(const NucleusSpec& spec, const std::array<double, 3>& pairs, const std::array<double, 3>& two_body) {
    const double Z = spec.Z, N = spec.A - spec.Z;
    PairNorms n = {};
    n.pairs = pairs;
    n.two_body = two_body;
    for (int i = 0; i < lca::SpectatorChannel::COUNT; i++) {
        const lca::SpectatorChannel c = lca::SpectatorChannel::at(i);
        const double spectators = std::max(0., (c.spectator == 0 ? Z : N) - (c.partner == c.spectator) - (c.measured == c.spectator));
        n.channels[i] = spectators * (c.partner == c.measured ? 2. : 1.) * n.two_body[c.correlated()];
        n.three_body[c.type()] += n.channels[i];
    }
    return n;
}

/// pp, nn, np from the values per channel of norm_iso_ob
static std::array<double, 3> per_type(int A, const IsoMatrixElement& value) {
    // A/2: two nucleons per pair, and the one-body operator is divided by A - 1
    return {{0.5 * A * value.getValue(0), 0.5 * A * value.getValue(1), 0.5 * A * (value.getValue(2) + value.getValue(3))}};
}

PairNorms selected_integrals(const NucleusSpec& spec, const options::Settings& s, const lca::StateSelection& selection) {
    return selected_integrals(*make_nucleus(spec, s), s, selection);
}

PairNorms selected_integrals(const NucleusIso& nuc, const options::Settings& s, const lca::StateSelection& selection) {
    const NucleusSpec spec{nuc.getA(), nuc.getZ(), ""};
    if (spec.A < 2) throw lca::Error("selected_integrals: a nucleus with one nucleon has no pairs");
    const std::unique_ptr<NucleusIso> iso = nuc.share();
    iso->set_projected_links(std::make_shared<const lca::ProjectedLinks>(iso->projected_links(), selection));
    norm_iso_ob no(iso.get(), IsoMatrixElement(1., 1., 1., 1.), s);
    std::array<double, 3> pairs = per_type(spec.A, no.sum_me_coefs({}) * (spec.A - 1.)); // the mean-field sum is divided by A - 1 once more
    if (spec.Z < 2) pairs[0] = 0.; // a placeholder
    if (spec.A - spec.Z < 2) pairs[1] = 0.;
    return integrals(spec, pairs, per_type(spec.A, no.sum_me_corr({})));
}

PairNorms pair_norms(const NucleusSpec& spec, const options::Settings& s) {
    return pair_norms(*make_nucleus(spec, s), s);
}

PairNorms pair_norms(const NucleusIso& nuc, const options::Settings& s) {
    const NucleusSpec spec{nuc.getA(), nuc.getZ(), ""};
    if (spec.A < 2) throw lca::Error("pair_norms: a nucleus with one nucleon has no pairs");
    const std::unique_ptr<NucleusIso> iso = nuc.share();
    norm_iso_ob no(iso.get(), IsoMatrixElement(1., 1., 1., 1.), s);
    const double Z = spec.Z, N = spec.A - spec.Z, A = spec.A;
    // without pp (nn) pairs the correlated channel is a placeholder (0)
    PairNorms n = integrals(spec, {{0.5 * Z * (Z - 1.), 0.5 * N * (N - 1.), N * Z}}, per_type(spec.A, no.sum_me_corr({})));
    for (int type = 0; type < 3; type++)
        for (int third = 0; third < 2; third++) {
            const double measured = type == 2 ? 1. : type == third ? 2. : 0.; // nucleons of this charge in the measured pair
            const double f = A > 2 && n.pairs[type] > 0. ? std::max(0., (third == 0 ? Z : N) - measured) / (A - 2.) : 0.;
            double sum = f * (n.pairs[type] + n.two_body[type]);
            for (int i = 0; i < lca::SpectatorChannel::COUNT; i++) {
                const lca::SpectatorChannel c = lca::SpectatorChannel::at(i);
                if (c.type() == type && c.partner == third) sum += n.channels[i];
            }
            n.fraction[type][third] = f;
            n.triplet[type][third] = f > 0. ? sum / (f * n.pairs[type]) : 1.;
        }
    return n;
}

void print_pair_norms(const std::string& driver, const PairNorms& norms, const lca::PairOutput& out, bool three_body) {
    const std::string label = "[" + driver + "] ";
    const std::vector<std::string>& names = lca::PairDensity::names();
    const int type = out.type - lca::PairDensity::PP;
    std::cout << label << names[out.type] << " pairs" << std::endl;
    if (out.normalised) std::cout << label + "divided by the norm " << out.norm << std::endl;
    std::cout << label + "normalisation mf\t" << norms.pairs[type] / out.norm << std::endl;
    std::cout << label + "normalisation 2b corr\t" << norms.two_body[type] / out.norm << std::endl;
    if (std::isnan(norms.three_body[type])) return; // a selection of the measured pair without the three-body part
    std::cout << label + "normalisation 3b corr\t" << norms.three_body[type] / out.norm << (three_body ? "" : " (not in the file)") << std::endl;
    for (int i = 0; i < lca::SpectatorChannel::COUNT && out.triplets; i++) {
        const lca::SpectatorChannel c = lca::SpectatorChannel::at(i);
        if (c.type() == type) std::cout << label + "normalisation 3b, correlated pair + spectator " << c.name() << "\t" << norms.channels[i] / out.norm << std::endl;
    }
}

std::vector<std::string> norm_notes(const PairNorms& norms, int type, const PairNorms* selected) {
    const PairNorms& in_file = selected ? *selected : norms;
    const auto text = [](double x) { std::ostringstream s; s.precision(9); s << x; return s.str(); };
    const std::string name = type == 0 ? "pp" : type == 1 ? "nn" : "np";
    std::vector<std::string> lines = {"not normalised. Integrals over k^2 dk P^2 dP (exact, not from the grid) and norms:",
                                      "integral mf = " + text(in_file.pairs[type]) + (selected ? "" : " (number of " + name + " pairs)"), "integral corr = " + text(in_file.two_body[type])};
    const bool known = !std::isnan(in_file.three_body[type]);
    if (known) lines.push_back("integral 3b = " + text(in_file.three_body[type]));
    std::array<std::string, 2> columns, triplet;
    for (int i = 0; i < lca::SpectatorChannel::COUNT; i++) {
        const lca::SpectatorChannel c = lca::SpectatorChannel::at(i);
        if (c.type() != type) continue;
        if (known) lines.push_back("integral 3b[" + c.name() + "] = " + text(in_file.channels[i]));
        columns[c.partner] += " 3b[" + c.name() + "]";
        triplet[c.partner] = c.triplet();
    }
    if (selected) lines.push_back("the integrals are those of the selection, the norms are those of all states");
    lines.push_back("pair norm = " + text(norms.relative(type)));
    for (int third = 0; third < 2; third++)
        if (norms.fraction[type][third] > 0.)
            lines.push_back("triplet " + triplet[third] + ": fraction = " + text(norms.fraction[type][third]) + ", norm = " + text(norms.triplet[type][third]) + ", columns =" + columns[third]);
    lines.push_back("a) one norm for the " + name + " pairs: divide every column by the pair norm");
    lines.push_back("b) a norm per triplet, like the channels of obmd: factor for mf and corr = sum over the triplets of fraction/norm; divide every 3b[...] column by the norm of its triplet; 3b = their sum, total = mf + corr + 3b");
    lines.push_back("both also for the multipoles and angles, and both give a total integral of " + text(norms.pairs[type]) + (selected ? " for all states together;" : ";") + " python: lca.read_pair_distribution(file).normalise(\"pair\" or \"triplet\")");
    return lines;
}

double pair_norm(const NucleusSpec& spec, const options::Settings& s) {
    const PairNorms n = pair_norms(spec, s);
    return 1. + (2. * spec.A - 3.) * (n.two_body[0] + n.two_body[1] + n.two_body[2]) / (0.5 * spec.A * (spec.A - 1.));
}

std::unique_ptr<Nucleus> make_pair_nucleus(const NucleusSpec& spec, const std::string& pairs) {
    const std::string dir = paths::cache_dir(); // only used for the Moshinsky brackets
    if (pairs == "all") return std::make_unique<Nucleusall>(dir, dir, spec.A, spec.Z);
    if (pairs == "pp") return std::make_unique<NucleusPP>(dir, dir, spec.A, spec.Z);
    if (pairs == "nn") return std::make_unique<NucleusNN>(dir, dir, spec.A, spec.Z);
    if (pairs == "np") return std::make_unique<NucleusNP>(dir, dir, spec.A, spec.Z);
    throw lca::Error("make_pair_nucleus: unknown pair type '" + pairs + "'");
}

void begin_pair_run(int argc, char** argv, const NucleusSpec& spec, const PairRun& run) {
    paths::setup();
    provenance::init(argc, argv);
    provenance::set("A", spec.A);
    provenance::set("Z", spec.Z);
    provenance::set("name", spec.name);
    provenance::set("pairs", run.sel.pairs);
    if (run.sel.any()) provenance::set("selection", run.sel.describe().substr(1));
    provenance::set("correlations", options::describe(run.settings.corr, options::name(run.settings.central)));
    provenance::set("a", run.settings.a);
    provenance::set("b", run.settings.b); // hbar omega = a A^-1/3 - b A^-2/3 [MeV]
    if (run.settings.mean_field != options::MeanField::Oscillator) provenance::set("mean field", run.settings.mean_field == options::MeanField::WoodsSaxonFit ? "Woods-Saxon, fitted with correlations" : "Woods-Saxon");
    if (run.settings.cm) provenance::set("centre of mass", std::string(run.settings.mean_field == options::MeanField::Oscillator ? "motion of the nucleus removed" : "motion of the nucleus removed approximately, correction of the oscillator with the same radius"));
    provenance::set("normalised", run.normalised ? "yes" : "no");
    if (!run.two_body || !run.three_body) provenance::set("parts", run.two_body ? "2b" : "3b");
    if (!run.triplets) provenance::set("triplets", "no");
}

} // namespace driver
