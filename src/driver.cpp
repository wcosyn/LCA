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
#include "provenance.h"
#include <map>
#include <memory>

namespace driver {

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

std::unique_ptr<NucleusIso> make_nucleus(const NucleusSpec& spec) {
    return std::make_unique<NucleusIso>(paths::cache_dir(), paths::cache_dir(), spec.A, spec.Z);
}

void record_run(const NucleusSpec& spec, const options::Settings& s) {
    provenance::set("A", spec.A);
    provenance::set("Z", spec.Z);
    provenance::set("name", spec.name);
    provenance::set_settings(s);
}

PairRun parse_pair_run(char** argv, int first, int argc, const std::vector<std::string>& keys, PairRun run) {
    const std::map<std::string, std::string> given = cli::parse_keyvalues(argv, first, argc, keys);
    cli::apply_run_options(given, run.settings);
    PairSelection& sel = run.sel;
    const std::map<std::string, int*> numbers = {{"nA", &sel.nA}, {"lA", &sel.lA}, {"nB", &sel.nB}, {"lB", &sel.lB}, {"S", &sel.S}, {"T", &sel.T}};
    const std::map<std::string, double*> momenta = {{"kmax", &run.grid.kmax}, {"kstep", &run.grid.kstep}, {"Pmax", &run.grid.Pmax}, {"Pstep", &run.grid.Pstep}};
    for (const auto& option : given) {
        const std::string &key = option.first, &value = option.second;
        if (key == "pairs") {
            cli::parse_choice(value, key, {"all", "pp", "nn", "np"});
            sel.pairs = value;
        } else if (key == "normalised") {
            cli::parse_choice(value, key, {"yes", "no"});
            run.normalised = value == "yes";
        } else if (key == "Kmax") {
            run.Kmax = cli::parse_int(value, key, 0, 40);
            if (run.Kmax % 2) throw cli::Error("Kmax must be even: the odd multipoles vanish");
        } else if (numbers.count(key)) {
            *numbers.at(key) = cli::parse_int(value, key, -1, key == "S" || key == "T" ? 1 : 30);
        } else if (momenta.count(key)) {
            *momenta.at(key) = cli::parse_double(value, key, 1e-3, options::PairGrid::LIMIT);
        }
    }
    if (run.normalised && sel.pairs != "all") {
        throw cli::Error("normalised=yes needs pairs=all: every pair type has its own norm, which is not implemented yet");
    }
    return run;
}

double pair_norm(const NucleusSpec& spec, const options::Settings& s) {
    if (spec.A < 2) throw lca::Error("pair_norm: a nucleus with one nucleon has no pairs");
    const std::unique_ptr<NucleusIso> iso = make_nucleus(spec);
    norm_iso_ob no(iso.get(), IsoMatrixElement(1., 1., 1., 1.), s);
    const IsoMatrixElement corr = no.sum_me_corr({-1, -1, -1, -1});
    const double c = (corr.getValue(0) + corr.getValue(1) + corr.getValue(2) + corr.getValue(3)) / (spec.A - 1.);
    return 1. + (2. * spec.A - 3.) * c;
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
    provenance::set("correlations", options::describe(run.settings.corr, options::name(run.settings.central)));
    provenance::set("a", run.settings.a);
    provenance::set("b", run.settings.b); // hbar omega = a A^-1/3 - b A^-2/3 [MeV]
    provenance::set("normalised", run.normalised ? "yes" : "no");
}

} // namespace driver
