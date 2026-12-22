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
#include "wavefunctionp.h"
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

PairSelection parse_pair_selection(char** argv, int first, int argc, bool quantum_numbers) {
    std::vector<std::string> keys = {"pairs"};
    if (quantum_numbers) keys.insert(keys.end(), {"nA", "lA", "nB", "lB", "S", "T"});
    PairSelection sel;
    for (const auto& option : cli::parse_keyvalues(argv, first, argc, keys)) {
        const std::string& key = option.first;
        if (key == "pairs") {
            cli::parse_choice(option.second, key, {"all", "pp", "nn", "np"});
            sel.pairs = option.second;
            continue;
        }
        const bool spin = key == "S" || key == "T";
        const int value = cli::parse_int(option.second, key, -1, spin ? 1 : 30);
        (key == "nA" ? sel.nA : key == "lA" ? sel.lA : key == "nB" ? sel.nB : key == "lB" ? sel.lB : key == "S" ? sel.S : sel.T) = value;
    }
    return sel;
}

std::unique_ptr<Nucleus> make_pair_nucleus(const NucleusSpec& spec, const std::string& pairs) {
    const std::string dir = paths::cache_dir(); // only used for the Moshinsky brackets
    if (pairs == "all") return std::make_unique<Nucleusall>(dir, dir, spec.A, spec.Z);
    if (pairs == "pp") return std::make_unique<NucleusPP>(dir, dir, spec.A, spec.Z);
    if (pairs == "nn") return std::make_unique<NucleusNN>(dir, dir, spec.A, spec.Z);
    if (pairs == "np") return std::make_unique<NucleusNP>(dir, dir, spec.A, spec.Z);
    throw lca::Error("make_pair_nucleus: unknown pair type '" + pairs + "'");
}

void setup_wavefunctions(int A) {
    for (MapWavefunctionP* map : {&WavefunctionP::mapwfp, &WavefunctionP::mapwfcentralp_Hard, &WavefunctionP::mapwfcentralp_VMC, &WavefunctionP::mapwftensorp, &WavefunctionP::mapwfspinisospinp}) {
        map->setA(A, 45., 25.);
        map->setpstep(0.05);
    }
}

void begin_pair_run(int argc, char** argv, const NucleusSpec& spec, const PairSelection& sel) {
    paths::setup();
    provenance::init(argc, argv);
    provenance::set("A", spec.A);
    provenance::set("Z", spec.Z);
    provenance::set("name", spec.name);
    provenance::set("pairs", sel.pairs);
    provenance::set("correlations", "central, tensor, spin-isospin");
    provenance::set("a, b", "45, 25");
    provenance::set("pstep", 0.05);
}

} // namespace driver
