#include "driver.h"
#include "cliargs.h"
#include "norm_iso_ob.h"
#include "log.h"
#include "paths.h"
#include "provenance.h"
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
    norm_iso_ob no(&nuc, pair_weights(nuc.getA(), nuc.getZ()), s);
    norm_iso_ob::norm_ob_params nob = {-1, -1, -1, -1};
    return no.sum_me_coefs(&nob) + no.sum_me_corr(&nob);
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

} // namespace driver
