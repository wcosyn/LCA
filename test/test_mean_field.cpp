// Usage: test_mean_field oscillator|wigner|woods-saxon|three-body
// Test: a mean field with other radial functions than the oscillator ones (lca::MeanField, the second constructor of lca::ProjectedLinks), manual section "Woods-Saxon mean field".
// (1) Oscillator functions of another nu', expanded in those of nu, must give the ordinary calculation with nu': norm, radius, kinetic energy, momentum
//     distribution, density, Wigner distribution, two-body distribution, per isospin channel and correlation term. Exact when the expansion is complete.
// (2) Interchanging protons and neutrons, with different functions for the two, interchanges the isospin channels.
// (3) Woods-Saxon functions: energies and functions against the differential equation solved by WSWF; the density of a nucleus against its functions,
//     no dependence on the oscillator parameter of the expansion. Momentum distribution of the mean field against a numerical Bessel transform, also in the tail.
//     The mean field is a sum over the functions (MeanField::sum_over_pairs()); (1) compares the one from the links as well.
// (4) What is not there for another mean field throws.
// (5) (1) and (2) for the three-body part of the two-body distributions (lca::SpectatorDensity) and the split by pairs of shells (lca::ShellPairDensity).
#include "check.h"
#include "correlation_functions.h"
#include "density_iso_ob3.h"
#include "driver.h"
#include "driver_steps.h"
#include "kinenergy_iso_ob.h"
#include "lca_error.h"
#include "mean_field.h"
#include "norm_iso_ob.h"
#include "one_body_density.h"
#include "pair_density.h"
#include "pair_waves.h"
#include "paths.h"
#include "projected_links.h"
#include "relative_density.h"
#include "rms_iso_ob.h"
#include "shell.h"
#include "spectator_density.h"
#include "wigner_density.h"
#include "wswf.h"
#include <algorithm>
#include <gsl/gsl_sf_bessel.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace {

typedef std::vector<lca::MeanField::Expansion> Functions;
const IsoMatrixElement ONE(1., 1., 1., 1.);

int occupied(int nucleons) {
    int last, capacity;
    Shell::get_shell_max(nucleons, last, capacity);
    return last + 1;
}

/// The oscillator functions of the shells with parameter nu2, expanded in those of nu
Functions scaled(int nucleons, double nu2, double nu, int quanta) {
    const lca::Nodes rule = lca::gauss_legendre(200, 0., 14. / std::sqrt(std::min(nu, nu2)));
    Functions all;
    for (int i = 0; i < occupied(nucleons); i++) {
        const Shell& s = Shell::shells[i];
        lca::MeanField::Expansion c;
        double sum = 0.;
        for (int n = 0; 2 * n + s.getL() <= quanta; n++) {
            double overlap = 0.;
            for (size_t k = 0; k < rule.x.size(); k++)
                overlap += rule.w[k] * rule.x[k] * rule.x[k] * lca::uncorrelatedradialwf(n, s.getL(), rule.x[k], nu) * lca::uncorrelatedradialwf(s.getN(), s.getL(), rule.x[k], nu2);
            c.push_back(overlap);
            sum += overlap * overlap;
        }
        for (double& x : c) x /= std::sqrt(sum);
        all.push_back(c);
    }
    return all;
}

std::unique_ptr<NucleusIso> nucleus(const std::string& cache, int A, int Z, const Functions& protons, const Functions& neutrons, double nu, const std::string& name = "scaled") {
    const auto field = std::make_shared<const lca::MeanField>(std::array<Functions, 2>{{protons, neutrons}}, nu, name);
    return std::make_unique<NucleusIso>(cache, cache, A, Z, field, 1e-13);
}

/// Largest difference relative to the largest value of a set of numbers
struct Largest {
    double difference = 0., value = 0.;
    void add(double x, double y) {
        difference = std::max(difference, std::fabs(x - y));
        value = std::max(value, std::fabs(y));
    }
    void add(const IsoMatrixElement& x, const IsoMatrixElement& y) {
        for (int c = 0; c < 4; c++) add(x.getValue(c), y.getValue(c));
    }
    void check(const char* what, double tolerance) const {
        std::printf("  %-28s deviation %.1e of the largest value\n", what, difference / value);
        CHECK(value > 0.);
        CHECK_NEAR(difference / value, 0., tolerance);
    }
};

template <class Operator>
void compare_operator(const char* what, NucleusIso& a, const options::Settings& sa, NucleusIso& b, const options::Settings& sb, double tolerance) {
    Operator x(&a, ONE, sa), y(&b, ONE, sb);
    Largest mf, corr;
    mf.add(x.sum_me_coefs({}), y.sum_me_coefs({}));
    corr.add(x.sum_me_corr({}), y.sum_me_corr({}));
    mf.check((std::string(what) + ", mean field").c_str(), tolerance);
    corr.check((std::string(what) + ", correlated").c_str(), tolerance);
}

/// (1) @param f nu = f nu', so the settings of the expansion have f a and f b
void other_parameter(const std::string& cache, int A, int Z, double f, int quanta, double tolerance, bool wigner) {
    std::printf("A = %d, Z = %d: oscillator functions of nu' in those of %.2f nu', up to %d quanta\n", A, Z, f, quanta);
    options::Settings s, t;
    t.a *= f;
    t.b *= f;
    const double nu2 = s.nu(A), nu = t.nu(A);
    NucleusIso ordinary(cache, cache, A, Z);
    const std::unique_ptr<NucleusIso> expanded = nucleus(cache, A, Z, scaled(Z, nu2, nu, quanta), scaled(A - Z, nu2, nu, quanta), nu);

    if (wigner) {
        const std::vector<double> p = {0.3, 1.8}, r = {0.4, 2.1};
        const lca::WignerDensity x(expanded->projected_links(), t, nu, p, r), y(ordinary.projected_links(), s, nu2, p, r);
        Largest mf, corr;
        for (size_t i = 0; i < p.size(); i++)
            for (size_t j = 0; j < r.size(); j++) {
                mf.add(x.mean_field(i, j), y.mean_field(i, j));
                for (int k = 0; k < lca::WignerDensity::TERMS; k++) corr.add(x.terms(i, j)[k], y.terms(i, j)[k]);
            }
        mf.check("Wigner, mean field", tolerance);
        corr.check("Wigner, terms", tolerance);
        return;
    }
    // the same with the mean field from the links
    const std::unique_ptr<NucleusIso> linked = expanded->share();
    CHECK(expanded->mean_field_from_functions() && linked->mean_field_from_functions() && !ordinary.mean_field_from_functions());
    linked->set_projected_links(std::shared_ptr<const lca::ProjectedLinks>(&expanded->projected_links(), [](const lca::ProjectedLinks*) {}));
    CHECK(!linked->mean_field_from_functions() && !linked->share()->mean_field_from_functions());
    std::printf(" mean field from the links\n");
    compare_operator<norm_iso_ob>("norm", *linked, t, ordinary, s, tolerance);
    compare_operator<rms_iso_ob>("radius", *linked, t, ordinary, s, tolerance);
    compare_operator<kinenergy_iso_ob>("kinetic energy", *linked, t, ordinary, s, tolerance);
    {
        norm_iso_ob x(expanded.get(), ONE, t), y(linked.get(), ONE, t); // a selection cannot be made with the functions
        const lca::RelativeSelection some = {0, 1, 0, 1};
        for (int c = 0; c < 4; c++) CHECK_NEAR(x.sum_me_coefs(some).getValue(c), y.sum_me_coefs(some).getValue(c), 1e-14);
        CHECK(x.sum_me_coefs(some).getValue(2) < 0.9 * x.sum_me_coefs({}).getValue(2));
    }
    std::printf(" mean field from the functions\n");
    compare_operator<norm_iso_ob>("norm", *expanded, t, ordinary, s, tolerance);
    compare_operator<rms_iso_ob>("radius", *expanded, t, ordinary, s, tolerance);
    compare_operator<kinenergy_iso_ob>("kinetic energy", *expanded, t, ordinary, s, tolerance);
    for (const lca::Space space : {lca::Space::Momentum, lca::Space::Coordinate}) {
        const std::vector<double> p = {0., 0.4, 1.1, 2.2, 4.};
        const lca::OneBodyDensity x(expanded->projected_links(), t, nu, p, lca::StateSelection(), 1., space), y(ordinary.projected_links(), s, nu2, p, lca::StateSelection(), 1., space);
        Largest mf, corr;
        for (size_t i = 0; i < p.size(); i++) {
            mf.add(x.mean_field(i), y.mean_field(i));
            for (int k = 0; k < lca::OneBodyDensity::TERMS; k++) corr.add(x.terms(i)[k], y.terms(i)[k]);
        }
        const std::string what = space == lca::Space::Momentum ? "n(p)" : "rho(r)";
        mf.check((what + ", mean field").c_str(), tolerance);
        corr.check((what + ", terms").c_str(), tolerance);
    }
    {
        const std::vector<double> k = {0.2, 1., 2.5}, P = {0.3, 1.5};
        const lca::PairDensity x(*expanded, t, k, P, 3, {}, true), y(ordinary, s, k, P, 3, {}, true);
        for (const lca::PairDensity::Part part : {lca::PairDensity::Part(0), lca::PairDensity::Part(1)}) {
            Largest all;
            for (int type = lca::PairDensity::PP; type < lca::PairDensity::PP + 3; type++)
                for (int K = 0; K <= 3; K++)
                    for (size_t i = 0; i < P.size(); i++)
                        for (size_t j = 0; j < k.size(); j++) all.add(x.get(lca::PairDensity::Type(type), part, K, i, j), y.get(lca::PairDensity::Type(type), part, K, i, j));
            all.check(part ? "n2(k, P), two-body part" : "n2(k, P), mean field", tolerance);
        }
        const lca::RelativeDensity u(*expanded, t, k, false), v(ordinary, s, k, false);
        Largest all;
        for (int type = lca::PairDensity::PP; type < lca::PairDensity::PP + 3; type++)
            for (size_t j = 0; j < k.size(); j++) all.add(u.get(lca::PairDensity::Type(type), lca::PairDensity::Part(1), j), v.get(lca::PairDensity::Type(type), lca::PairDensity::Part(1), j));
        all.check("n2(k), two-body part", tolerance);
    }
    const driver::PairNorms x = driver::pair_norms(*expanded, t), y = driver::pair_norms({A, Z, "test"}, s);
    for (int type = 0; type < 3; type++) CHECK_NEAR(x.two_body[type], y.two_body[type], tolerance * A * A);
}

/// (2)
void mirror(const std::string& cache) {
    const int A = 9, Z = 4, quanta = 7;
    const options::Settings s;
    const double nu = s.nu(A);
    const Functions wide4 = scaled(4, 0.85 * nu, nu, quanta), narrow5 = scaled(5, 1.1 * nu, nu, quanta);
    const std::unique_ptr<NucleusIso> a = nucleus(cache, A, Z, wide4, narrow5, nu), b = nucleus(cache, A, A - Z, narrow5, wide4, nu);
    const std::vector<double> p = {0.2, 1.3, 3.};
    const lca::OneBodyDensity x(a->projected_links(), s, nu, p), y(b->projected_links(), s, nu, p);
    const std::array<int, 4> other = {{1, 0, 3, 2}};
    double asymmetry = 0.;
    for (size_t i = 0; i < p.size(); i++)
        for (int c = 0; c < 4; c++) {
            const double scale = std::fabs(x.mean_field(0).getValue(3));
            CHECK_NEAR(x.mean_field(i).getValue(c), y.mean_field(i).getValue(other[c]), 1e-11 * scale);
            for (int k = 0; k < lca::OneBodyDensity::TERMS; k++) CHECK_NEAR(x.terms(i)[k].getValue(c), y.terms(i)[k].getValue(other[c]), 1e-11 * scale);
            asymmetry = std::max(asymmetry, std::fabs(x.mean_field(i).getValue(c) - y.mean_field(i).getValue(c)) / scale);
        }
    CHECK(asymmetry > 0.05); // so the test can see an interchange
    // wider functions: larger radius of the protons
    rms_iso_ob radius(a.get(), ONE, s);
    const IsoMatrixElement r2 = radius.sum_me_coefs({});
    CHECK(r2.getValue(2) > r2.getValue(3));
}

double function(const lca::MeanField::Expansion& c, int l, double r, double nu) {
    double sum = 0.;
    for (size_t n = 0; n < c.size(); n++) sum += c[n] * lca::uncorrelatedradialwf(n, l, r, nu);
    return sum;
}

/// (3) energies and functions of 16O
void against_wswf() {
    const options::Settings s;
    const double nu = s.nu(16);
    const lca::MeanField field = lca::MeanField::woods_saxon(16, 8, nu, 30);
    struct State {
        lca::Species species;
        int shell;
        double E0; ///< start of the search of WSWF
    };
    for (const State& x : {State{lca::Species::Neutron, 0, -52.}, State{lca::Species::Neutron, 1, -24.}, State{lca::Species::Neutron, 2, -20.}, State{lca::Species::Proton, 0, -35.}, State{lca::Species::Proton, 1, -20.}, State{lca::Species::Proton, 2, -15.}}) {
        const Shell& shell = Shell::shells[x.shell];
        WSWF reference(x.E0, 6., 16, 8, shell.getN(), shell.getL(), shell.getTwo_j(), x.species == lca::Species::Proton ? 1 : -1);
        double worst = 0.;
        for (double r = 0.5; r < 9.; r += 0.5) worst = std::max(worst, std::fabs(std::fabs(r * function(field.expansion(x.species, x.shell), shell.getL(), r, nu)) - std::fabs(reference.getRadialWF(r))));
        std::printf("  %s %s: %.3f MeV, u(r) differs by at most %.1e fm^-1/2 from WSWF\n", x.species == lca::Species::Proton ? "proton " : "neutron", shell.name().c_str(), field.energy(x.species, x.shell), worst);
        CHECK_NEAR(worst, 0., 1e-4);
    }
    CHECK_NEAR(field.energy(lca::Species::Neutron, 0), -36.21, 0.02);
    CHECK_NEAR(field.energy(lca::Species::Neutron, 1), -22.12, 0.02);
    CHECK_NEAR(field.energy(lca::Species::Neutron, 2), -16.93, 0.02);
    CHECK(std::isnan(field.energy(lca::Species::Neutron, 3)));
    // the oscillator functions do not matter
    const lca::MeanField other = lca::MeanField::woods_saxon(16, 8, 0.8 * nu, 30);
    for (int shell = 0; shell < 3; shell++) CHECK_NEAR(other.energy(lca::Species::Proton, shell), field.energy(lca::Species::Proton, shell), 1e-3);
}

/// (3) density of the nucleus from the driver function
void woods_saxon_nucleus() {
    const int A = 17, Z = 8; // 0d5/2 with one neutron
    options::Settings s;
    s.mean_field = options::MeanField::WoodsSaxon;
    s.quanta = 8;
    CHECK(s.tag() == "hardcore_all_a45_b25_ws_quanta8");
    CHECK(s.difference(options::Settings()) == "_ws_quanta8");
    s.corr = {false, false, false};
    const std::unique_ptr<NucleusIso> nuc = driver::make_nucleus({A, Z, "O17"}, s);
    CHECK(nuc->mean_field().name() == "woods-saxon");
    const std::vector<double> r = {0., 1., 2.5, 5., 7.};
    density_iso_ob3 density(nuc.get(), driver::compute_norms(*nuc, s).total, s);
    const lca::ObDistribution rho = density.compute_density(r);
    double worst = 0.;
    for (int species = 0; species < 2; species++)
        for (size_t i = 0; i < r.size(); i++) {
            double expected = 0., centre = 0.;
            int left = species ? A - Z : Z;
            for (int shell = 0; left > 0; shell++) {
                const Shell& h = Shell::shells[shell];
                const int filled = std::min(left, h.getTwo_j() + 1);
                expected += filled * std::pow(function(nuc->mean_field().expansion(lca::Species(species), shell), h.getL(), r[i], s.nu(A)), 2);
                centre += filled * std::pow(function(nuc->mean_field().expansion(lca::Species(species), shell), h.getL(), 0., s.nu(A)), 2);
                left -= filled;
            }
            const double value = rho.values[4 + species][lca::ObDistribution::TOTAL][i];
            CHECK_NEAR(value, expected, 1e-13 * centre);
            worst = std::max(worst, std::fabs(value - expected) / centre);
        }
    std::printf("  17O: density of the mean field, deviation %.1e of the centre\n", worst);

    // n(p) against the Bessel transform of the functions; far above the Fermi momentum the links that are left out would matter
    const std::vector<double> p = {0., 0.7, 1.5, 2.5, 3.5};
    const lca::ObDistribution n = density.compute(p, -1, -1, -1, -1);
    density_iso_ob3 half(nuc.get(), driver::compute_norms(*nuc, s).total, s);
    lca::StateSelection selection;
    selection.T = 1;
    half.select(selection);
    const lca::ObDistribution triplet = half.compute(p, -1, -1, -1, -1);
    const lca::Nodes rule = lca::gauss_legendre(300, 0., 16.);
    worst = 0.;
    for (int species = 0; species < 2; species++)
        for (size_t i = 0; i < p.size(); i++) {
            double expected = 0.;
            int left = species ? A - Z : Z;
            for (int shell = 0; left > 0; shell++) {
                const Shell& h = Shell::shells[shell];
                const int filled = std::min(left, h.getTwo_j() + 1);
                const lca::MeanField::Expansion c = nuc->mean_field().expansion(lca::Species(species), shell);
                double transform = 0.;
                for (size_t k = 0; k < rule.x.size(); k++) transform += rule.w[k] * rule.x[k] * rule.x[k] * gsl_sf_bessel_jl(h.getL(), p[i] * rule.x[k]) * function(c, h.getL(), rule.x[k], s.nu(A));
                expected += filled * 2. / M_PI * transform * transform;
                left -= filled;
            }
            const double value = n.values[4 + species][lca::ObDistribution::TOTAL][i];
            CHECK_NEAR(value / expected, 1., 1e-7);
            worst = std::max(worst, std::fabs(value / expected - 1.));
            CHECK(triplet.values[4 + species][lca::ObDistribution::TOTAL][i] < value); // a selection still comes from the links
        }
    std::printf("  17O: n(p) of the mean field, relative deviation %.1e up to %.1f fm^-1\n", worst, p.back());

    // (4)
    s.corr = {true, true, true};
    const std::vector<double> k = {0.5};
    auto throws = [](const auto& f) {
        try {
            f();
        } catch (const lca::Error&) { return true; }
        return false;
    };
    CHECK(throws([&] { nuc->getIsoPaircoefs(); }));
    CHECK(throws([&] { driver::compute_shell_split(*nuc, s, driver::Norms(), k, 1., selection); }));
    CHECK(throws([&] { lca::SpectatorDensity(*nuc, options::Settings(), 2.); }));
    CHECK(throws([&] { lca::ShellPairDensity(*nuc, options::Settings(), k, 1.); }));
    CHECK(throws([&] { nuc->check(options::Settings()); }));
    options::Settings other = s;
    other.a = 40.;
    CHECK(throws([&] { norm_iso_ob(nuc.get(), ONE, other); }));
    CHECK(throws([&] { lca::PairDensity(*nuc, other, k, k, 0); }));
    CHECK(!throws([&] { nuc->share()->check(s); }));
    CHECK(throws([&] { lca::MeanField::woods_saxon(A, Z, s.nu(A), 1); }));    // 0d5/2 has two quanta
    CHECK(throws([&] { lca::MeanField::woods_saxon(20, 2, s.nu(20), 12); })); // the last neutrons are not bound
    CHECK(throws([&] { lca::MeanField({{{{1., 0.1}}, {{1.}}}}, 0.3, "not normalised"); }));
}

/// (5) all values of the three-body part at some k and P: [selection of S and T] channels and terms
std::vector<std::vector<double>> three_body(const NucleusIso& nucleus, const options::Settings& s, int quanta, bool swap = false) {
    lca::SpectatorDensity::Accuracy accuracy;
    accuracy.quanta = quanta;
    std::vector<lca::MeasuredPair> measured(3);
    measured[1].S = 1, measured[1].T = 0;
    measured[2].S = 0, measured[2].T = 1;
    std::vector<std::vector<double>> all;
    for (const lca::SpectatorDensity& x : lca::SpectatorDensity::calculate(nucleus, s, 3.5, measured, accuracy, {}, true)) {
        std::vector<double> values;
        for (double k : {0.2, 1., 2.})
            for (double P : {0.3, 1.5}) {
                lca::SpectatorDensity::TermChannels terms;
                std::vector<lca::SpectatorDensity::Channels> v = x.channel_multipoles(k, P, 3, &terms, true);
                for (size_t K = 1; swap && K < v.size(); K += 2) // k = (k_n - k_p)/2 changes its sign
                    for (double& y : v[K]) y = -y;
                v.insert(v.end(), terms.begin(), terms.end());
                for (const lca::SpectatorDensity::Channels& c : v)
                    for (int i = 0; i < lca::SpectatorChannel::COUNT; i++) values.push_back(c[swap ? 7 - i : i]); // 7 - i: the other charges
            }
        for (int i = 0; i < lca::SpectatorChannel::COUNT; i++) values.push_back(x.channel_norms()[swap ? 7 - i : i]);
        all.push_back(values);
    }
    return all;
}

/// (5) the numbers of all parts of the split, in the order channel, shells; the shells of an np pair are those of the neutron and of the proton
std::map<std::array<int, 3>, std::vector<double>> split(const lca::ShellPairDensity& density, bool swap = false) {
    std::map<std::array<int, 3>, std::vector<double>> all;
    const std::array<int, 4> other = {{1, 0, 3, 2}};
    for (const lca::ShellPart& x : density.parts()) {
        const bool turn = swap && x.channel > 1;
        std::vector<double>& values = all[{{swap ? other[x.channel] : x.channel, turn ? x.i2 : x.i1, turn ? x.i1 : x.i2}}];
        std::vector<lca::ShellPart::Terms> list = x.n;
        list.push_back(x.norm);
        list.push_back(x.high);
        for (const lca::ShellPart::Terms& t : list) {
            values.push_back(t.mf);
            values.insert(values.end(), t.terms.begin(), t.terms.end());
        }
        values.push_back(x.pairs);
    }
    return all;
}

void compare_parts(const char* what, const std::map<std::array<int, 3>, std::vector<double>>& a, const std::map<std::array<int, 3>, std::vector<double>>& b, double tolerance) {
    CHECK(a.size() == b.size());
    Largest all;
    for (const auto& x : a) {
        CHECK(b.count(x.first) == 1);
        if (b.count(x.first))
            for (size_t i = 0; i < x.second.size(); i++) all.add(x.second[i], b.at(x.first)[i]);
    }
    all.check(what, tolerance);
}

/// (5)
void spectator(const std::string& cache) {
    const std::vector<double> p = {0., 0.5, 1.4, 3.};
    {
        const int A = 7, Z = 3, quanta = 7;
        const double f = 0.97;
        options::Settings s, t;
        t.a *= f;
        t.b *= f;
        const double nu2 = s.nu(A), nu = t.nu(A);
        const NucleusIso ordinary(cache, cache, A, Z);
        const std::unique_ptr<NucleusIso> expanded = nucleus(cache, A, Z, scaled(Z, nu2, nu, quanta), scaled(A - Z, nu2, nu, quanta), nu);
        const std::vector<std::vector<double>> x = three_body(*expanded, t, 6), y = three_body(ordinary, s, 6);
        for (size_t m = 0; m < x.size(); m++) {
            Largest all;
            for (size_t i = 0; i < x[m].size(); i++) all.add(x[m][i], y[m][i]);
            all.check(m == 0 ? "three-body part" : m == 1 ? "three-body part, S,T = 1,0" : "three-body part, S,T = 0,1", 1e-6);
        }
        const auto old = split(lca::ShellPairDensity(lca::shell_pairs(A, Z), cache, s, nu2, p, 1.5));
        compare_parts("split by shells, oscillator", split(lca::ShellPairDensity(ordinary, s, p, 1.5)), old, 1e-9);
        compare_parts("split by shells", split(lca::ShellPairDensity(*expanded, t, p, 1.5, 8)), old, 1e-6);
    }
    { // Full neutron shells 0s1/2 and 1s1/2: their functions can be rotated into each other without a change of the nucleus. Then protons and neutrons have different functions
      // and the ordinary calculation is still the reference, also for the term that exchanges the charges (T of the measured pair)
        const int A = 18, Z = 2;
        const options::Settings s;
        const double c = std::cos(0.7), d = std::sin(0.7);
        const std::unique_ptr<NucleusIso> rotated = nucleus(cache, A, Z, {{1.}}, {{c, d}, {1.}, {1.}, {1.}, {-d, c}}, s.nu(A));
        const std::vector<std::vector<double>> x = three_body(*rotated, s, 0), y = three_body(NucleusIso(cache, cache, A, Z), s, 0);
        for (size_t m = 0; m < x.size(); m++) {
            Largest all;
            for (size_t i = 0; i < x[m].size(); i++) all.add(x[m][i], y[m][i]);
            all.check("three-body part, rotated", 1e-10);
        }
    }
    { // interchange of protons and neutrons
        const int A = 7, Z = 3, quanta = 5;
        const options::Settings s;
        const double nu = s.nu(A);
        const Functions wide = scaled(Z, 0.85 * nu, nu, quanta), narrow = scaled(A - Z, 1.1 * nu, nu, quanta);
        const std::unique_ptr<NucleusIso> a = nucleus(cache, A, Z, wide, narrow, nu), b = nucleus(cache, A, A - Z, narrow, wide, nu), c = nucleus(cache, A, Z, narrow, narrow, nu);
        const std::vector<std::vector<double>> x = three_body(*a, s, 2), y = three_body(*b, s, 2, true), z = three_body(*c, s, 2);
        for (size_t m = 0; m < x.size(); m++) {
            Largest all, functions;
            for (size_t i = 0; i < x[m].size(); i++) {
                all.add(x[m][i], y[m][i]);
                functions.add(x[m][i], z[m][i]);
            }
            all.check("three-body part, p <-> n", 1e-12);
            CHECK(functions.difference > 0.01 * functions.value); // the functions of the protons matter
        }
        compare_parts("split by shells, p <-> n", split(lca::ShellPairDensity(*a, s, p, 1.5, 4)), split(lca::ShellPairDensity(*b, s, p, 1.5, 4), true), 1e-12);
    }
    { // Woods-Saxon: the integrals follow from the norms of the correlated pairs, the shells add up to the whole distribution
        const int A = 7, Z = 3;
        options::Settings s;
        s.mean_field = options::MeanField::WoodsSaxon;
        s.quanta = 7;
        const std::unique_ptr<NucleusIso> nuc = driver::make_nucleus({A, Z, "Li7"}, s);
        const driver::PairNorms norms = driver::pair_norms(*nuc, s);
        const lca::SpectatorDensity density(*nuc, s, 2.);
        for (int i = 0; i < lca::SpectatorChannel::COUNT; i++) CHECK_NEAR(density.channel_norms()[i], norms.channels[i], 3e-3 * norms.three_body[2]);
        const lca::OneBodyDensity whole(nuc->projected_links(), s, s.nu(A), p);
        std::vector<std::array<double, 4>> sum(p.size(), std::array<double, 4>{});
        const lca::ShellPairDensity shells(*nuc, s, p, 1.5);
        for (const lca::ShellPart& x : shells.parts())
            for (size_t i = 0; i < p.size(); i++) sum[i][x.channel] += x.n[i].corr();
        Largest all;
        for (size_t i = 0; i < p.size(); i++)
            for (int c = 0; c < 4; c++) {
                double value = 0.;
                for (const IsoMatrixElement& term : whole.terms(i)) value += term.getValue(c);
                all.add(sum[i][c], value);
            }
        all.check("Woods-Saxon, sum of the shells", 5e-3);
    }
}

/// whether a call throws lca::Error
template <class F>
bool throws(const F& f) {
    try {
        f();
    } catch (const lca::Error&) {
        return true;
    }
    return false;
}

/// (6) the potential fitted with correlations: `meanfield=wsfit`
void fitted_potential() {
    const int A = 16, Z = 8;
    const lca::WoodsSaxon standard, hard = lca::WoodsSaxon::fitted(true), vmc = lca::WoodsSaxon::fitted(false);
    for (const lca::WoodsSaxon& w : {hard, vmc}) {
        CHECK_NEAR(w.lambda * w.V, standard.lambda * standard.V, 1e-9); // the spin-orbit part is not fitted
        CHECK(w.radius_so == standard.radius_so);
        CHECK_NEAR(w.R(A), w.radius * std::cbrt(16.) + w.offset, 1e-12);
    }
    options::Settings s;
    s.cm = true;
    s.mean_field = options::MeanField::WoodsSaxonFit;
    CHECK(s.tag() == "hardcore_all_a45_b25_wsfit_cm");
    CHECK(options::parse_mean_field("wsfit") == options::MeanField::WoodsSaxonFit);
    options::Settings soft = s, before = s, own = s;
    soft.central = options::Central::VMC;
    before.mean_field = own.mean_field = options::MeanField::WoodsSaxon;
    own.potential = std::make_shared<const lca::WoodsSaxon>(hard);
    CHECK(own.tag() == "hardcore_all_a45_b25_wsown_cm");

    const auto radius = [&](const options::Settings& settings) {
        const std::unique_ptr<NucleusIso> nuc = driver::make_nucleus({A, Z, "O16"}, settings);
        return driver::compute_charge(*nuc, settings, driver::compute_norms(*nuc, settings), {1.}).lca;
    };
    const double measured = 2.699; // [fm], data/radii/charge_radii.txt
    CHECK_NEAR(radius(s), measured, 0.02 * measured);
    CHECK_NEAR(radius(soft), measured, 0.02 * measured);
    CHECK(radius(before) < 0.94 * measured); // without the fit the correlations make the nucleus too small
    CHECK_NEAR(radius(own), radius(s), 1e-12);
    lca::WoodsSaxon constant = hard; // the same depths for this A without the part that depends on A
    CHECK(hard.V_surface != 0. && std::fabs(hard.depth(A) - hard.V - hard.V_surface / std::cbrt(16.)) < 1e-12);
    constant.V = hard.depth(A);
    constant.lambda = hard.lambda * hard.V / constant.V;
    constant.V_surface = 0.;
    own.potential = std::make_shared<const lca::WoodsSaxon>(constant);
    CHECK_NEAR(radius(own), radius(s), 1e-10);

    // a nucleus belongs to one set of parameters
    const std::unique_ptr<NucleusIso> nuc = driver::make_nucleus({A, Z, "O16"}, s);
    CHECK(!throws([&] { driver::compute_norms(*nuc, s); }));
    for (const options::Settings& other : {soft, before, own}) CHECK(throws([&] { driver::compute_norms(*nuc, other); }));
    CHECK(throws([] { options::Settings().woods_saxon(); })); // oscillator
}

} // namespace

int main(int argc, char** argv) {
    char cache[] = "/tmp/lca_mean_field_XXXXXX";
    CHECK(mkdtemp(cache) != nullptr);
    paths::setup(DATA_MOSH_DIR, cache); // new brackets go to the cache, not to the source tree
    const std::string part = argc > 1 ? argv[1] : "";
    if (part == "oscillator") {
        other_parameter(cache, 9, 4, 0.97, 7, 1e-6, false);
        mirror(cache);
    } else if (part == "wigner") {
        other_parameter(cache, 6, 3, 0.97, 5, 1e-5, true);
    } else if (part == "woods-saxon") {
        against_wswf();
        woods_saxon_nucleus();
    } else if (part == "three-body") {
        spectator(cache);
    } else if (part == "fit") {
        fitted_potential();
    } else {
        std::fprintf(stderr, "usage: test_mean_field oscillator|wigner|woods-saxon|three-body|fit\n");
        return 2;
    }
    return test_report();
}
