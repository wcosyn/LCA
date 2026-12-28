// Test: the approximate removal of the motion of the centre of mass for a mean field that is not an oscillator (lca::OscillatorReference; obmd and tbmd_td)
// (1) Oscillator functions of another nu', expanded in those of nu: the reference is the oscillator with nu', so the result must be the exact one of the ordinary calculation with cm, for
//     all isospin channels, columns, multipoles, angles and measured pairs, open shells too.
// (2) 4He with Woods-Saxon functions without correlations: against the exact projection of the Slater determinant on P = 0, which follows from the densities of the nucleons in p.
// (3) Woods-Saxon functions: columns, channels and selections of the correlated pair add up, n2(k) is not changed, what is refused.
// (4) Size of the error for selections of the correlated pair: an oscillator corrected with the reference of a nu that is 7% too large.
// (5) Radii and kinetic energy from the second moments of the centre of mass (lca::MeanField::centre_of_mass).
#include "check.h"
#include "correlation_functions.h"
#include "density_iso_ob3.h"
#include "driver.h"
#include "driver_steps.h"
#include "lca_error.h"
#include "mean_field.h"
#include "oscillator_reference.h"
#include "pair_waves.h"
#include "paths.h"
#include "shell.h"
#include "sphbessel.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace {

typedef lca::ObDistribution D;

/// The functions of the first shells of the oscillator with nu2, expanded in those of nu
std::vector<lca::MeanField::Expansion> scaled(int shells, double nu2, double nu, int quanta) {
    const lca::Nodes rule = lca::gauss_legendre(200, 0., 14. / std::sqrt(std::min(nu, nu2)));
    std::vector<lca::MeanField::Expansion> all;
    for (int i = 0; i < shells; i++) {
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

/// Largest deviation of a column relative to its largest value
double deviation(const std::vector<double>& x, const std::vector<double>& y) {
    double difference = 0., largest = 0.;
    for (size_t i = 0; i < x.size(); i++) {
        difference = std::max(difference, std::fabs(x[i] - y[i]));
        largest = std::max(largest, std::fabs(y[i]));
    }
    return largest > 1e-12 ? difference / largest : difference;
}

driver::PairRun pair_run(const options::Settings& s) {
    driver::PairRun r;
    r.settings = s;
    r.Kmax = 2;
    r.angles = {0., 40.};
    r.separation = 2.5;
    return r;
}

/// (1) @param selected with selections of the correlated pair
void other_parameter(int A, int Z, int quanta, double tolerance, bool selected) {
    options::Settings s, t;
    t.cm = s.cm = true;
    s.a *= 1.06; // nu = 1.06 nu'
    s.b *= 1.06;
    const auto field = std::make_shared<const lca::MeanField>(std::array<std::vector<lca::MeanField::Expansion>, 2>{{scaled(2, t.nu(A), s.nu(A), quanta), scaled(2, t.nu(A), s.nu(A), quanta)}}, s.nu(A), "scaled");
    NucleusIso a(paths::cache_dir(), paths::cache_dir(), A, Z, field, 1e-13), b(paths::cache_dir(), paths::cache_dir(), A, Z);
    CHECK_NEAR(lca::OscillatorReference(a, s).settings.nu(A) / t.nu(A), 1., 1e-6);
    const std::vector<double> k = {0., 0.4, 1.1, 1.9, 3.2}, P = {0., 0.7, 1.8};
    const D x = density_iso_ob3(&a, driver::compute_norms(a, s).total, s).compute(k), y = density_iso_ob3(&b, driver::compute_norms(b, t).total, t).compute(k);
    double one = 0., two = 0.;
    for (int channel = 0; channel < D::CHANNELS; channel++)
        for (int column = 0; column < D::COLUMNS; column++) one = std::max(one, deviation(x.values[channel][column], y.values[channel][column]));
    size_t columns = 0;
    for (const bool normalised : {false, true}) {
        driver::PairRun r = pair_run(s), q = pair_run(t);
        r.normalised = q.normalised = normalised;
        r.two_body = q.two_body = !normalised; // also parts=3b
        if (normalised) r.separation = q.separation = 0.;
        if (selected && !normalised) r.sel.lA = q.sel.lA = r.sel.lB = q.sel.lB = A > 4 ? 1 : 0; // of the correlated pair
        if (selected && normalised) r.sel.S = q.sel.S = 1;
        const std::vector<lca::MeasuredPair> measured = {lca::MeasuredPair(), {1, 0}};
        std::vector<driver::PairCalculation> u = driver::compute_tbmd_td(a, r, measured, k, P), v = driver::compute_tbmd_td(b, q, measured, k, P);
        for (size_t m = 0; m < measured.size(); m++)
            for (int type = 0; type < 3; type++) {
                u[m].select(type);
                v[m].select(type);
                const lca::PairTable g = u[m].table(), h = v[m].table();
                CHECK(g.columns == h.columns);
                for (size_t c = 0; c < h.columns.size(); c++) two = std::max(two, deviation(g.values[c], h.values[c]));
                columns += h.columns.size();
            }
    }
    std::printf("A = %d, Z = %d: n(p) deviates by %.1e, n2(k, P) by %.1e of the largest value of a column (%zu columns)\n", A, Z, one, two, columns);
    CHECK_NEAR(one, 0., tolerance);
    CHECK_NEAR(two, 0., tolerance);
}

/// (2)
void projection() {
    const int A = 4, Z = 2;
    options::Settings s;
    s.mean_field = options::MeanField::WoodsSaxon;
    s.corr = options::Correlations(false, false, false);
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus({A, Z, "He4"}, s);
    const lca::MeanField& field = nucleus->mean_field();
    const lca::Nodes p = lca::gauss_legendre(200, 0., 9.), x = lca::gauss_legendre(200, 0., 18.);
    const auto rho = [&](int species, double q) { return std::pow(lca::momentum_function(field.expansion(lca::Species(species), 0), 0, field.nu(), q), 2) / (4. * M_PI); };
    std::array<std::vector<double>, 2> F; // Fourier transforms of the densities
    for (int species = 0; species < 2; species++)
        for (const double X : x.x) {
            double sum = 0.;
            for (size_t i = 0; i < p.x.size(); i++) sum += p.w[i] * p.x[i] * p.x[i] * 4. * M_PI * rho(species, p.x[i]) * lca::sph_bessel_jl(0, p.x[i] * X);
            F[species].push_back(sum);
        }
    const auto back = [&](int protons, int neutrons, double q) { // convolution of so many densities at q
        double sum = 0.;
        for (size_t i = 0; i < x.x.size(); i++) sum += x.w[i] * x.x[i] * x.x[i] / (2. * M_PI * M_PI) * lca::sph_bessel_jl(0, q * x.x[i]) * std::pow(F[0][i], protons) * std::pow(F[1][i], neutrons);
        return sum;
    };
    const std::vector<double> k = {0., 0.5, 1., 1.5};
    const double all = back(2, 2, 0.);
    for (const bool cm : {false, true}) {
        s.cm = cm;
        const D n = density_iso_ob3(nucleus.get(), driver::compute_norms(*nucleus, s).total, s).compute(k);
        driver::PairRun r = pair_run(s);
        r.angles.clear();
        r.Kmax = 0;
        r.three_body = false;
        r.normalised = true;
        driver::PairCalculation pairs = driver::compute_tbmd_td(*nucleus, r, k, {0.});
        pairs.select(2);
        const lca::PairTable table = pairs.table();
        for (size_t i = 0; i < k.size(); i++) {
            const double one = n.values[4][D::TOTAL][i] / (4. * M_PI * 2. * rho(0, k[i]) * back(1, 2, k[i]) / all);
            const double two = table.values[0][i] / (16. * M_PI * M_PI * 4. * rho(0, k[i]) * rho(1, k[i]) * back(1, 1, 0.) / all);
            std::printf("4He, k = %.1f, %s the motion, relative to the projection: n(p) %.3f, np pairs with P = 0 %.3f\n", k[i], cm ? "without" : "with", one, two);
            CHECK(table.columns[0] == "mf");
            if (cm) {
                // n(p) is the average over the momenta of the nucleus: values of manual/checks/woods_saxon_cm_checks.py
                const double average[4] = {0.87989, 0.95194, 1.12344, 1.30466};
                CHECK_NEAR(one, average[i], 1e-3);
                CHECK_NEAR(two, 0.94, 0.01);
            } else {
                CHECK_NEAR(two, 0.332, 0.01);
            }
        }
    }
}

void expect_error(const char* what, const std::function<void()>& f) {
    bool thrown = false;
    try { f(); } catch (const lca::Error&) { thrown = true; }
    if (!thrown) std::printf("no error: %s\n", what);
    CHECK(thrown);
}

/// (3)
void woods_saxon() {
    const int A = 7, Z = 3;
    options::Settings s;
    s.mean_field = options::MeanField::WoodsSaxon;
    s.cm = true;
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus({A, Z, "Li7"}, s);
    const driver::Norms norms = driver::compute_norms(*nucleus, s);
    const std::vector<double> k = {0., 0.6, 1.3, 2.5}, P = {0., 1.};
    const D n = density_iso_ob3(nucleus.get(), norms.total, s).compute(k);
    for (size_t i = 0; i < k.size(); i++)
        for (int channel = 0; channel < D::CHANNELS; channel++) {
            const auto& v = n.values[channel];
            double parts = 0.;
            for (int c = D::CENTRAL; c < D::COLUMNS; c++) parts += v[c][i];
            CHECK_NEAR(parts, v[D::CORR][i], 1e-12);
            CHECK_NEAR(v[D::MF][i] + v[D::CORR][i], v[D::TOTAL][i], 1e-12);
            CHECK(v[D::TOTAL][i] > 0.);
        }
    // the correction of the mean field does not depend on the correlations, only its norm does
    options::Settings plain = s;
    plain.corr = options::Correlations(false, false, false);
    const D without = density_iso_ob3(nucleus.get(), driver::compute_norms(*nucleus, plain).total, plain).compute(k);
    for (int channel = 0; channel < 4; channel++)
        for (size_t i = 0; i < k.size(); i++) CHECK_NEAR(n.values[channel][D::MF][i] * norms.total.getValue(channel) / without.values[channel][D::MF][i], norms.mf.getValue(channel), 1e-6);
    driver::PairRun r = pair_run(s), free = pair_run(s);
    free.settings.cm = false;
    const std::vector<lca::MeasuredPair> all = {lca::MeasuredPair()};
    driver::PairDistributions x = driver::compute_tbmd(*nucleus, r, all, k, P, k), y = driver::compute_tbmd(*nucleus, free, all, k, P, k);
    for (int type = 0; type < 3; type++) {
        x.grid[0].select(type);
        x.relative[0].select(type);
        y.relative[0].select(type);
        const lca::PairTable g = x.grid[0].table(), u = x.relative[0].table(), v = y.relative[0].table();
        const auto column = [&](const std::string& name) { return g.values[std::find(g.columns.begin(), g.columns.end(), name) - g.columns.begin()]; };
        const std::vector<double> mf = column("mf"), corr = column("corr"), three = column("3b"), total = column("total");
        std::vector<double> terms(mf.size()), split(mf.size());
        for (size_t c = 0; c < g.columns.size(); c++)
            for (size_t i = 0; i < mf.size(); i++) {
                if (std::find(lca::PairTerms::names().begin(), lca::PairTerms::names().end(), g.columns[c]) != lca::PairTerms::names().end()) terms[i] += g.values[c][i];
                if (g.columns[c].compare(0, 3, "3b[") == 0) split[i] += g.values[c][i];
            }
        for (size_t i = 0; i < mf.size(); i++) {
            CHECK_NEAR(terms[i], corr[i] + three[i], 1e-10);
            CHECK_NEAR(split[i], three[i], 1e-10);
            CHECK_NEAR(mf[i] + corr[i] + three[i], total[i], 1e-12);
        }
        CHECK(deviation(u.values[0], v.values[0]) < 1e-10);
        driver::PairRun none = r;
        none.settings = plain;
        std::vector<driver::PairCalculation> w = driver::compute_tbmd_td(*nucleus, none, all, k, P);
        w[0].select(type);
        CHECK(deviation(w[0].table().values[0], mf) < 1e-6);
    }
    // the four S, T of the measured pair add up to all pairs
    std::vector<driver::PairCalculation> spins = driver::compute_tbmd_td(*nucleus, r, {{0, 0}, {0, 1}, {1, 0}, {1, 1}}, k, P);
    x = driver::compute_tbmd(*nucleus, r, all, k, P, {});
    for (int type = 0; type < 3; type++) {
        x.grid[0].select(type);
        const lca::PairTable g = x.grid[0].table();
        const auto column = [](const lca::PairTable& t, const char* name) { return t.values[std::find(t.columns.begin(), t.columns.end(), name) - t.columns.begin()]; };
        for (const char* name : {"mf", "corr", "3b", "total"}) {
            std::vector<double> sum = column(g, name);
            const std::vector<double> whole = sum;
            for (driver::PairCalculation& c : spins) {
                c.select(type);
                const std::vector<double> part = column(c.table(), name);
                for (size_t i = 0; i < sum.size(); i++) sum[i] -= part[i];
            }
            for (size_t i = 0; i < sum.size(); i++) CHECK_NEAR(sum[i], 0., 1e-9 * std::fabs(whole[0]));
        }
    }
    // selections of the correlated pair add up to all pairs (not together with S, T of the measured pair: interference in the three-body part)
    const std::vector<lca::MeasuredPair> measured = {lca::MeasuredPair()};
    std::vector<driver::PairCalculation> parts[3];
    for (int S = -1; S < 2; S++) {
        r.sel.S = S;
        parts[S + 1] = driver::compute_tbmd_td(*nucleus, r, measured, k, P);
    }
    double difference = 0.;
    for (size_t m = 0; m < measured.size(); m++)
        for (int type = 0; type < 3; type++) {
            lca::PairTable x[3];
            for (int i = 0; i < 3; i++) {
                parts[i][m].select(type);
                x[i] = parts[i][m].table();
            }
            for (size_t c = 0; c < x[0].columns.size(); c++) {
                std::vector<double> sum(x[0].values[c].size(), 0.);
                for (int i = 1; i < 3; i++) {
                    const auto found = std::find(x[i].columns.begin(), x[i].columns.end(), x[0].columns[c]);
                    if (found != x[i].columns.end()) std::transform(sum.begin(), sum.end(), x[i].values[found - x[i].columns.begin()].begin(), sum.begin(), std::plus<double>());
                }
                difference = std::max(difference, deviation(sum, x[0].values[c]));
            }
        }
    std::printf("7Li, Woods-Saxon: S = 0 and S = 1 of the correlated pair add up to %.1e of the largest value of a column\n", difference);
    CHECK(difference < 1e-9);
    expect_error("deuteron", [&] {
        const std::unique_ptr<NucleusIso> deuteron = driver::make_nucleus({2, 1, "d"}, s);
        r.sel.S = 1;
        driver::compute_tbmd_td(*deuteron, r, all, k, P);
    });
}

/// Size of the error for selections: an oscillator corrected with the reference of a nu that is 7% too large, against the exact result
void wrong_reference(int A, int Z) {
    options::Settings s;
    const NucleusIso nucleus(paths::cache_dir(), paths::cache_dir(), A, Z);
    const std::vector<double> k = {0., 0.5, 1., 1.5, 2., 2.5, 3., 4.}, P = {0., 0.5, 1., 1.5};
    driver::PairRun r;
    r.normalised = true;
    r.triplets = false;
    const auto calculate = [&](double scale, bool cm, const driver::PairSelection& selection, const lca::MeasuredPair& measured = lca::MeasuredPair()) {
        driver::PairRun one = r;
        one.settings = s;
        one.settings.a *= scale;
        one.settings.b *= scale;
        one.settings.cm = cm;
        one.sel = selection;
        one.measured = measured;
        return driver::compute_tbmd_td(nucleus, one, k, P);
    };
    driver::PairSelection all, swave, pwave, triplet;
    swave.lA = swave.lB = 0;
    pwave.lA = pwave.lB = 1;
    triplet.S = 1;
    const auto make = [&](bool cm, const driver::PairSelection& x, const lca::MeasuredPair& m = lca::MeasuredPair()) { return std::make_unique<driver::PairCalculation>(calculate(1.07, cm, x, m)); };
    struct Case {
        const char* name;
        driver::PairSelection correlated;
        lca::MeasuredPair measured;
    };
    for (const Case& x : {Case{"l=0", swave, {}}, Case{"l=1", pwave, {}}, Case{"S=1", triplet, {}}, Case{"mS=1 mT=0", all, {1, 0}}, Case{"mS=0", all, {0, -1}}}) {
        driver::PairCalculation u = calculate(1., false, x.correlated, x.measured), exact = calculate(1., true, x.correlated, x.measured), whole = calculate(1., true, all), before = calculate(1., false, x.correlated, x.measured);
        u.moving = make(false, x.correlated, x.measured);
        u.at_rest = make(true, x.correlated, x.measured);
        u.all_moving = make(false, all);
        u.all_at_rest = make(true, all);
        for (const int type : {0, 2}) {
            for (driver::PairCalculation* c : {&u, &exact, &whole, &before}) c->select(type);
            const lca::PairTable a = u.table(), b = exact.table(), w = whole.table(), m = before.table();
            const size_t total = std::find(b.columns.begin(), b.columns.end(), "total") - b.columns.begin();
            double worst[2] = {}, was[2] = {}; // P = 0 and the other P, relative to all pairs at the same k and P
            for (size_t i = 0; i < b.values[total].size(); i++) {
                const int moving = i < k.size() ? 0 : 1; // all k for the first P come first
                worst[moving] = std::max(worst[moving], std::fabs(a.values[total][i] - b.values[total][i]) / w.values[total][i]);
                was[moving] = std::max(was[moving], std::fabs(m.values[total][i] - b.values[total][i]) / w.values[total][i]);
            }
            std::printf("A = %d, %s, %s: deviation from the exact result %.4f (P = 0), %.4f (P up to 1.5 fm^-1) of all pairs; with the motion %.3f, %.3f\n", A, x.name, type == 0 ? "pp" : "np", worst[0], worst[1], was[0], was[1]);
            CHECK(worst[0] < 0.1);
        }
    }
}

/// Second moments of the centre of mass: oscillator, also with open shells, and an independent projection
void moments() {
    // for the oscillator the centre of mass is in the state 0s, whatever the number of nucleons in the last shell
    for (const auto& AZ : std::vector<std::pair<int, int>>{{2, 1}, {3, 1}, {6, 2}, {7, 3}, {13, 6}, {16, 8}, {18, 8}, {27, 13}, {48, 20}, {108, 47}, {208, 82}})
        for (const int sign : {-1, 1}) {
            const lca::MeanField::Centre c = lca::MeanField().centre_of_mass(AZ.first, AZ.second, sign);
            for (const double x : {c.all, c.p, c.n}) CHECK_NEAR(x * AZ.first, 1.5, 1e-11);
        }
    // oscillator functions of another nu, with correlations, against the ordinary calculation with cm
    const int A = 7, Z = 3, shells = 2;
    options::Settings s;
    s.cm = true;
    const double nu = s.nu(A), nu2 = 1.07 * nu;
    options::Settings other = s;
    other.a = s.a * nu2 / nu;
    other.b = s.b * nu2 / nu;
    const std::vector<lca::MeanField::Expansion> f = scaled(shells, nu2, nu, 25);
    NucleusIso exact(paths::cache_dir(), paths::cache_dir(), A, Z);
    NucleusIso expanded(paths::cache_dir(), paths::cache_dir(), A, Z, std::make_shared<const lca::MeanField>(std::array<std::vector<lca::MeanField::Expansion>, 2>{{f, f}}, nu, "scaled"), 1e-13);
    const driver::Norms n1 = driver::compute_norms(exact, other), n2 = driver::compute_norms(expanded, s);
    const driver::Radii r1 = driver::compute_radii(exact, other, n1), r2 = driver::compute_radii(expanded, s, n2);
    CHECK_NEAR(r1.p.ipm, r2.p.ipm, 1e-7);
    CHECK_NEAR(r1.n.ipm, r2.n.ipm, 1e-7);
    CHECK_NEAR(r1.p.lca, r2.p.lca, 1e-4);
    CHECK_NEAR(r1.n.lca, r2.n.lca, 1e-4);
    const auto t1 = driver::compute_kinenergy(exact, other, n1), t2 = driver::compute_kinenergy(expanded, s, n2);
    for (int i = 0; i < 7; i++) {
        CHECK_NEAR(t1[i].ipm, t2[i].ipm, 1e-6 * t1[6].ipm);
        CHECK_NEAR(t1[i].lca, t2[i].lca, 1e-3 * t1[6].lca);
    }
}

/// 4He and 12C with Woods-Saxon functions: values of a separate calculation with the matrices of r, p and their products between the occupied states (script, not in the repository)
void moments_woods_saxon() {
    const double reference[2][4] = {{1.599368, 1.594353, 10.51428, 10.57655}, {2.362163, 2.332455, 15.67865, 16.06031}}; // r_p, r_n [fm], T_p, T_n [MeV]; 10 and 11 quanta, the default
    const int nuclei[2][2] = {{4, 2}, {12, 6}};
    for (int i = 0; i < 2; i++) {
        options::Settings s;
        s.cm = true;
        s.mean_field = options::MeanField::WoodsSaxon;
        const int A = nuclei[i][0], Z = nuclei[i][1];
        const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
        const driver::Norms norms = driver::compute_norms(*nucleus, s);
        const driver::Radii r = driver::compute_radii(*nucleus, s, norms);
        const auto T = driver::compute_kinenergy(*nucleus, s, norms);
        std::printf("A = %d: r_p %.4f r_n %.4f fm, T_p %.3f T_n %.3f MeV; LCA %.4f %.4f %.3f %.3f\n", A, r.p.ipm, r.n.ipm, T[4].ipm, T[5].ipm, r.p.lca, r.n.lca, T[4].lca, T[5].lca);
        CHECK_NEAR(r.p.ipm, reference[i][0], 2e-6);
        CHECK_NEAR(r.n.ipm, reference[i][1], 2e-6);
        CHECK_NEAR(T[4].ipm, reference[i][2], 2e-5);
        CHECK_NEAR(T[5].ipm, reference[i][3], 2e-5);
        CHECK_NEAR((Z * T[4].lca + (A - Z) * T[5].lca) / A, T[6].lca, 1e-10); // T - P^2/2AM
        CHECK_NEAR((Z * r.p.ipm * r.p.ipm + (A - Z) * r.n.ipm * r.n.ipm) / A, r.all.ipm * r.all.ipm, 1e-10);
    }
}
} // namespace

int main(int argc, char* argv[]) {
    paths::setup();
    const std::string part = argc > 1 ? argv[1] : "all";
    if (part == "all" || part == "oscillator4") other_parameter(4, 2, 16, 1e-5, false);
    if (part == "all" || part == "oscillator7") other_parameter(7, 3, 17, 1e-5, false);
    if (part == "all" || part == "selection4") other_parameter(4, 2, 16, 1e-5, true);
    if (part == "all" || part == "selection7") other_parameter(7, 3, 17, 1e-5, true);
    if (part == "all" || part == "woods-saxon") {
        projection();
        woods_saxon();
    }
    if (part == "all" || part == "reference") {
        wrong_reference(7, 3);
        wrong_reference(12, 6);
    }
    if (part == "all" || part == "moments") {
        moments();
        moments_woods_saxon();
    }
    return test_report();
}
