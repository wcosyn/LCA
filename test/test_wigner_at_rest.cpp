// Test: Wigner distribution without the motion of the centre of mass for a mean field that is not an oscillator (lca::WignerAtRest, wigner_iso_ob3 with cm)
// mean-field: (1) oscillator, closed and open shells: the Gaussian factor of lca::WignerDensity; (2) Woods-Saxon functions: the Fourier transform at three points against
//     manual/checks/woods_saxon_density_checks.py; the integrals over r and p against lca::DensityAtRest; finer rules.
// oscillator: oscillator functions of another nu, expanded: all channels and columns against the ordinary calculation, also for a selection of pair states.
// vmc, hardcore, selections: Woods-Saxon functions with correlations, the integrals over r and p are obmd and obdens for every channel and column; selections add up.
#include "check.h"
#include "density_at_rest.h"
#include "density_iso_ob3.h"
#include "driver.h"
#include "driver_steps.h"
#include "lca_error.h"
#include "mean_field.h"
#include "paths.h"
#include "shell.h"
#include "wigner_at_rest.h"
#include "wigner_density.h"
#include "wigner_iso_ob3.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace {

typedef lca::ObDistribution D;
const lca::Species SPECIES[2] = {lca::Species::Proton, lca::Species::Neutron};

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

options::Settings woods_saxon() {
    options::Settings s;
    s.cm = true;
    s.mean_field = options::MeanField::WoodsSaxon;
    return s;
}

/// (1)
void gaussian_factor(int A, int Z) {
    const options::Settings s;
    const double nu = s.nu(A);
    NucleusIso nucleus(paths::cache_dir(), paths::cache_dir(), A, Z);
    const std::vector<double> p = {0., 0.4, 1.1, 2.3, 4.}, r = {0., 0.8, 2.1, 4., 7.};
    const lca::WignerDensity reference(nucleus.projected_links(), s, nu, p, r, lca::StateSelection(), 1., A);
    const lca::WignerAtRest rest(lca::MeanField(), A, Z, nu, p, r, nu);
    double worst = 0.;
    for (size_t i = 0; i < p.size(); i++)
        for (size_t j = 0; j < r.size(); j++)
            for (int t = 0; t < 2; t++) worst = std::max(worst, std::fabs(rest.at_rest(SPECIES[t], i, j) - reference.mean_field(i, j).getValue(2 + t) / (Z * (A - Z))));
    std::printf("A = %d, Z = %d, oscillator: %.1e\n", A, Z, worst);
    CHECK(worst < 1e-11);
}

/// (2)
void separate_values() {
    const double points[3][3] = {{1.1, 0.8, 0.3}, {2.5, 1.4, 0.7}, {3., 0.5, -0.9}}; // x, y, cosine
    const double reference[2][3][2] = {{{0.6881662946, 0.6888814743}, {0.2527543447, 0.2532296943}, {0.4234065317, 0.4218619383}},
                                       {{0.4599796607, 0.4652034819}, {0.0262832404, 0.0278886967}, {0.2198158739, 0.2140612888}}};
    for (int i = 0; i < 2; i++) {
        const int A = i == 0 ? 4 : 12;
        const options::Settings s = woods_saxon();
        const auto nucleus = driver::make_nucleus({A, A / 2, "x"}, s);
        for (int k = 0; k < 3; k++) {
            const std::array<double, 2> F = lca::WignerAtRest::form_factor(nucleus->mean_field(), A, A / 2, s.nu(A), points[k][0], points[k][1], points[k][2]);
            for (int t = 0; t < 2; t++) CHECK_NEAR(F[t], reference[i][k][t], 2e-10);
        }
    }
}

void marginals(int A, int Z) {
    const options::Settings s = woods_saxon();
    const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
    const lca::MeanField& field = nucleus->mean_field();
    const double nu = field.nu();
    const lca::Nodes rule = lca::gauss_legendre(120, 0., 20.);
    const std::vector<double> p = {0., 0.5, 1.2, 2.}, r = {0., 1., 2.5, 5.};
    const lca::WignerAtRest a(field, A, Z, nu, p, rule.x, 0.95 * nu), b(field, A, Z, nu, rule.x, r, 0.95 * nu), c(field, A, Z, nu, p, r, 0.95 * nu), fine(field, A, Z, nu, p, r, 0.95 * nu, 1.5);
    const lca::DensityAtRest n(field, A, Z, nu, lca::Space::Momentum), rho(field, A, Z, nu);
    double worst = 0., rules = 0.;
    for (int t = 0; t < 2; t++)
        for (size_t i = 0; i < p.size(); i++) {
            double over_r = 0., over_p = 0.;
            for (size_t j = 0; j < rule.x.size(); j++) {
                const double w = rule.w[j] * rule.x[j] * rule.x[j];
                over_r += w * a.at_rest(SPECIES[t], i, j);
                over_p += w * b.at_rest(SPECIES[t], j, i);
            }
            worst = std::max({worst, std::fabs(over_r / n.density(SPECIES[t], p[i]) - 1.), std::fabs(over_p / rho.density(SPECIES[t], r[i]) - 1.)});
            for (size_t j = 0; j < r.size(); j++)
                rules = std::max({rules, std::fabs(c.at_rest(SPECIES[t], i, j) - fine.at_rest(SPECIES[t], i, j)), std::fabs(c.bounded(SPECIES[t], i, j) - fine.bounded(SPECIES[t], i, j))});
        }
    std::printf("A = %d, Z = %d, Woods-Saxon: integrals vs DensityAtRest %.1e, finer rules %.1e\n", A, Z, worst, rules);
    CHECK(worst < 1e-7);
    CHECK(rules < 1e-7);
}

/// A distribution, for a selection of pair states
D wigner(NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& p, const std::vector<double>& r, const lca::StateSelection& selection = lca::StateSelection()) {
    wigner_iso_ob3 w(&nucleus, driver::compute_norms(nucleus, s).total, s);
    if (selection.any()) w.select(selection);
    return w.compute(p, r);
}

lca::StateSelection select(int S) {
    lca::StateSelection x;
    x.S = S;
    return x;
}

/// Largest difference relative to the largest value of the channel
double worst(const D& a, const D& b, const D& scale) {
    double result = 0.;
    for (int channel = 0; channel < D::CHANNELS; channel++)
        for (int column = 0; column < D::COLUMNS; column++) {
            double largest = 0.;
            for (double x : scale.values[channel][D::TOTAL]) largest = std::max(largest, std::fabs(x));
            for (size_t i = 0; i < a.values[channel][column].size(); i++) result = std::max(result, std::fabs(a.values[channel][column][i] - b.values[channel][column][i]) / largest);
        }
    return result;
}

void other_parameter(int A, int Z) {
    options::Settings s, t;
    t.cm = s.cm = true;
    s.a *= 1.06;
    s.b *= 1.06;
    const std::vector<lca::MeanField::Expansion> f = scaled(2, t.nu(A), s.nu(A), 13);
    NucleusIso a(paths::cache_dir(), paths::cache_dir(), A, Z, std::make_shared<const lca::MeanField>(std::array<std::vector<lca::MeanField::Expansion>, 2>{{f, f}}, s.nu(A), "scaled"), 1e-13);
    NucleusIso b(paths::cache_dir(), paths::cache_dir(), A, Z);
    const std::vector<double> p = {0., 0.6, 1.3, 2.4, 4.}, r = {0., 0.7, 1.6, 3.};
    const D whole = wigner(b, t, p, r);
    const double all = worst(wigner(a, s, p, r), whole, whole), selected = worst(wigner(a, s, p, r, select(1)), wigner(b, t, p, r, select(1)), whole);
    std::printf("A = %d, Z = %d, expanded oscillator functions: %.1e of the maximum, S = 1 %.1e\n", A, Z, all, selected);
    CHECK(all < 1e-6);
    CHECK(selected < 1e-6);
}

/// Integrals over r and p, Woods-Saxon functions with correlations
void correlated(int A, int Z, options::Central central) {
    options::Settings s = woods_saxon();
    s.central = central;
    s.quanta = 9; // time
    const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
    const IsoMatrixElement norm = driver::compute_norms(*nucleus, s).total;
    const lca::Nodes rule = lca::gauss_legendre(70, 0., 18.);
    const std::vector<double> p = {0., 0.5, 1.2, 2.2, 4.}, r = {0., 1., 2., 3.5, 6.};
    const D a = wigner(*nucleus, s, p, rule.x), b = wigner(*nucleus, s, rule.x, r);
    density_iso_ob3 one_body(nucleus.get(), norm, s);
    const D n = one_body.compute(p), rho = one_body.compute_density(r);
    double difference[2] = {0., 0.};
    for (int channel = 0; channel < 4; channel++)
        for (int column = 0; column < D::COLUMNS; column++) {
            const double factor = column == D::MF ? 1. / norm.getValue(channel) : 1.; // the files have the mean field without the norm
            for (size_t i = 0; i < p.size(); i++) {
                double over_r = 0., over_p = 0.;
                for (size_t j = 0; j < rule.x.size(); j++) {
                    const double w = factor * rule.w[j] * rule.x[j] * rule.x[j];
                    over_r += w * a.values[channel][column][i * rule.x.size() + j];
                    over_p += w * b.values[channel][column][j * r.size() + i];
                }
                difference[0] = std::max(difference[0], std::fabs(over_r - n.values[channel][column][i]) / n.values[channel][D::TOTAL][0]);
                difference[1] = std::max(difference[1], std::fabs(over_p - rho.values[channel][column][i]) / rho.values[channel][D::TOTAL][0]);
            }
        }
    std::printf("A = %d, Z = %d, Woods-Saxon with correlations: integral over r vs obmd %.1e, over p vs obdens %.1e of the maximum\n", A, Z, difference[0], difference[1]);
    CHECK(difference[0] < 1e-6);
    CHECK(difference[1] < 1e-5);
}

void selections(int A, int Z) {
    options::Settings s = woods_saxon();
    s.quanta = 9; // time
    const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
    const std::vector<double> p = {0., 0.6, 1.3, 2.4}, r = {0., 0.7, 1.6, 3.};
    const D whole = wigner(*nucleus, s, p, r), one = wigner(*nucleus, s, p, r, select(1));
    D sum = wigner(*nucleus, s, p, r, select(0));
    for (int channel = 0; channel < D::CHANNELS; channel++)
        for (int column = 0; column < D::COLUMNS; column++)
            for (size_t i = 0; i < sum.values[channel][column].size(); i++) sum.values[channel][column][i] += one.values[channel][column][i];
    const double mean_field = worst(sum, whole, whole);
    for (int channel = 0; channel < D::CHANNELS; channel++) // the correlated terms alone
        for (int column : {int(D::MF), int(D::TOTAL)}) sum.values[channel][column] = whole.values[channel][column];
    const double correlated = worst(sum, whole, whole);
    std::printf("A = %d, Z = %d, S = 0 and S = 1: mean field %.1e, correlated terms %.1e of the maximum\n", A, Z, mean_field, correlated);
    CHECK(mean_field < 3e-3); // small links of the mean field are left out in a selection
    CHECK(correlated < 1e-9);
}

} // namespace

int main(int argc, char** argv) {
    paths::setup();
    const std::string part = argc > 1 ? argv[1] : "mean-field";
    if (part == "mean-field") {
        for (const auto& AZ : std::vector<std::pair<int, int>>{{4, 2}, {7, 3}, {13, 6}, {17, 8}, {27, 13}, {48, 20}, {90, 40}}) gaussian_factor(AZ.first, AZ.second);
        separate_values();
        marginals(4, 2);
        marginals(13, 6);
        marginals(27, 13); // two open shells
        const auto deuteron = driver::make_nucleus({2, 1, "d"}, woods_saxon());
        bool thrown = false;
        try {
            wigner(*deuteron, woods_saxon(), {0.}, {0.});
        } catch (const lca::Error&) {
            thrown = true;
        }
        CHECK(thrown);
    } else if (part == "oscillator") {
        other_parameter(4, 2);
        other_parameter(7, 3);
    } else if (part == "vmc") {
        correlated(4, 2, options::Central::VMC);
    } else if (part == "hardcore") {
        correlated(7, 3, options::Central::HardCore);
    } else {
        selections(7, 3);
    }
    return test_report();
}
