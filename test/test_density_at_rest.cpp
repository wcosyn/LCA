// Test [momentum]: densities and momentum distributions relative to the centre of mass for a mean field that is not an oscillator (lca::DensityAtRest, density_iso_ob3::compute_density() and
// compute() with cm)
// (1) Form factors: Gaussian factor for the oscillator with closed and open shells, a separate calculation with Woods-Saxon functions, radii from the second moments.
// (2) Oscillator functions of another nu, expanded: all channels and columns against the ordinary calculation with cm.
// (3) Woods-Saxon functions with correlations: norms, radii, charge radius, sums of columns.
// (4) n(p): values of a separate calculation, norm and kinetic energy, large momenta. (Expanded oscillator functions: test_cm_reference.)
#include "check.h"
#include "correlation_functions.h"
#include "density_at_rest.h"
#include "density_iso_ob3.h"
#include "driver.h"
#include "driver_steps.h"
#include "lca_error.h"
#include "mean_field.h"
#include "oscillator_reference.h"
#include "paths.h"
#include "shell.h"
#include "sphbessel.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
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

/// Mean-field density of a species for one nucleon, with the motion
double moving_density(const lca::MeanField& field, int A, int Z, int t, double nu, double r) {
    const IsoMatrixElement x = field.sum_over_pairs(A, Z, [&](const lca::MeanField::Expansion& c, int l) {
        const double value = lca::radial_function(c, l, nu, r);
        return value * value;
    });
    return x.getValue(2 + t) / (Z * (A - Z)); // np pairs: every proton as often as there are neutrons
}

/// (1)
void form_factors() {
    // deuteron, open and closed shells, nodes, both species different
    for (const auto& AZ : std::vector<std::pair<int, int>>{{2, 1}, {4, 2}, {7, 3}, {13, 6}, {17, 8}, {27, 13}, {48, 20}, {90, 40}, {208, 82}}) {
        const int A = AZ.first, Z = AZ.second;
        const double nu = options::Settings().nu(A);
        const lca::MeanField oscillator;
        const lca::DensityAtRest rest(oscillator, A, Z, nu);
        const lca::Nodes r = lca::gauss_legendre(160, 0., 13. / std::sqrt(nu));
        for (int t = 0; t < 2; t++) {
            std::vector<double> rho;
            for (double x : r.x) rho.push_back(moving_density(oscillator, A, Z, t, nu, x));
            double worst = 0.;
            for (size_t i = 0; i < rest.q().size() && rest.q()[i] < 6. * std::sqrt(nu); i += 9) {
                double F = 0.;
                for (size_t k = 0; k < r.x.size(); k++) F += r.w[k] * r.x[k] * r.x[k] * rho[k] * lca::sph_bessel_jl(0, rest.q()[i] * r.x[k]);
                worst = std::max(worst, std::fabs(rest.form_factor(lca::Species(t))[i] - F * std::exp(rest.q()[i] * rest.q()[i] / (4. * A * nu))));
            }
            CHECK(worst < 1e-11);
        }
    }
    // Woods-Saxon functions: values of manual/checks/woods_saxon_density_checks.py (form_factor(), average over P) at q = 0.5, 1.5, 3 fm^-1
    const double reference[2][2][3] = {{{0.8992987855, 0.3954554083, 0.0307950868}, {0.8998866890, 0.3974665208, 0.0312627229}},
                                        {{0.7913654430, 0.0903332635, -0.0081618270}, {0.7959408166, 0.0964681704, -0.0086892415}}};
    const int nuclei[2][2] = {{4, 2}, {12, 6}};
    for (int i = 0; i < 2; i++) {
        options::Settings s;
        s.mean_field = options::MeanField::WoodsSaxon;
        const int A = nuclei[i][0], Z = nuclei[i][1];
        const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
        const lca::DensityAtRest rest(nucleus->mean_field(), A, Z, s.nu(A));
        const lca::Nodes r = lca::gauss_legendre(200, 0., 20.);
        for (int t = 0; t < 2; t++)
            for (int k = 0; k < 3; k++) {
                const double q[3] = {0.5, 1.5, 3.};
                double F = 0.;
                for (size_t j = 0; j < r.x.size(); j++) F += r.w[j] * r.x[j] * r.x[j] * rest.density(lca::Species(t), r.x[j]) * lca::sph_bessel_jl(0, q[k] * r.x[j]);
                CHECK_NEAR(F, reference[i][t][k], 1e-7);
            }
    }
    // open shells and different species: second moments
    options::Settings s;
    s.mean_field = options::MeanField::WoodsSaxon;
    for (const auto& AZ : std::vector<std::pair<int, int>>{{3, 1}, {13, 6}, {27, 13}, {48, 20}}) {
        const int A = AZ.first, Z = AZ.second, N = A - Z;
        const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
        const lca::MeanField& field = nucleus->mean_field();
        const lca::DensityAtRest rest(field, A, Z, field.nu());
        const lca::Nodes r = lca::gauss_legendre(200, 0., 25.);
        const IsoMatrixElement moving = field.sum_over_pairs(A, Z, [](const lca::MeanField::Expansion& c, int l) { return lca::mean_square(c, l, -1); });
        const lca::MeanField::Centre centre = field.centre_of_mass(A, Z, -1);
        for (int t = 0; t < 2; t++) {
            double norm = 0., square = 0.;
            for (size_t k = 0; k < r.x.size(); k++) {
                const double x = r.w[k] * r.x[k] * r.x[k] * rest.density(lca::Species(t), r.x[k]);
                norm += x;
                square += x * r.x[k] * r.x[k];
            }
            CHECK_NEAR(norm, 1., 1e-10);
            CHECK_NEAR(square, (moving.getValue(2 + t) / (N * Z) - (t == 0 ? centre.p : centre.n)) / field.nu(), 1e-8);
        }
    }
}

/// (2)
void other_parameter(int A, int Z) {
    options::Settings s, t;
    t.cm = s.cm = true;
    s.a *= 1.06;
    s.b *= 1.06;
    const std::vector<lca::MeanField::Expansion> f = scaled(2, t.nu(A), s.nu(A), 17);
    NucleusIso a(paths::cache_dir(), paths::cache_dir(), A, Z, std::make_shared<const lca::MeanField>(std::array<std::vector<lca::MeanField::Expansion>, 2>{{f, f}}, s.nu(A), "scaled"), 1e-13);
    NucleusIso b(paths::cache_dir(), paths::cache_dir(), A, Z);
    const std::vector<double> r = {0., 0.7, 1.5, 2.6, 4.};
    const D x = density_iso_ob3(&a, driver::compute_norms(a, s).total, s).compute_density(r), y = density_iso_ob3(&b, driver::compute_norms(b, t).total, t).compute_density(r);
    double worst = 0.;
    for (int channel = 0; channel < D::CHANNELS; channel++)
        for (int column = 0; column < D::COLUMNS; column++)
            for (size_t i = 0; i < r.size(); i++) worst = std::max(worst, std::fabs(x.values[channel][column][i] - y.values[channel][column][i]) / y.values[channel][D::TOTAL][0]);
    std::printf("A = %d, Z = %d: largest deviation %.1e of rho(0)\n", A, Z, worst);
    CHECK(worst < 1e-5);
}

/// (3)
void woods_saxon(int A, int Z) {
    options::Settings s;
    s.cm = true;
    s.mean_field = options::MeanField::WoodsSaxon;
    const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
    const driver::Norms norms = driver::compute_norms(*nucleus, s);
    const lca::Nodes r = lca::gauss_legendre(100, 0., 18.);
    const D n = density_iso_ob3(nucleus.get(), norms.total, s).compute_density(r.x);
    const driver::Radii radii = driver::compute_radii(*nucleus, s, norms);
    const auto moments = [&](const std::vector<double>& column, double& norm) {
        double square = 0.;
        norm = 0.;
        for (size_t i = 0; i < r.x.size(); i++) {
            norm += r.w[i] * r.x[i] * r.x[i] * column[i];
            square += r.w[i] * std::pow(r.x[i], 4) * column[i];
        }
        return std::sqrt(square / norm);
    };
    const int nucleons[3] = {Z, A - Z, A};
    const driver::Radii::Species reference[3] = {radii.p, radii.n, radii.all};
    for (int species = 0; species < 3; species++) {
        double norm;
        CHECK_NEAR(moments(n.values[4 + species][D::TOTAL], norm), reference[species].lca, 1e-6);
        CHECK_NEAR(norm, nucleons[species], 1e-7);
    }
    double norm;
    CHECK_NEAR(moments(n.values[2][D::MF], norm), radii.p.ipm, 1e-7);
    for (int channel = 0; channel < D::CHANNELS; channel++)
        for (size_t i = 0; i < r.x.size(); i++) {
            double parts = 0.;
            for (int c = D::CENTRAL; c < D::COLUMNS; c++) parts += n.values[channel][c][i];
            CHECK_NEAR(parts, n.values[channel][D::CORR][i], 1e-12);
            CHECK_NEAR(n.values[channel][D::MF][i] + n.values[channel][D::CORR][i], n.values[channel][D::TOTAL][i], 1e-12);
        }
    const driver::ChargeDensity charge = driver::compute_charge(*nucleus, s, norms, r.x);
    CHECK_NEAR(moments(charge.values[D::TOTAL], norm), charge.lca, 1e-5);
    CHECK_NEAR(norm, Z, 1e-6);
    // any order of the radii that is ascending, single values
    const D one = density_iso_ob3(nucleus.get(), norms.total, s).compute_density({r.x[20]});
    CHECK_NEAR(one.values[4][D::TOTAL][0], n.values[4][D::TOTAL][20], 1e-9);
}

/// (4) Mean field: int p^2 n dp = 1 for the protons at p = 0, 1, 2 fm^-1, from manual/checks/woods_saxon_cm_checks.py
void momentum_mean_field(int A, int Z, const std::vector<double>& reference) {
    options::Settings s;
    s.mean_field = options::MeanField::WoodsSaxon;
    const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
    const lca::DensityAtRest rest(nucleus->mean_field(), A, Z, s.nu(A), lca::Space::Momentum);
    for (size_t i = 0; i < reference.size(); i++) CHECK_NEAR(rest.density(lca::Species::Proton, double(i)), reference[i], 1e-7);
}

/// (4)
void momentum(int A, int Z) {
    options::Settings s;
    s.cm = true;
    s.mean_field = options::MeanField::WoodsSaxon;
    const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
    const driver::Norms norms = driver::compute_norms(*nucleus, s);
    const std::array<driver::KineticEnergy, 7> energy = driver::compute_kinenergy(*nucleus, s, norms);
    const lca::Nodes p = lca::gauss_legendre(160, 0., options::Grid::K_LIMIT);
    const D n = density_iso_ob3(nucleus.get(), norms.total, s).compute(p.x);
    const int nucleons[2] = {Z, A - Z};
    for (int species = 0; species < 2; species++)
        for (const bool ipm : {true, false}) {
            const std::vector<double>& column = n.values[4 + species][ipm ? D::MF : D::TOTAL];
            double norm = 0., square = 0.;
            for (size_t i = 0; i < p.x.size(); i++) {
                norm += p.w[i] * std::pow(p.x[i], 2) * column[i];
                square += p.w[i] * std::pow(p.x[i], 4) * column[i];
            }
            const double T = 20.7498 * square / norm, t = ipm ? energy[4 + species].ipm : energy[4 + species].lca;
            std::printf("A = %d, Z = %d, species %d, %s: norm %.7f, T %.5f and %.5f MeV\n", A, Z, species, ipm ? "IPM" : "LCA", norm, T, t);
            CHECK_NEAR(T, t, ipm ? 1e-5 : 3e-4); // the correlated part above 20 fm^-1 is missing
            if (!ipm) CHECK_NEAR(norm, nucleons[species], 1e-6);
        }
    // large p: the change is that of the oscillator with the same radius, except near the minimum of n(p) at 7.3 fm^-1, where a small shift is a large relative change
    const lca::OscillatorReference reference(*nucleus, s);
    const IsoMatrixElement total = driver::compute_norms(*reference.nucleus, reference.settings).total;
    const D h = density_iso_ob3(reference.nucleus.get(), total, reference.with(false)).compute(p.x), h_rest = density_iso_ob3(reference.nucleus.get(), total, reference.with(true)).compute(p.x);
    s.cm = false;
    const D moving = density_iso_ob3(nucleus.get(), norms.total, s).compute(p.x);
    double worst = 0., minimum = 0.;
    for (size_t i = 0; i < p.x.size(); i++)
        if (p.x[i] > 5. && p.x[i] < 16.) {
            double& largest = p.x[i] > 6.4 && p.x[i] < 8.2 ? minimum : worst;
            largest = std::max(largest, std::fabs(n.values[4][D::TOTAL][i] / moving.values[4][D::TOTAL][i] / (h_rest.values[4][D::TOTAL][i] / h.values[4][D::TOTAL][i]) - 1.));
        }
    std::printf("A = %d: change of the tail differs from that of the oscillator by %.4f, near the minimum %.4f\n", A, worst, minimum);
    CHECK(worst < 0.01);
    CHECK(minimum < 0.15);
}
} // namespace

int main(int argc, char* argv[]) {
    paths::setup();
    if (argc > 1 && std::string(argv[1]) == "momentum") {
        momentum_mean_field(4, 2, {13.11990835, 0.55770177, 0.00034424});
        momentum_mean_field(12, 6, {3.23645108, 0.94430666, 0.00096870});
        momentum(4, 2);
        momentum(7, 3);
        return test_report();
    }
    form_factors();
    other_parameter(4, 2);
    other_parameter(7, 3);
    woods_saxon(4, 2);
    woods_saxon(7, 3);
    options::Settings s;
    s.cm = true;
    s.mean_field = options::MeanField::WoodsSaxon;
    const auto deuteron = driver::make_nucleus({2, 1, "d"}, s);
    bool thrown = false;
    try {
        density_iso_ob3(deuteron.get(), driver::compute_norms(*deuteron, s).total, s).compute_density({0., 1.});
    } catch (const lca::Error&) {
        thrown = true;
    }
    CHECK(thrown);
    thrown = false;
    try {
        density_iso_ob3(deuteron.get(), driver::compute_norms(*deuteron, s).total, s).compute({0., 1.});
    } catch (const lca::Error&) {
        thrown = true;
    }
    CHECK(thrown);
    return test_report();
}
