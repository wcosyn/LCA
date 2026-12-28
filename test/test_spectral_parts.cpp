// Test: the spectral function without the motion of the centre of mass for a mean field that is not an oscillator (lca::spectral_parts_at_rest)
// (1) Oscillator functions of another nu, expanded: every part and energy of the ordinary calculation with cm.
// (2) Woods-Saxon functions without correlations: strengths and momentum distributions of the shells of 12C, values of manual/checks/woods_saxon_spectral_checks.py.
// (3) Woods-Saxon functions with correlations: the integral over E is obmd with cm for both species, positive.
#include "check.h"
#include "correlation_functions.h"
#include "density_iso_ob3.h"
#include "driver.h"
#include "driver_steps.h"
#include "hole_energies.h"
#include "lca_error.h"
#include "mean_field.h"
#include "pair_waves.h"
#include "paths.h"
#include "shell.h"
#include "spectral_function.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

namespace {

typedef lca::SpectralFunction F;

F spectral(const NucleusIso& nucleus, NucleusIso& same, const options::Settings& s, const std::vector<double>& p, double step, int bins) {
    const int A = nucleus.getA(), Z = nucleus.getZ();
    return F(nucleus, s, driver::compute_norms(same, s).total, lca::HoleEnergies::standard(A, Z, options::Settings().nu(A)), p, step, bins);
}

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

/// (1)
void other_parameter(int A, int Z) {
    options::Settings s, t;
    t.cm = s.cm = true;
    s.a *= 1.06;
    s.b *= 1.06;
    const std::vector<lca::MeanField::Expansion> f = scaled(2, t.nu(A), s.nu(A), 17);
    NucleusIso a(paths::cache_dir(), paths::cache_dir(), A, Z, std::make_shared<const lca::MeanField>(std::array<std::vector<lca::MeanField::Expansion>, 2>{{f, f}}, s.nu(A), "scaled"), 1e-13);
    NucleusIso b(paths::cache_dir(), paths::cache_dir(), A, Z);
    const std::vector<double> p = {0., 0.6, 1.4, 2.3, 3.1};
    const int bins = 120;
    const F x = spectral(a, a, s, p, 5., bins), y = spectral(b, b, t, p, 5., bins);
    double worst = 0.;
    for (int species = 0; species < 2; species++) {
        const F::Species &u = x.species(species), &v = y.species(species);
        for (size_t ip = 0; ip < p.size(); ip++) {
            const auto compare = [&](const std::vector<double>& g, const std::vector<double>& h) {
                for (int i = 0; i < bins; i++) worst = std::max(worst, std::fabs(g[ip * bins + i] - h[ip * bins + i]) * 5. / v.n[ip]); // relative to n(p)
            };
            for (size_t shell = 0; shell < v.one.size(); shell++) compare(u.one[shell], v.one[shell]);
            for (int which = 0; which < 2; which++) compare(u.two[which], v.two[which]);
        }
    }
    std::printf("A = %d, Z = %d: largest deviation of a part in a bin %.1e of n(p)\n", A, Z, worst);
    CHECK(worst < 1e-4);
}

/// (2)
void shells() {
    options::Settings s;
    s.cm = true;
    s.mean_field = options::MeanField::WoodsSaxon;
    s.corr = options::Correlations(false, false, false);
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus({12, 6, "C12"}, s);
    std::vector<double> p;
    for (int i = 0; i <= 60; i++) p.push_back(0.05 * i);
    const int bins = 60;
    const F f = spectral(*nucleus, *nucleus, s, p, 5., bins);
    const double exact[2][3] = {{8.804, 0.9969, 0.03270}, {13.32, 4.654, 0.3383}}; // [shell], 0.5, 1 and 1.5 fm^-1
    const double number[2] = {1.6358, 4.3531};
    for (int shell = 0; shell < 2; shell++) {
        std::vector<double> n(p.size(), 0.);
        double sum = 0.;
        for (size_t ip = 0; ip < p.size(); ip++) {
            for (int i = 0; i < bins; i++) n[ip] += 5. * f.species(0).one[shell][ip * bins + i];
            sum += 0.05 * p[ip] * p[ip] * n[ip];
        }
        std::printf("12C, %s: %.4f protons, n(p) divided by the exact one %.4f %.4f %.4f\n", Shell::shells[shell].name().c_str(), sum, n[10] / exact[shell][0], n[20] / exact[shell][1], n[30] / exact[shell][2]);
        CHECK_NEAR(sum, number[shell], 0.03); // the strengths are those of the oscillator (0.3%), then the sum is made exact
        for (int i = 0; i < 3; i++) CHECK_NEAR(n[10 * (i + 1)] / exact[shell][i], 1., 0.03);
    }
}

/// (3)
void sums(int A, int Z) {
    options::Settings s;
    s.cm = true;
    s.mean_field = options::MeanField::WoodsSaxon;
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus({A, Z, "x"}, s);
    const std::vector<double> p = {0., 0.8, 1.7, 2.6};
    const int bins = 400;
    const F f = spectral(*nucleus, *nucleus, s, p, 5., bins);
    const lca::ObDistribution obmd = density_iso_ob3(nucleus.get(), driver::compute_norms(*nucleus, s).total, s).compute(p);
    for (int t = 0; t < 2; t++)
        for (size_t ip = 0; ip < p.size(); ip++) {
            CHECK_NEAR(f.integral(t, ip), obmd.values[4 + t][lca::ObDistribution::TOTAL][ip], 1e-4 * f.species(t).n[ip]);
            double lowest = 0.;
            for (int i = 0; i < bins; i++) lowest = std::min({lowest, f.species(t).one_hole(ip, i, bins), f.species(t).two[0][ip * bins + i], f.species(t).two[1][ip * bins + i]});
            CHECK(lowest > -1e-6 * f.species(t).n[ip]);
        }
}

} // namespace

int main() {
    paths::setup();
    other_parameter(7, 3);
    shells();
    sums(7, 3);
    options::Settings s;
    s.cm = true;
    s.mean_field = options::MeanField::WoodsSaxon;
    const std::unique_ptr<NucleusIso> deuteron = driver::make_nucleus({2, 1, "d"}, s);
    bool thrown = false;
    try {
        F(*deuteron, s, IsoMatrixElement(1., 1., 1., 1.), lca::HoleEnergies(), {1.}, 1., 10);
    } catch (const lca::Error&) {
        thrown = true;
    }
    CHECK(thrown);
    return test_report();
}
