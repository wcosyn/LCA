// Test: the motion of the centre of mass removed (options::Settings::cm) and the charge density
// (1) deuteron: the distributions in the c.m. system are the squares of the correlated relative wave function, no other integral is needed. The
//     correlation functions have a kink at distance 0. Without the c.m. nothing limits its Fourier transform for A = 2, so the density converges slowly; not for A > 2, see finer();
// (2) 4He: closed forms of the mean field; the shells are filled in the order of the oscillator energy, the condition for a c.m. in the state 0s;
// (3) moments of n(p) and rho(r) of every isospin channel and part against the operators for the kinetic energy and the radius, with and without the correction;
// (4) charge density: Z, charge radius, form factors at small q; (5) selections of pair states;
// (6) what is refused.
#include "check.h"
#include "correlation_functions.h"
#include "density_iso_ob3.h"
#include "driver.h"
#include "driver_steps.h"
#include "form_factors.h"
#include "lca_error.h"
#include "one_body_density.h"
#include "pair_waves.h"
#include "shell.h"
#include "tensor_me.h"
#include <functional>
#include <unistd.h>
#include "wavefunctionp.h"
#include "wigner_iso_ob3.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {

typedef lca::ObDistribution D;

options::Settings settings(options::Central central) {
    options::Settings s;
    s.central = central;
    s.cm = true;
    return s;
}

/// (1)
void deuteron(options::Central central) {
    const options::Settings s = settings(central);
    NucleusIso nucleus(DATA_MOSH_DIR, ".", 2, 1);
    const double nu = s.nu(2);
    const driver::Norms norms = driver::compute_norms(nucleus, s);
    density_iso_ob3 density(&nucleus, norms.total, s);
    const std::vector<double> points = {0., 0.4, 1.1, 1.9, 3.2, 4.5};
    const D n = density.compute(points), rho = density.compute_density(points);
    const WavefunctionP wf(central, nu);
    const auto hole = central == options::Central::HardCore ? lca::min_central_fit_Hard : lca::min_central_fit_VMC;
    double tensor = 0.;
    CHECK(lca::tensor_me(2, 0, 1, 1, 0, tensor));
    double worst[2] = {};
    for (size_t i = 0; i < points.size(); i++) {
        const double x = M_SQRT2 * points[i], R = lca::uncorrelatedradialwf(0, 0, x, nu); // l+S+T odd: the spin-isospin operator is -3 for S = 0 and 1
        const double s_p = wf.bare.get(0, 0, 0, x) + wf.central.get(0, 0, 0, x) - 3. * wf.spinisospin.get(0, 0, 0, x), d_p = tensor * wf.tensor.get(0, 0, 2, x);
        const double s_r = R * (1. + hole(x) - 3. * lca::spinisospin_fit(x)), d_r = tensor * R * lca::tensor_fit(x);
        const double norm = norms.total.getValue(2), all = 2. * M_SQRT2 / norm;
        const double expected[2] = {all * (s_p * s_p + 0.75 * d_p * d_p), all * (s_r * s_r + 0.75 * d_r * d_r)};
        for (int channel = 2; channel < 4; channel++) {
            CHECK_NEAR(n.values[channel][D::TOTAL][i], expected[0], 1e-9 * n.values[channel][D::TOTAL][0]);
            CHECK_NEAR(rho.values[channel][D::TOTAL][i], expected[1], (central == options::Central::HardCore ? 5e-3 : 1e-3) * rho.values[channel][D::MF][0]); // see (1)
            worst[0] = std::max(worst[0], std::fabs(n.values[channel][D::TOTAL][i] - expected[0]) / n.values[channel][D::TOTAL][0]);
            worst[1] = std::max(worst[1], std::fabs(rho.values[channel][D::TOTAL][i] - expected[1]) / rho.values[channel][D::MF][0]);
        }
    }
    std::printf("deuteron vs relative wave function: deviation of n(p) %.1e, rho(r) %.1e of the maximum\n", worst[0], worst[1]);
}

/// The integration rules for light nuclei: only a weak Gaussian is left
void finer(int A, int Z) {
    const options::Settings s = settings(options::Central::HardCore);
    NucleusIso nucleus(DATA_MOSH_DIR, ".", A, Z);
    const std::vector<double> points = {0., 0.5, 1.5, 3., 5.};
    double worst = 0.;
    for (const lca::Space space : {lca::Space::Momentum, lca::Space::Coordinate}) {
        const lca::OneBodyDensity standard(nucleus.projected_links(), s, s.nu(A), points, lca::StateSelection(), 1., space, A), fine(nucleus.projected_links(), s, s.nu(A), points, lca::StateSelection(), 1.5, space, A);
        for (size_t i = 0; i < points.size(); i++)
            for (int t = 0; t < lca::OneBodyDensity::TERMS; t++) {
                const double difference = std::fabs(standard.terms(i)[t].np_p_res - fine.terms(i)[t].np_p_res) / standard.mean_field(0).np_p_res;
                CHECK(difference < 1e-7);
                worst = std::max(worst, difference);
            }
    }
    std::printf("A = %d: finer rules change %.1e of the maximum\n", A, worst);
}

/// (2)
void helium() {
    options::Settings s = settings(options::Central::HardCore);
    s.corr = {false, false, false};
    NucleusIso nucleus(DATA_MOSH_DIR, ".", 4, 2);
    density_iso_ob3 density(&nucleus, driver::compute_norms(nucleus, s).total, s);
    const std::vector<double> points = {0., 1., 3., 6.};
    const D n = density.compute(points), rho = density.compute_density(points);
    const double nu = s.nu(4);
    for (size_t i = 0; i < points.size(); i++) { // Gaussian, <x^2> = (1 - 1/A)/(2 nu)
        const double p = 0.75 * nu, r = 0.75 / nu, x = points[i] * points[i];
        const double np = 4. * 4. / std::sqrt(M_PI) * std::pow(p, -1.5) * std::exp(-x / p), nr = 4. * 4. / std::sqrt(M_PI) * std::pow(r, -1.5) * std::exp(-x / r);
        CHECK_NEAR(n.values[6][D::TOTAL][i], np, 1e-9 * np);
        CHECK_NEAR(rho.values[6][D::TOTAL][i], nr, 1e-9 * nr);
    }
    int last = 0;
    for (const Shell& shell : Shell::shells) {
        const int quanta = 2 * shell.getN() + shell.getL();
        CHECK(quanta >= last);
        last = quanta;
    }
}

/// (3), (4)
void moments(const char* name, NucleusIso& nucleus, options::Settings s, bool cm) {
    s.cm = cm;
    const int A = nucleus.getA(), Z = nucleus.getZ(), N = A - Z;
    const driver::Norms norms = driver::compute_norms(nucleus, s);
    density_iso_ob3 density(&nucleus, norms.total, s);
    // the momentum distribution has a long tail: the soft correlations, up to 20 fm^-1
    const lca::Nodes rp = lca::gauss_legendre(200, 0., 20.), rr = lca::gauss_legendre(120, 0., 18.);
    const D n = density.compute(rp.x), rho = density.compute_density(rr.x);
    const auto moment = [](const lca::Nodes& rule, const std::vector<double>& f, int power) {
        double sum = 0.;
        for (size_t i = 0; i < f.size(); i++) sum += rule.w[i] * std::pow(rule.x[i], power) * f[i];
        return sum;
    };
    const auto kinetic = driver::compute_kinenergy(nucleus, s, norms);
    const driver::Radii radii = driver::compute_radii(nucleus, s, norms);
    double worst = 0.;
    for (int channel = 0; channel < 7; channel++) {
        const int per = channel == 4 ? Z : channel == 5 ? N : A;
        CHECK_NEAR(moment(rp, n.values[channel][D::MF], 4) * 20.7498 / per, kinetic[channel].mf, 1e-8 * kinetic[6].lca);
        CHECK_NEAR(moment(rp, n.values[channel][D::CORR], 4) * 20.7498 / per, kinetic[channel].corr, 1e-3 * kinetic[6].lca);
        worst = std::max(worst, std::fabs(moment(rp, n.values[channel][D::CORR], 4) * 20.7498 / per - kinetic[channel].corr) / kinetic[6].lca);
    }
    const driver::Radii::Species* species[3] = {&radii.p, &radii.n, &radii.all};
    for (int i = 0; i < 3; i++) {
        const std::vector<double>& f = rho.values[4 + i][D::TOTAL];
        CHECK_NEAR(std::sqrt(moment(rr, f, 4) / moment(rr, f, 2)), species[i]->lca, 1e-8);
    }
    const driver::ChargeDensity charge = driver::compute_charge(nucleus, s, norms, rr.x);
    const double Q = moment(rr, charge.values[D::TOTAL], 2), r2 = moment(rr, charge.values[D::TOTAL], 4) / Q;
    CHECK_NEAR(Q, Z, 1e-5 * Z);
    CHECK_NEAR(std::sqrt(r2), charge.lca, 2e-4);
    for (size_t i = 0; i < rr.x.size(); i++) {
        double sum = charge.values[D::MF][i];
        for (int t = D::CENTRAL; t < D::COLUMNS; t++) sum += charge.values[t][i];
        CHECK_NEAR(sum, charge.values[D::TOTAL][i], 1e-10);
    }
    std::printf("%-5s cm %d: kinetic energy vs n(p) %.1e, charge %.7f, charge radius %.5f / %.5f fm\n", name, cm, worst, Q, std::sqrt(r2), charge.lca);
}

/// (5) the motion of the nucleus is a Gaussian that every selected part is folded with
void selection(NucleusIso& nucleus, const lca::StateSelection& chosen) {
    options::Settings s = settings(options::Central::VMC);
    const int A = nucleus.getA();
    const driver::Norms norms = driver::compute_norms(nucleus, s);
    const lca::Nodes rule = lca::gauss_legendre(140, 0., 20.);
    const double width = 1. / (A * s.nu(A)); // of |psi(R)|^2 ~ exp(-R^2/width)
    density_iso_ob3 at_rest(&nucleus, norms.total, s);
    s.cm = false;
    density_iso_ob3 moving(&nucleus, norms.total, s);
    at_rest.select(chosen);
    moving.select(chosen);
    const std::vector<double> points = {0.2, 0.9, 2., 3.7};
    const D a = at_rest.compute_density(rule.x), b = moving.compute_density(points);
    double worst = 0.;
    for (int channel = 0; channel < 7; channel++)
        for (int column = 0; column < D::COLUMNS; column++)
            for (size_t i = 0; i < points.size(); i++) {
                const double r = points[i];
                double sum = 0.;
                for (size_t j = 0; j < rule.x.size(); j++) {
                    const double x = rule.x[j];
                    sum += rule.w[j] * x * (std::exp(-(r - x) * (r - x) / width) - std::exp(-(r + x) * (r + x) / width)) / (r * std::sqrt(M_PI * width)) * a.values[channel][column][j];
                }
                worst = std::max(worst, std::fabs(sum - b.values[channel][column][i]) / b.values[channel][D::MF][0]);
            }
    std::printf("A = %d,%s: folded with the motion of the nucleus %.1e\n", A, chosen.describe().c_str(), worst);
    CHECK(worst < 1e-7);
    if (chosen.S >= 0 || chosen.T >= 0) return;
    // the selection as arguments
    s.cm = true;
    density_iso_ob3 arguments(&nucleus, norms.total, s);
    const D n = at_rest.compute(points), m = arguments.compute(points, chosen.nA, chosen.lA, chosen.nB, chosen.lB);
    for (int channel = 0; channel < 7; channel++)
        for (size_t i = 0; i < points.size(); i++) CHECK_NEAR(n.values[channel][D::TOTAL][i], m.values[channel][D::TOTAL][i], 1e-10 * n.values[channel][D::TOTAL][0]);
}

} // namespace

int main() {
    char directory[] = "/tmp/lca_cm_XXXXXX";
    CHECK(mkdtemp(directory) != nullptr && chdir(directory) == 0);
    deuteron(options::Central::HardCore);
    deuteron(options::Central::VMC);
    helium();
    finer(3, 1);
    finer(4, 2);
    for (bool proton : {true, false}) {
        const double q = 1e-3;
        CHECK_NEAR(6. * ((proton ? 1. : 0.) - lca::charge_form_factor(proton, q)) / (q * q), lca::charge_radius_squared(proton), 1e-5);
    }
    NucleusIso lithium(DATA_MOSH_DIR, ".", 7, 3), oxygen(DATA_MOSH_DIR, ".", 18, 8);
    for (bool cm : {false, true}) {
        moments("7Li", lithium, settings(options::Central::VMC), cm);
        moments("18O", oxygen, settings(options::Central::VMC), cm);
    }

    const options::Settings s = settings(options::Central::VMC);
    const driver::Norms norms = driver::compute_norms(lithium, s);
    const auto refused = [](const std::function<void()>& f) {
        try {
            f();
        } catch (const lca::Error&) { return true; }
        return false;
    };
    CHECK(refused([&] { wigner_iso_ob3(&lithium, norms.total, s); }));
    lca::StateSelection triplet, waves;
    triplet.S = 1;
    waves.lA = waves.lB = 1;
    selection(lithium, triplet);
    selection(oxygen, waves);
    options::Settings woods = s;
    woods.mean_field = options::MeanField::WoodsSaxon;
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus({7, 3, "Li7"}, woods);
    CHECK(refused([&] { driver::compute_shell_split(*nucleus, woods, norms, {0., 1.}, 2., lca::StateSelection()); }));
    CHECK(refused([&] {
        density_iso_ob3 density(nucleus.get(), norms.total, woods);
        lca::StateSelection selection;
        selection.S = 1;
        density.select(selection);
        density.compute({0., 1.});
    }));
    CHECK(s.tag() == "vmc_all_a45_b25_cm");
    return test_report();
}
