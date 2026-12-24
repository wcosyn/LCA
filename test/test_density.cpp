// Test: the density rho(r) (lca::OneBodyDensity in coordinate space, density_iso_ob3::compute_density()) against
// (1) the norms and mean square radii of the operators norm_iso_ob and rms_iso_ob, per isospin channel;
// (2) the integral over the momentum of the Wigner distribution, at points r, for every channel and term: other integrals and other angular sums;
// (3) the closed form of the mean field, relative to its value, far outside of the nucleus;
// (4) finer integration rules, and the sums over the selections of S and T.
#include "check.h"
#include "density_iso_ob3.h"
#include "driver_steps.h"
#include "one_body_density.h"
#include "pair_waves.h"
#include "rms_iso_ob.h"
#include "shell.h"
#include "wigner_density.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

typedef lca::ObDistribution D;

options::Settings settings(options::Central central) {
    options::Settings s;
    s.central = central;
    return s;
}

/// (1), (4)
void moments(const char* name, NucleusIso& nucleus, const options::Settings& s) {
    const int A = nucleus.getA();
    const driver::Norms norms = driver::compute_norms(nucleus, s);
    const lca::Nodes rule = lca::gauss_legendre(120, 0., 18.);
    density_iso_ob3 density(&nucleus, norms.total, s);
    const D rho = density.compute_density(rule.x);
    rms_iso_ob radius(&nucleus, norms.total, s);
    const IsoMatrixElement mf = radius.sum_me_coefs({}), corr = radius.sum_me_corr({});
    double worst = 0.;
    for (int channel = 0; channel < 4; channel++) {
        double number[2] = {}, square[2] = {};
        for (size_t i = 0; i < rule.x.size(); i++)
            for (int part = 0; part < 2; part++) {
                const double value = rule.w[i] * rule.x[i] * rule.x[i] * rho.values[channel][part ? D::CORR : D::MF][i];
                number[part] += value;
                square[part] += value * rule.x[i] * rule.x[i];
            }
        // the pairs of the channel, each nucleon is in A-1 of them; the norms are relative to the mean field
        const int Z = nucleus.getZ(), N = A - Z;
        const double nucleons = double(channel == 0 ? Z * (Z - 1) : channel == 1 ? N * (N - 1) : N * Z) / (A - 1);
        CHECK_NEAR(number[0] * norms.total.getValue(channel), nucleons, 1e-9 * A);
        CHECK_NEAR(number[1] / number[0], norms.corr.getValue(channel) / norms.mf.getValue(channel), 1e-9);
        CHECK_NEAR(square[0], mf.getValue(channel) * A, 1e-8 * square[0]);
        CHECK_NEAR(square[1], corr.getValue(channel) * A, 1e-8 * square[0]);
        worst = std::max(worst, std::fabs(square[1] - corr.getValue(channel) * A) / square[0]);
    }
    std::printf("%-5s mean square radii of the channels, correlated part: deviation %.1e\n", name, worst);

    const std::vector<double> r = {0., 0.3, 1.1, 2.6, 5.};
    const lca::OneBodyDensity standard(nucleus.projected_links(), s, s.nu(A), r, lca::StateSelection(), 1., lca::Space::Coordinate), finer(nucleus.projected_links(), s, s.nu(A), r, lca::StateSelection(), 1.4, lca::Space::Coordinate);
    for (size_t i = 0; i < r.size(); i++)
        for (int t = 0; t < lca::OneBodyDensity::TERMS; t++)
            for (int channel = 0; channel < 4; channel++) CHECK_NEAR(standard.terms(i)[t].getValue(channel), finer.terms(i)[t].getValue(channel), 1e-12);
    std::vector<double> sum(r.size(), 0.);
    for (int S = 0; S < 2; S++)
        for (int T = 0; T < 2; T++) {
            lca::StateSelection selection;
            selection.S = S;
            selection.T = T;
            density.select(selection);
            const D part = density.compute_density(r);
            for (size_t i = 0; i < r.size(); i++) sum[i] += part.values[0][D::TOTAL][i] + part.values[1][D::TOTAL][i] + part.values[2][D::TOTAL][i] + part.values[3][D::TOTAL][i];
        }
    density.select(lca::StateSelection());
    const D all = density.compute_density(r);
    for (size_t i = 0; i < r.size(); i++) CHECK_NEAR(sum[i], all.values[6][D::TOTAL][i], 1e-10 * all.values[6][D::TOTAL][0]);
}

/// (2) VMC: the hard core has a tail in the momentum that falls off slowly
void wigner(const char* name, NucleusIso& nucleus) {
    const options::Settings s = settings(options::Central::VMC);
    const double nu = s.nu(nucleus.getA());
    const lca::Nodes rule = lca::gauss_legendre(60, 0., 10.);
    const std::vector<double> r = {0., 0.7, 1.6, 3.};
    const lca::WignerDensity w(nucleus.projected_links(), s, nu, rule.x, r);
    const lca::OneBodyDensity rho(nucleus.projected_links(), s, nu, r, lca::StateSelection(), 1., lca::Space::Coordinate);
    for (int channel = 0; channel < 4; channel++) {
        double scale = 0., worst = 0.;
        for (size_t ir = 0; ir < r.size(); ir++) {
            double sum[1 + lca::WignerDensity::TERMS] = {};
            for (size_t ip = 0; ip < rule.x.size(); ip++) {
                const double weight = rule.w[ip] * rule.x[ip] * rule.x[ip];
                sum[0] += weight * w.mean_field(ip, ir).getValue(channel);
                for (int t = 0; t < lca::WignerDensity::TERMS; t++) sum[t + 1] += weight * w.terms(ip, ir)[t].getValue(channel);
            }
            if (ir == 0) scale = std::fabs(rho.mean_field(0).getValue(channel));
            CHECK_NEAR(sum[0], rho.mean_field(ir).getValue(channel), 1e-9 * scale);
            for (int t = 0; t < lca::WignerDensity::TERMS; t++) {
                worst = std::max(worst, std::fabs(sum[t + 1] - rho.terms(ir)[t].getValue(channel)) / scale);
                CHECK_NEAR(sum[t + 1], rho.terms(ir)[t].getValue(channel), 1e-6 * scale);
            }
        }
        std::printf("%-5s channel %d: integral of the Wigner distribution, deviation %.1e\n", name, channel, worst);
    }
}

/// (3)
void closed_form(const char* name, NucleusIso& nucleus) {
    options::Settings s;
    s.corr = {false, false, false};
    const double nu = s.nu(nucleus.getA());
    const std::vector<double> r = {0., 1., 3., 8., 14.};
    density_iso_ob3 density(&nucleus, driver::compute_norms(nucleus, s).total, s);
    const D rho = density.compute_density(r);
    double worst = 0.;
    for (int species = 0; species < 2; species++) {
        const int number = species ? nucleus.getN() : nucleus.getZ();
        for (size_t i = 0; i < r.size(); i++) {
            double expected = 0.;
            int left = number;
            for (const Shell& shell : Shell::shells) {
                const int filled = std::min(left, shell.getTwo_j() + 1);
                expected += filled * std::pow(lca::uncorrelatedradialwf(shell.getN(), shell.getL(), r[i], nu), 2);
                left -= filled;
                if (left == 0) break;
            }
            const double value = rho.values[4 + species][D::TOTAL][i];
            CHECK_NEAR(value, expected, 1e-8 * expected);
            worst = std::max(worst, std::fabs(value / expected - 1.));
        }
    }
    std::printf("%-5s mean field, closed form up to %.0f fm: relative deviation %.1e\n", name, r.back(), worst);
}

} // namespace

int main() {
    char cache[] = "/tmp/lca_density_XXXXXX";
    CHECK(mkdtemp(cache) != nullptr);
    NucleusIso helium(DATA_MOSH_DIR, cache, 4, 2), lithium(DATA_MOSH_DIR, cache, 7, 3), oxygen(DATA_MOSH_DIR, cache, 18, 8), calcium(DATA_MOSH_DIR, cache, 48, 20);
    moments("4He", helium, settings(options::Central::HardCore));
    moments("7Li", lithium, settings(options::Central::VMC));
    moments("18O", oxygen, settings(options::Central::HardCore));
    wigner("7Li", lithium);
    closed_form("7Li", lithium);
    closed_form("48Ca", calcium);
    return test_report();
}
