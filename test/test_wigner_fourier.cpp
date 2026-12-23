// Test: Wigner distribution of the pp pair of 4He (relative and c.m. motion in the 0s state) with the central correlation, wigner_iso_ob3 against a
// double Fourier integral in which relative and c.m. motion factorise (manual, section "One-body distributions as a Fourier integral", Wigner part).
// No sum over multipoles, no chi integrals.
#include "check.h"
#include "correlation_functions.h"
#include "nucleus_iso.h"
#include "pair_waves.h"
#include "wigner_iso_ob3.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

static double bessel0(double z) { return z < 1e-8 ? 1. : std::sin(z) / z; }

int main() {
    char tmpl[] = "/tmp/test_wigner_fourier_XXXXXX";
    const std::string cache = mkdtemp(tmpl);
    options::Settings s;
    s.corr = options::Correlations(true, false, false);
    const double nu = s.nu(4);
    NucleusIso nucleus(DATA_MOSH_DIR, cache, 4, 2);
    const std::vector<double> p = {0., 0.5, 1.5, 3.}, r = {0., 0.7, 1.5, 3.};
    const lca::ObDistribution w = wigner_iso_ob3(&nucleus, IsoMatrixElement(1., 1., 1., 1.), s).compute(p, r);

    const lca::Nodes x = lca::gauss_legendre(120, 0., 22.), y = lca::gauss_legendre(140, 0., 30.), rho = lca::gauss_legendre(140, 0., 11.), c = lca::gauss_legendre(60, 0., 1.);
    const auto bare = [&](double q) { return lca::uncorrelatedradialwf(0, 0, q, nu); };
    const auto correlated = [&](double q) { return lca::min_central_fit_Hard(q) * bare(q); }; // the fit has the minus sign of the operator
    std::vector<std::vector<double>> F(x.x.size(), std::vector<double>(y.x.size()));
#pragma omp parallel for
    for (size_t i = 0; i < x.x.size(); i++) {
        const double xi = x.x[i] / std::sqrt(2.);
        std::vector<double> product(rho.x.size(), 0.); // averaged over the angle between rho and xi
        for (size_t a = 0; a < rho.x.size(); a++) {
            for (size_t t = 0; t < c.x.size(); t++) {
                const double sum = rho.x[a] * rho.x[a] + 0.25 * xi * xi, mixed = rho.x[a] * xi * c.x[t], u = std::sqrt(sum - mixed), v = std::sqrt(sum + mixed);
                product[a] += c.w[t] * (correlated(u) * bare(v) + bare(u) * correlated(v) + correlated(u) * correlated(v));
            }
        }
        for (size_t k = 0; k < y.x.size(); k++) {
            for (size_t a = 0; a < rho.x.size(); a++) F[i][k] += rho.w[a] * rho.x[a] * rho.x[a] * product[a] * bessel0(y.x[k] * rho.x[a] / std::sqrt(2.));
            F[i][k] *= std::exp(-(nu * x.x[i] * x.x[i] + y.x[k] * y.x[k] / nu) / 8.);
        }
    }
    double worst = 0., largest = 0.;
    for (size_t a = 0; a < p.size(); a++) {
        for (size_t b = 0; b < r.size(); b++) {
            double sum = 0.;
            for (size_t i = 0; i < x.x.size(); i++)
                for (size_t k = 0; k < y.x.size(); k++) sum += x.w[i] * x.x[i] * x.x[i] * bessel0(p[a] * x.x[i]) * y.w[k] * y.x[k] * y.x[k] * bessel0(r[b] * y.x[k]) * F[i][k];
            sum *= 2. * 4. / (M_PI * M_PI); // both nucleons
            const double value = w.values[0][lca::ObDistribution::CENTRAL][a * r.size() + b];
            largest = std::max(largest, std::fabs(value));
            worst = std::max(worst, std::fabs(value - sum));
        }
    }
    std::printf("4He pp, central correlation: worst difference %.1e of the largest value %.3g\n", worst / largest, largest);
    CHECK(largest > 0.2 && worst < 1e-6 * largest);
    if (std::system(("rm -rf " + cache).c_str())) return 1;
    return test_report();
}
