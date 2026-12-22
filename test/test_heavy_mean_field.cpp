// Mean-field momentum distribution of 208Pb against the closed form for independent nucleons in the oscillator shells,
//   n(k) = sum over the shells of (number of nucleons) |R_nl(k)|^2 / (4 pi),
// for protons and neutrons. This checks the default qmax: the multipole sum converges slower in heavy nuclei, the former default 10 was off by
// 1.7% of the maximum for the neutrons of 208Pb (light nuclei: 1e-4 or less, so no other test sees it).
#include "check.h"
#include "density_iso_ob3.h"
#include "nucleus_iso.h"
#include "options.h"
#include "shell.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
/// associated Laguerre polynomial L_n^a(x), by recursion
double laguerre(int n, double a, double x) {
    double previous = 0., value = 1.;
    for (int i = 0; i < n; i++) {
        const double next = ((2 * i + 1 + a - x) * value - (i + a) * previous) / (i + 1);
        previous = value;
        value = next;
    }
    return value;
}

/// closed-form momentum distribution [fm^3] of N nucleons of one kind
double exact(int N, double k, double nu) {
    double sum = 0.;
    const double x = k * k / nu;
    for (size_t i = 0; N > 0; i++) {
        const Shell& shell = Shell::shells.at(i);
        const int n = shell.getN(), l = shell.getL(), occupied = std::min(N, shell.getTwo_j() + 1);
        N -= occupied;
        const double L = laguerre(n, l + 0.5, x);
        sum += occupied * 2. * std::tgamma(n + 1.) / std::tgamma(n + l + 1.5) / std::pow(nu, 1.5) * std::pow(x, l) * std::exp(-x) * L * L / (4. * M_PI);
    }
    return sum;
}

}

int main() {
    char tmpl[] = "/tmp/test_heavy_XXXXXX";
    const std::string cache = mkdtemp(tmpl);
    options::Settings s; // the defaults, without correlations
    s.corr = {false, false, false};
    const int A = 208, Z = 82;
    NucleusIso nuc(DATA_MOSH_DIR, cache, A, Z);
    density_iso_ob3 distribution(&nuc, IsoMatrixElement(1., 1., 1., 1.), s); // every channel of the mean field has norm 1
    const std::vector<double> k = {0., 0.4, 0.8, 1.2, 1.6, 2.};
    const lca::ObDistribution result = distribution.compute(k);
    for (int species = 0; species < 2; species++) {
        const std::vector<double>& mf = result.values[4 + species][lca::ObDistribution::MF]; // all_p, all_n
        double scale = 0., worst = 0.;
        for (size_t i = 0; i < k.size(); i++) {
            const double expected = 4. * M_PI * exact(species == 0 ? Z : A - Z, k[i], s.nu(A)); // the output has the integral over k^2 dk = Z or N
            scale = std::max(scale, expected);
            worst = std::max(worst, std::fabs(mf[i] - expected));
            std::printf("%s k = %.1f  %.6e  exact %.6e\n", species == 0 ? "p" : "n", k[i], mf[i], expected);
        }
        std::printf("qmax = %d, %s: largest deviation %.1e of the maximum\n", s.qmax, species == 0 ? "p" : "n", worst / scale);
        CHECK(worst < 1e-4 * scale);
    }
    return test_report();
}
