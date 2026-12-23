// Test: lca::WignerDensity (w(p,r) as a Fourier integral over two variables, wigner_iso_ob3::compute()) against
// (1) the older calculation as a sum over multipoles, wigner_iso_ob3::compute_multipoles(), for every channel and column: closed and open shells,
//     N = Z and N != Z, sets of correlations, both central functions, selections of the pair states;
// (2) the closed form of the mean field up to large p and r, relative to its value at the point;
// (3) finer integration rules;
// (4) lca::OneBodyDensity: the integral over r is the momentum distribution, for a nucleus with d and f shells.
// Usage: test_wigner_density light|marginal
#include "check.h"
#include "driver_steps.h"
#include "lca_error.h"
#include "one_body_density.h"
#include "pair_waves.h"
#include "wigner_density.h"
#include "wigner_iso_ob3.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

typedef lca::ObDistribution D;

std::vector<double> grid(double max, int n) {
    std::vector<double> p;
    for (int i = 0; i < n; i++)
        p.push_back(max * i / (n - 1));
    return p;
}

lca::StateSelection select(int nA, int lA, int nB, int lB, int S, int T) {
    lca::StateSelection s;
    s.nA = nA, s.lA = lA, s.nB = nB, s.lB = lB, s.S = S, s.T = T;
    return s;
}

options::Settings settings(options::Central central, const options::Correlations& on) {
    options::Settings s;
    s.central = central;
    s.corr = on;
    return s;
}

/// (1): differences relative to the largest value of the column
void compare(const char* name, NucleusIso& nucleus, const options::Settings& s, const lca::StateSelection& selection) {
    wigner_iso_ob3 wigner(&nucleus, driver::compute_norms(nucleus, s).total, s);
    wigner.select(selection);
    const std::vector<double> p = grid(4.5, 6), r = grid(7., 6);
    const D result = wigner.compute(p, r), reference = wigner.compute_multipoles(p, r);
    double worst = 0., mean = 0.;
    for (int channel = 0; channel < D::CHANNELS; channel++) {
        for (int column = 0; column < D::COLUMNS; column++) {
            const std::vector<double>&a = result.values[channel][column], &b = reference.values[channel][column];
            double largest = 0., difference = 0., scale = 0.;
            for (size_t i = 0; i < a.size(); i++) {
                scale = std::max(scale, std::fabs(reference.values[channel][D::MF][i]));
                largest = std::max(largest, std::fabs(b[i]));
                difference = std::max(difference, std::fabs(a[i] - b[i]));
            }
            largest = std::max(largest, 1e-3 * scale); // the interference columns of the tensor operator vanish or nearly vanish
            double& w = column == D::MF ? mean : worst;
            w = std::max(w, difference / largest);
        }
    }
    std::printf("%-5s%-22s worst difference %.1e of the column, mean field %.1e\n", name, selection.describe().c_str(), worst, mean);
    CHECK(worst < 5e-7 && mean < 1e-11);
}

/// (3)
void rules(const char* name, NucleusIso& nucleus, const options::Settings& s) {
    const std::vector<double> p = grid(4.9, 8), r = grid(9., 8);
    const double nu = s.nu(nucleus.getA());
    const lca::WignerDensity standard(nucleus.projected_links(), s, nu, p, r), fine(nucleus.projected_links(), s, nu, p, r, {}, 1.25);
    double error = 0., largest = 0.;
    for (size_t i = 0; i < p.size(); i++) {
        for (size_t j = 0; j < r.size(); j++) {
            for (int term = 0; term < lca::WignerDensity::TERMS; term++) {
                for (int channel = 0; channel < 4; channel++) {
                    const double a = standard.terms(i, j)[term].getValue(channel), b = fine.terms(i, j)[term].getValue(channel);
                    error = std::max(error, std::fabs(a - b));
                    largest = std::max(largest, std::fabs(b));
                }
            }
        }
    }
    std::printf("%-5sfiner rules: %.1e of the maximum\n", name, error / largest);
    CHECK(error < 2e-8 * largest);
}

/// (2) filled oscillator shells N = 0 ... shells-1: every shell gives (-1)^N L_N^2(2t) exp(-t)/pi^3 per spin-isospin state, t = p^2/nu + nu r^2
void closed_form(const char* name, int A, int shells, const std::string& cache) {
    NucleusIso nucleus(DATA_MOSH_DIR, cache, A, A / 2);
    options::Settings s;
    s.corr = options::Correlations(false, false, false);
    const double nu = s.nu(A);
    const std::vector<double> p = grid(5., 9), r = grid(8., 9);
    const D result = wigner_iso_ob3(&nucleus, IsoMatrixElement(1., 1., 1., 1.), s).compute(p, r);
    double worst = 0., smallest = 1.;
    for (size_t i = 0; i < p.size(); i++) {
        for (size_t j = 0; j < r.size(); j++) {
            const double t = p[i] * p[i] / nu + nu * r[j] * r[j], x = 2. * t, L[3] = {1., 3. - x, 0.5 * x * x - 4. * x + 6.};
            double w = 0.;
            for (int N = 0; N < shells; N++)
                w += 4. * 16. / M_PI * (N & 1 ? -1. : 1.) * L[N] * std::exp(-t);
            worst = std::max(worst, std::fabs(result.values[6][D::MF][i * r.size() + j] / w - 1.));
            smallest = std::min(smallest, std::fabs(w));
        }
    }
    std::printf("%-5smean field / closed form - 1: %.1e, smallest value %.0e\n", name, worst, smallest);
    CHECK(worst < 1e-9);
}

/// (4)
void marginal(const char* name, NucleusIso& nucleus, const options::Settings& s, double rmax) {
    const double nu = s.nu(nucleus.getA());
    const std::vector<double> p = {0.3, 1.1, 2., 3., 4.2};
    const lca::Nodes r = lca::gauss_legendre(44, 0., rmax);
    const lca::WignerDensity w(nucleus.projected_links(), s, nu, p, r.x);
    const lca::OneBodyDensity n(nucleus.projected_links(), s, nu, p);
    double worst[1 + lca::WignerDensity::TERMS] = {}, largest[4] = {};
    for (size_t i = 0; i < p.size(); i++) {
        for (int channel = 0; channel < 4; channel++) {
            double sum[1 + lca::WignerDensity::TERMS] = {};
            for (size_t j = 0; j < r.x.size(); j++) {
                const double weight = r.w[j] * r.x[j] * r.x[j];
                sum[0] += weight * w.mean_field(i, j).getValue(channel);
                for (int term = 0; term < lca::WignerDensity::TERMS; term++)
                    sum[term + 1] += weight * w.terms(i, j)[term].getValue(channel);
            }
            if (i == 0)
                largest[channel] = std::fabs(n.mean_field(0).getValue(channel)) / (nucleus.getA() - 1);
            worst[0] = std::max(worst[0], std::fabs(sum[0] - n.mean_field(i).getValue(channel)) / (nucleus.getA() - 1) / largest[channel]);
            for (int term = 0; term < lca::WignerDensity::TERMS; term++)
                worst[term + 1] = std::max(worst[term + 1], std::fabs(sum[term + 1] - n.terms(i)[term].getValue(channel)) / largest[channel]);
        }
    }
    std::printf("%-5sintegral over r - n(p), relative to the mean field: mf %.1e, terms", name, worst[0]);
    for (int term = 0; term < lca::WignerDensity::TERMS; term++)
        std::printf(" %.1e", worst[term + 1]);
    std::printf("\n");
    for (double e : worst)
        CHECK(e < 1e-8);
}

} // namespace

int main(int argc, char** argv) {
    char tmpl[] = "/tmp/test_wigner_density_XXXXXX";
    const std::string cache = mkdtemp(tmpl);
    const options::Settings hard, vmc = settings(options::Central::VMC, {true, true, true});
    if (argc > 1 && !std::strcmp(argv[1], "marginal")) {
        NucleusIso Ca48(DATA_MOSH_DIR, cache, 48, 20);
        marginal("Ca48", Ca48, hard, 14.);
    } else {
        const lca::StateSelection all;
        NucleusIso He4(DATA_MOSH_DIR, cache, 4, 2), Li7(DATA_MOSH_DIR, cache, 7, 3), O18(DATA_MOSH_DIR, cache, 18, 8);
        compare("He4", He4, hard, all);
        compare("Li7", Li7, hard, all);
        compare("Li7", Li7, vmc, all);
        compare("Li7", Li7, settings(options::Central::VMC, {true, false, true}), all);
        compare("O18", O18, hard, all);
        compare("Li7", Li7, hard, select(0, 1, 0, 1, -1, -1));
        compare("O18", O18, hard, select(0, 0, 1, 0, -1, -1));
        compare("O18", O18, hard, select(-1, 0, -1, 1, 1, -1));
        compare("Li7", Li7, hard, select(-1, -1, -1, -1, 1, 0));
        rules("Li7", Li7, hard);
        rules("Li7", Li7, vmc);
        closed_form("O16", 16, 2, cache);
        closed_form("Ca40", 40, 3, cache);
        marginal("Li7", Li7, vmc, 12.);
    }
    if (std::system(("rm -rf " + cache).c_str()))
        return 1;
    return test_report();
}
