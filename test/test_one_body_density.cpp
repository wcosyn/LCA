// Test: lca::OneBodyDensity (n(p) as a Fourier integral, density_iso_ob3::compute()) against
// (1) the older calculation from the master formula, density_iso_ob3::compute_multipoles(), for every channel and column: closed and open shells,
//     N = Z and N != Z, sets of correlations, both central functions, selections of the pair states;
// (2) the closed form of the mean field up to large p, relative to its value there;
// (3) finer integration rules;
// and that selections of S and T add up.
#include "check.h"
#include "density_iso_ob3.h"
#include "driver_steps.h"
#include "lca_error.h"
#include "one_body_density.h"
#include "wavefunctionp.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

typedef lca::ObDistribution D;

std::vector<double> grid(double max, int n) {
    std::vector<double> p;
    for (int i = 0; i < n; i++) p.push_back(max * i / (n - 1));
    return p;
}

/// largest difference of a column relative to the largest value of that column; 0 if it vanishes (up to rounding errors) in both
double difference(const D& a, const D& b, int channel, int column) {
    double largest = 0., worst = 0., scale = 0.;
    for (size_t i = 0; i < a.k.size(); i++) {
        scale = std::max(scale, std::fabs(b.values[channel][D::MF][i]));
        largest = std::max(largest, std::fabs(b.values[channel][column][i]));
        worst = std::max(worst, std::fabs(a.values[channel][column][i] - b.values[channel][column][i]));
    }
    return largest < 1e-13 * scale && worst < 1e-13 * scale ? 0. : worst / largest;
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

/// (1), (3)
void compare(const char* name, NucleusIso& nucleus, const options::Settings& s, const lca::StateSelection& selection, int odd) {
    density_iso_ob3 density(&nucleus, driver::compute_norms(nucleus, s).total, s);
    density.select(selection);
    const std::vector<double> p = grid(4.9, 15);
    const D result = density.compute(p), reference = density.compute_multipoles(p);
    double worst = 0.;
    for (int channel = 0; channel < D::CHANNELS; channel++)
        for (int column = 0; column < D::COLUMNS; column++) worst = std::max(worst, difference(result, reference, channel, column));
    // np: proton and neutron differ by the interference of T = 0 and T = 1
    double split = 0.;
    for (size_t i = 0; i < p.size(); i++) split = std::max(split, std::fabs(reference.values[2][D::MF][i] / reference.values[2][D::MF][0] - reference.values[3][D::MF][i] / reference.values[3][D::MF][0]));
    std::printf("%-5s%-22s worst difference %.1e of the column, np split %.1e\n", name, selection.describe().c_str(), worst, split);
    CHECK(worst < 1e-9);
    if (odd >= 0) CHECK((split > 1e-3) == (odd == 1));

    if (selection.any()) return;
    const double nu = s.nu(nucleus.getA());
    const lca::OneBodyDensity standard(nucleus.projected_links(), s, nu, p), fine(nucleus.projected_links(), s, nu, p, selection, 1.3);
    double error = 0., largest = 0.;
    for (size_t i = 0; i < p.size(); i++) {
        IsoMatrixElement a, b;
        for (int term = 0; term < lca::OneBodyDensity::TERMS; term++) a += standard.terms(i)[term], b += fine.terms(i)[term];
        for (int channel = 0; channel < 4; channel++) error = std::max(error, std::fabs(a.getValue(channel) - b.getValue(channel))), largest = std::max(largest, std::fabs(b.getValue(channel)));
    }
    std::printf("%-5sfiner rules: %.1e of the maximum\n", name, error / largest);
    CHECK(error < 1e-11 * largest);
}

/// (2) closed shells of l s coupling: nucleons per (n, l)
void closed_form(const char* name, int A, const std::vector<std::vector<int>>& shells, const std::string& cache) {
    NucleusIso nucleus(DATA_MOSH_DIR, cache, A, A / 2);
    const options::Settings s;
    const double nu = s.nu(A);
    const std::vector<double> p = grid(6., 13);
    const D result = density_iso_ob3(&nucleus, IsoMatrixElement(1., 1., 1., 1.), s).compute(p);
    const MapWavefunctionP oscillator(lca::no_correlation, nu);
    double worst = 0.;
    for (size_t i = 0; i < p.size(); i++) {
        double n = 0.;
        for (const auto& shell : shells) n += 4 * (2 * shell[1] + 1) * std::pow(oscillator.get(shell[0], shell[1], shell[1], p[i]), 2);
        worst = std::max(worst, std::fabs(result.values[6][D::MF][i] / n - 1.));
    }
    std::printf("%-5smean field / closed form - 1 up to 6 fm^-1: %.1e, smallest value %.0e\n", name, worst, result.values[6][D::MF].back());
    CHECK(worst < 1e-12);
}

/// The parts with S = 0, 1 add up in every channel, those with T = 0, 1 in the sum of the np channels only
void sums(NucleusIso& nucleus) {
    const options::Settings s;
    density_iso_ob3 density(&nucleus, driver::compute_norms(nucleus, s).total, s);
    const std::vector<double> p = grid(4.9, 15);
    const D all = density.compute(p);
    for (const bool spin : {true, false}) {
        std::vector<D> parts;
        for (int number : {0, 1}) {
            density.select(spin ? select(-1, -1, -1, -1, number, -1) : select(-1, -1, -1, -1, -1, number));
            parts.push_back(density.compute(p));
        }
        for (int channel : {0, 1, 2, 3}) {
            double worst = 0.;
            const double *n = all.values[channel][D::CORR].data(), *a = parts[0].values[channel][D::CORR].data(), *b = parts[1].values[channel][D::CORR].data();
            for (size_t i = 0; i < p.size(); i++) worst = std::max(worst, std::fabs(a[i] + b[i] - n[i]) / std::fabs(n[0]));
            const bool adds = spin || channel < 2;
            std::printf("%s, channel %d: sum of the parts differs by %.1e\n", spin ? "S" : "T", channel, worst);
            CHECK(adds ? worst < 1e-12 : worst > 1e-4);
        }
        if (!spin) { // the interference has opposite signs for proton and neutron
            const IsoMatrixElement norm = driver::compute_norms(nucleus, s).total;
            for (size_t i = 0; i < p.size(); i++) {
                double d = 0.;
                for (int channel : {2, 3}) d += (parts[0].values[channel][D::CORR][i] + parts[1].values[channel][D::CORR][i] - all.values[channel][D::CORR][i]) * norm.getValue(channel);
                CHECK(std::fabs(d) < 1e-12 * all.values[2][D::CORR][0]);
            }
        }
    }
    bool thrown = false;
    try { density.compute(p, 0); } catch (const lca::Error&) { thrown = true; }
    CHECK(thrown); // two selections
}

} // namespace

int main() {
    char tmpl[] = "/tmp/test_one_body_XXXXXX";
    const std::string cache = mkdtemp(tmpl);
    const options::Settings hard, vmc = settings(options::Central::VMC, {true, true, true});
    const lca::StateSelection all;
    NucleusIso He4(DATA_MOSH_DIR, cache, 4, 2), Li7(DATA_MOSH_DIR, cache, 7, 3), O18(DATA_MOSH_DIR, cache, 18, 8);
    compare("He4", He4, hard, all, 0);
    compare("Li7", Li7, hard, all, 1);
    compare("Li7", Li7, vmc, all, 1);
    compare("Li7", Li7, settings(options::Central::HardCore, {true, false, false}), all, 1);
    compare("Li7", Li7, settings(options::Central::VMC, {true, false, true}), all, 1);
    compare("O18", O18, hard, all, 1);
    compare("Li7", Li7, hard, select(0, 1, 0, 1, -1, -1), -1);
    compare("Li7", Li7, vmc, select(0, 0, -1, -1, -1, -1), -1);
    compare("O18", O18, hard, select(0, 0, 1, 0, -1, -1), -1);
    compare("O18", O18, hard, select(-1, 0, -1, 1, 1, -1), -1);
    compare("Li7", Li7, hard, select(-1, -1, -1, -1, 1, 0), 0);
    closed_form("O16", 16, {{0, 0}, {0, 1}}, cache);
    closed_form("Ca40", 40, {{0, 0}, {0, 1}, {0, 2}, {1, 0}}, cache);
    sums(Li7);
    if (std::system(("rm -rf " + cache).c_str())) return 1;
    return test_report();
}
