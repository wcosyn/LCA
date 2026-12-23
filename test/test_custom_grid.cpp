// Unit test: grids of obmd / obwd (options::Grid): the default is the historical grid, the limits hold, a longer grid gives the same values at the
// common points, the fixed integration rules are accurate up to the limits, and the kinetic energy from n(k) on a long grid is that of the operator.
#include "check.h"
#include "density_iso_ob3.h"
#include "driver_steps.h"
#include "integration_params.h"
#include "nucleus_iso.h"
#include "wigner_iso_ob3.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
typedef lca::ObDistribution D;

template <class F>
bool rejected(F f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

options::Grid grid(double kmax, double kstep, double rmax = 0., double rstep = 0.) {
    options::Grid g;
    g.kmax = kmax;
    g.kstep = kstep;
    g.rmax = rmax;
    g.rstep = rstep;
    return g;
}

/// largest |x - y| over all channels and columns, in units of the largest |y| of that column (columns that vanish, like central-tensor for 4He, are left out)
double difference(const D& x, const D& y) {
    double worst = 0.;
    for (int ch = 0; ch < D::CHANNELS; ch++)
        for (int c = 0; c < D::COLUMNS; c++) {
            double largest = 0., diff = 0.;
            for (size_t i = 0; i < y.values[ch][c].size(); i++) {
                largest = std::max(largest, std::fabs(y.values[ch][c][i]));
                diff = std::max(diff, std::fabs(x.values[ch][c][i] - y.values[ch][c][i]));
            }
            if (c <= D::TOTAL) CHECK(largest > 0.1);
            if (largest > 1e-10) worst = std::max(worst, diff / largest);
        }
    return worst;
}

void settings() {
    const std::vector<double> k = options::Grid().k();
    CHECK(k.size() == 50);
    for (size_t i = 0; i < k.size(); i++) CHECK(k[i] == i * 0.10);
    for (int A : {2, 4, 12, 27, 48, 197, 208, 300}) {
        const std::vector<double> r = options::Grid().r(A);
        const double rstep = 2.5 * std::pow(A, 1. / 3.) / 50.;
        CHECK(r.size() == 50);
        for (size_t i = 0; i < r.size(); i++) CHECK(r[i] == i * rstep);
    }
    CHECK(grid(10., 0.05).k().size() == 201 && grid(1., 0.3).k().size() == 4 && grid(4.9, 0.1, 6., 0.25).r(12).size() == 25);
    CHECK(grid(4.9, 0.1, 0., 0.1).r(12).back() <= options::Grid().r(12).back() && grid(4.9, 0.1, 3.).r(12)[1] == options::Grid().r(12)[1]);
    for (double bad : {0., -1., 20.5, std::nan("")}) CHECK(rejected([&] { grid(bad, 0.1).k(); }));
    for (double bad : {0., -0.1, 5., 1e-4, std::nan("")}) CHECK(rejected([&] { grid(4.9, bad).k(); }));
    for (double bad : {-1., 20.5, std::nan("")}) CHECK(rejected([&] { grid(4.9, 0.1, bad).r(12); }));
    for (double bad : {-1., 7., std::nan("")}) CHECK(rejected([&] { grid(4.9, 0.1, 5., bad).r(12); }));
    CHECK(rejected([&] { grid(10., 0.01, 5., 0.01).r(12); })); // 1001 x 501 points
    options::Settings s;
    CHECK(s.tag() == "hardcore_all_a45_b25_q18");
    s.grid = grid(15., 0.05, 8., 0.2);
    CHECK(s.tag() == "hardcore_all_a45_b25_q18_kmax15_kstep0.05_rmax8_rstep0.2");
    s.grid = grid(4.9, 0.1, 0., 0.2);
    CHECK(s.tag() == "hardcore_all_a45_b25_q18_rstep0.2");
    CHECK(options::grid_precision(options::Grid().k()) == 3 && options::grid_precision(grid(20., 0.05).k()) == 3 && options::grid_precision(grid(12., 0.0125).k()) == 5);
}

void calculations(const std::string& cache) {
    options::Settings s;
    s.qmax = 6; // enough for 4He
    NucleusIso nuc(DATA_MOSH_DIR, cache, 4, 2);
    const driver::Norms norms = driver::compute_norms(nuc, s);
    density_iso_ob3 obmd(&nuc, norms.total, s);
    // a longer grid contains the default grid
    const D standard = obmd.compute(s.grid.k()), longer = obmd.compute(grid(15., 0.1).k());
    for (int ch = 0; ch < D::CHANNELS; ch++)
        for (size_t i = 0; i < standard.k.size(); i++) CHECK_NEAR(longer.values[ch][D::TOTAL][i], standard.values[ch][D::TOTAL][i], 1e-11 * standard.values[ch][D::TOTAL][0]);
    // kinetic energy per proton: integral of k^4 n(k) (the integral of k^2 n(k) is not exactly Z: the norm) against the operator
    const std::vector<double>& n = longer.values[4][D::TOTAL];
    double k2 = 0., k4 = 0., k4cut = 0.;
    for (size_t i = 0; i < n.size(); i++) {
        const double k = longer.k[i];
        k2 += k * k * n[i];
        k4 += k * k * k * k * n[i];
        if (k < 4.91) k4cut += k * k * k * k * n[i];
    }
    const double T = 20.7498 * k4 / k2, Tcut = 20.7498 * k4cut / k2, exact = driver::compute_kinenergy(nuc, s, norms)[4].lca;
    std::printf("4He T per proton: n(k) up to 15 fm^-1 %.4f, up to 4.9 %.4f, operator %.4f MeV\n", T, Tcut, exact);
    CHECK_NEAR(T, exact, 1e-4 * exact);
    CHECK(Tcut < 0.96 * exact);

    // integration rules at the limits of the grids, against finer rules
    wigner_iso_ob3 obwd(&nuc, norms.total, s);
    const std::vector<double> k = {0., 5., options::Grid::K_LIMIT}, r = {0., 5., options::Grid::R_LIMIT};
    const D n1 = obmd.compute_multipoles(k), w1 = obwd.compute_multipoles(k, r);
    const integration::FixedGL cf = integration::cf_fixed, com = integration::com_fixed;
    integration::cf_fixed = {16., cf.panel / 2, 20};
    integration::com_fixed = {12., com.panel / 2, com.order};
    const D n2 = obmd.compute_multipoles(k), w2 = obwd.compute_multipoles(k, r);
    integration::cf_fixed = cf;
    integration::com_fixed = com;
    const double dn = difference(n1, n2), dw = difference(w1, w2);
    std::printf("rules at the limits: n(k) %.1e, W(k, r) %.1e of the largest value\n", dn, dw);
    CHECK(dn < 1e-12 && dw < 1e-12);
    // compute() has other rules: against the finer ones
    const double direct = difference(obmd.compute(k), n2);
    std::printf("compute() at the limits: %.1e\n", direct);
    CHECK(direct < 1e-8); // the sum over multipoles in n2 stops at qmax = 6
    CHECK_NEAR(obmd.compute(k).values[6][D::TOTAL].back() / n2.values[6][D::TOTAL].back(), 1., 1e-5);
    double wigner = 0.;
    const D w3 = obwd.compute(k, r);
    for (int c = 0; c < D::COLUMNS; c++)
        for (size_t i = 0; i < w3.values[6][c].size(); i++) wigner = std::max(wigner, std::fabs(w3.values[6][c][i] - w2.values[6][c][i]) / w2.values[6][D::MF][0]);
    std::printf("compute() of the Wigner distribution at the limits: %.1e of the mean field\n", wigner);
    CHECK(wigner < 1e-10);
    // also relative to the small value itself
    CHECK_NEAR(n1.values[6][D::TOTAL].back() / n2.values[6][D::TOTAL].back(), 1., 1e-5);
}
}

int main() {
    char tmpl[] = "/tmp/test_grid_XXXXXX";
    settings();
    calculations(mkdtemp(tmpl));
    return test_report();
}
