// Test: shape of the one-body momentum distribution n(p) (density_iso_ob3) against an independent calculation.
//
//   test_obmd_shape He4 | O16 | Ca40   (Ca40: mean field only)
//
// For nuclei with closed LS shells n(p) can be written down without coupled pair states, Moshinsky brackets or 3j symbols (derivation: manual,
// section "One-body momentum distribution of closed-shell nuclei"):
//  - mean field: polynomial times exp(-p^2/nu).
//  - correlated part: p = (K + kappa)/sqrt(2) with the oscillator momenta K (c.m.) and kappa (relative) of the correlated pair. The distribution of
//    the pair in kappa and K, summed over all pairs, is exp(-K^2/nu) [w0 + w1 t + w2 t^2 + w3 t cos^2], t = 2 K^2/nu, cos = angle between K and
//    kappa. The coefficients w(kappa) contain Fourier-Bessel transforms of correlation function x oscillator function (class Pairs).
// The transforms are done numerically in this file; only the fitted correlation functions are taken from the library.
//
// Compared are (1) the integrand tables of density_iso_ob3 evaluated with a fine grid in P (0.02 fm^-1 instead of 0.1), which tests the matrix
// elements without the error of the linear interpolation in P, and (2) the files that write() makes, with the grid of the drivers. The norms (pp and
// np channel) are those of norm_iso_ob; they are compared with the integral of the independent distribution.
#include "check.h"
#include "correlation_functions.h"
#include "density_iso_ob3.h"
#include "density_ob_integrand_cf.h"
#include "driver.h"
#include "norm_iso_ob.h"
#include "nucleus_iso.h"
#include "options.h"
#include "output_layout.h"
#include "provenance.h"
#include "speedy.h"
#include "sphbessel.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <gsl/gsl_integration.h>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

namespace {

double nu;          ///< oscillator parameter [fm^-2]
const int NKAPPA = 280;    ///< grid in kappa (Simpson rule)
const double STEP = 0.05;  ///< its step [fm^-1]

/// weight of point i of the Simpson rule with n steps h
double simpson(int i, int n, double h) { return h / 3. * (i == 0 || i == n ? 1. : i % 2 ? 4. : 2.); }

typedef std::vector<double> Grid; ///< values at kappa = i STEP

/// Fourier-Bessel transform of order l of g(r): sqrt(2/pi) int r^2 g j_l(kappa r) dr
Grid transform(int l, const std::function<double(double)>& g) {
    const int steps = 1000;
    const double h = 0.012; // up to 12 fm
    std::vector<double> weighted(steps + 1);
    for (int i = 0; i <= steps; i++) weighted[i] = simpson(i, steps, h) * i * h * i * h * g(i * h) * std::sqrt(2. / M_PI);
    Grid result(NKAPPA + 1, 0.);
    #pragma omp parallel for
    for (int j = 0; j <= NKAPPA; j++)
        for (int i = 1; i <= steps; i++) result[j] += weighted[i] * lca::sph_bessel_jl(l, j * STEP * i * h);
    return result;
}

/// Distribution in kappa and K of one kind of pair: exp(-K^2/nu) (pi nu)^(-3/2) [w0 + w1 t + w2 t^2 + w3 t cos^2]
struct Pairs {
    std::array<Grid, 4> w;
    Pairs() { w.fill(Grid(NKAPPA + 1, 0.)); }
    void add(double c, const Pairs& other) {
        for (int m = 0; m < 4; m++)
            for (int j = 0; j <= NKAPPA; j++) w[m][j] += c * other.w[m][j];
    }
    /// number of nucleons in these pairs (averages over the Gaussian: t = 3, t^2 = 15, t cos^2 = 1)
    double number() const {
        double sum = 0.;
        for (int j = 0; j <= NKAPPA; j++) sum += simpson(j, NKAPPA, STEP) * std::pow(j * STEP, 2) * (w[0][j] + 3. * w[1][j] + 15. * w[2][j] + w[3][j]);
        return 2. * 4. * M_PI * sum;
    }
    /// their momentum distribution (normalised with p^2 dp): K = sqrt(2) p - kappa, 48 point rule for the angle between p and kappa
    double distribution(double p) const {
        static const std::vector<std::pair<double, double>> angles = [] {
            std::vector<std::pair<double, double>> v;
            gsl_integration_glfixed_table* t = gsl_integration_glfixed_table_alloc(48);
            for (int i = 0; i < 48; i++) {
                double x, weight;
                gsl_integration_glfixed_point(-1., 1., i, &x, &weight, t);
                v.push_back({x, weight});
            }
            gsl_integration_glfixed_table_free(t);
            return v;
        }();
        double sum = 0.;
        for (int j = 0; j <= NKAPPA; j++) {
            const double kappa = j * STEP;
            double inner = 0.;
            for (const auto& a : angles) {
                const double K2 = 2. * p * p + kappa * kappa - 2. * std::sqrt(2.) * p * kappa * a.first, along = std::sqrt(2.) * p * a.first - kappa;
                const double t = 2. * K2 / nu;
                inner += a.second * std::exp(-K2 / nu) * (w[0][j] + w[1][j] * t + w[2][j] * t * t + w[3][j] * 2. * along * along / nu);
            }
            sum += simpson(j, NKAPPA, STEP) * kappa * kappa * 2. * M_PI * inner;
        }
        return 4. * M_PI * 2. * std::pow(2., 1.5) * std::pow(M_PI * nu, -1.5) * sum;
    }
};

double ground(double r) { return std::pow(nu / M_PI, 0.75) * std::exp(-0.5 * nu * r * r); }

/// Pairs with even / odd relative l, relative function multiplied with f (1: mean field)
Pairs scalar(int A, bool even, const std::function<double(double)>& f) {
    Pairs result;
    const auto g = [&](double r) { return f(r) * ground(r); };
    if (even) {
        const Grid s0 = transform(0, g);
        if (A == 4) {
            for (int j = 0; j <= NKAPPA; j++) result.w[0][j] = s0[j] * s0[j];
            return result;
        }
        const Grid j0 = transform(0, [&](double r) { return (2. * nu * r * r / 3. - 1.) * g(r); }), j2 = transform(2, [&](double r) { return 2. * nu * r * r * g(r); });
        for (int j = 0; j <= NKAPPA; j++) {
            result.w[0][j] = s0[j] * s0[j] + 0.75 * std::pow(s0[j] - j0[j], 2) + j2[j] * j2[j] / 6.;
            result.w[1][j] = s0[j] * (0.5 * s0[j] + 0.5 * j0[j] + j2[j] / 6.);
            result.w[2][j] = 0.25 * s0[j] * s0[j];
            result.w[3][j] = -0.5 * s0[j] * j2[j];
        }
    } else if (A == 16) {
        const Grid s1 = transform(1, [&](double r) { return std::sqrt(2. * nu) * r * g(r); });
        for (int j = 0; j <= NKAPPA; j++) {
            result.w[0][j] = s1[j] * s1[j];
            result.w[1][j] = 0.5 * s1[j] * s1[j];
            result.w[3][j] = -0.5 * s1[j] * s1[j];
        }
    }
    return result;
}

/// Same for the square of the tensor operator without its isospin factor, summed over the three spin states of S = 1
Pairs tensor(int A, bool even) {
    Pairs result;
    const auto g = [](double r) { return tensor_fit(r) * ground(r); };
    if (even) {
        const Grid u = transform(2, g);
        if (A == 4) {
            for (int j = 0; j <= NKAPPA; j++) result.w[0][j] = 24. * u[j] * u[j];
            return result;
        }
        const auto g2 = [&](double r) { return 2. * nu * r * r * g(r); };
        const Grid v = transform(2, [&](double r) { return (2. * nu * r * r / 3. - 1.) * g(r); }), g0 = transform(0, g2), g22 = transform(2, g2), g4 = transform(4, g2);
        for (int j = 0; j <= NKAPPA; j++) {
            const double b = g0[j] / 5. - 2. / 7. * g22[j] + 18. / 35. * g4[j];
            const double squares = g0[j] * g0[j] / 5. + 2. / 7. * g22[j] * g22[j] + 18. / 35. * g4[j] * g4[j];
            result.w[0][j] = 36. * (2. / 3. * u[j] * u[j] + 0.5 * std::pow(u[j] - v[j], 2) + squares / 9.);
            result.w[1][j] = 36. * u[j] * (u[j] / 3. + v[j] / 3. + b / 9.);
            result.w[2][j] = 36. * u[j] * u[j] / 6.;
            result.w[3][j] = -36. * u[j] * b / 3.;
        }
    } else if (A == 16) {
        const auto g1 = [&](double r) { return std::sqrt(2. * nu) * r * g(r); };
        const Grid h1 = transform(1, g1), h3 = transform(3, g1);
        for (int j = 0; j <= NKAPPA; j++) {
            const double y = 2. / 3. * (0.4 * h1[j] * h1[j] + 0.6 * h3[j] * h3[j]), x = 2. / 3. * std::pow(0.4 * h1[j] - 0.6 * h3[j], 2);
            result.w[0][j] = 36. * y;
            result.w[1][j] = 9. * (y + x);
            result.w[3][j] = 9. * (y - 3. * x);
        }
    }
    return result;
}

enum Column { MF, CORR, TOTAL, CENTRAL, TENSOR, SPIN, CT, CS, TS, COLUMNS };
const char* const names[COLUMNS] = {"mean field", "correlated", "total", "central", "tensor", "spin-isospin", "central-tensor", "central-spin-isospin", "tensor-spin-isospin"};

/// The independent distributions of the pp (= nn) and np pairs, not divided by the norms
struct Reference {
    std::array<Pairs, 2> mean, central, spin, both, tens; ///< [0]: pp, [1]: np
    Reference(int A, options::Central type) {
        const auto g = type == options::Central::HardCore ? min_central_fit_Hard : min_central_fit_VMC;
        const Pairs even = scalar(A, true, [](double) { return 1.; }), odd = scalar(A, false, [](double) { return 1.; });
        const auto fill = [&](std::array<Pairs, 2>& target, bool c, bool s) {
            // (4S-3)(4T-3): -3 for even l, 1 (S = T = 1) and 9 (S = T = 0) for odd l; the function with a sign: min_central = -g_c
            const auto f = [=](int st) { return [=](double r) { return 1. + (c ? g(r) : 0.) + (s ? st * spinisospin_fit(r) : 0.); }; };
            const Pairs e = scalar(A, true, f(-3)), o1 = scalar(A, false, f(1)), o9 = scalar(A, false, f(9));
            // states (2S+1)(2T+1): T = 1 has 3 (even) and 9 (odd), one third of them pp; T = 0 (np only) has 3 and 1
            target[0].add(1., e), target[0].add(3., o1), target[0].add(-1., even), target[0].add(-3., odd);
            target[1].add(4., e), target[1].add(3., o1), target[1].add(1., o9), target[1].add(-4., even), target[1].add(-4., odd);
        };
        mean[0].add(1., even), mean[0].add(3., odd), mean[1].add(4., even), mean[1].add(4., odd);
        fill(central, true, false), fill(spin, false, true), fill(both, true, true);
        const Pairs te = tensor(A, true), to = tensor(A, false); // (4T-3)^2 = 9 for T = 0 (even l), 1 for T = 1 (odd l)
        tens[0].add(1., to), tens[1].add(1., to), tens[1].add(9., te);
    }
    double norm(int c, int A) const { return 1. + (both[c].number() + tens[c].number()) / (mean[c].number() / (A - 1)); }
    std::array<double, COLUMNS> row(int c, int A, double p) const {
        std::array<double, COLUMNS> r{};
        r[MF] = mean[c].distribution(p) / (A - 1);
        r[CENTRAL] = central[c].distribution(p);
        r[SPIN] = spin[c].distribution(p);
        r[TENSOR] = tens[c].distribution(p);
        r[CS] = both[c].distribution(p) - r[CENTRAL] - r[SPIN];
        r[CORR] = r[CENTRAL] + r[SPIN] + r[TENSOR] + r[CS];
        r[TOTAL] = r[MF] + r[CORR];
        return r;
    }
};

/// Largest deviation of every column in units of the maximum of the reference column
struct Deviations {
    std::array<double, COLUMNS> largest{}, maximum{};
    int points = 0;
    void add(const std::array<double, COLUMNS>& code, const std::array<double, COLUMNS>& reference) {
        for (int c = 0; c < COLUMNS; c++) {
            largest[c] = std::max(largest[c], std::fabs(code[c] - reference[c]));
            maximum[c] = std::max(maximum[c], std::fabs(reference[c]));
        }
        points++;
    }
    void check(const std::string& what, double tolerance) const {
        CHECK(points > 0);
        for (int c = 0; c < COLUMNS; c++) {
            const double scale = maximum[c] > 0. ? maximum[c] : maximum[TOTAL]; // the terms with one tensor operator vanish
            std::printf("%-22s %-22s maximum %.3e  deviation %.1e\n", what.c_str(), names[c], maximum[c], largest[c] / scale);
            CHECK(largest[c] <= tolerance * scale);
        }
    }
};

/// density_iso_ob3 with its integrand tables evaluated on a finer grid in P than write() uses (same combination of the tables)
class Fine : public density_iso_ob3 {
public:
    Fine(NucleusIso* nucleus, const options::Settings& s) : density_iso_ob3(nucleus, IsoMatrixElement(1., 1., 1., 1.), s), settings(s) {
        for (auto& t : tables) t.reset(new density_iso_ob_integrand3(nu));
        dens_ob_params dop = {0., -1, -1, -1, -1, tables[0].get(), tables[1].get(), tables[2].get(), tables[3].get(), tables[4].get(), tables[5].get(), tables[6].get(), tables[7].get(), tables[8].get(), tables[9].get()};
        fill_projected(dop);
    }
    /// pp ([0]) and np ([1], protons + neutrons) distribution, not divided by the norm
    std::array<std::array<double, COLUMNS>, 2> rows(double p) {
        const double step = 0.02, unit = 2. / M_PI * std::sqrt(8.);
        density_ob_integrand_cf cf0(A, p, nothing, nu, step), cft(A, p, speedy::tensor_fit2, nu, step), cfs(A, p, speedy::spinisospin_fit2, nu, step);
        density_ob_integrand_cf cfc(A, p, settings.hard() ? speedy::min_central_fit2_Hard : speedy::min_central_fit2_VMC, nu, step);
        enum { I0, IC, IT, IS, ICC, ICT, ITT, ISS, ICS, IST };
        std::array<IsoMatrixElement, COLUMNS> m;
        m[MF] = tables[I0]->get(cf0, cf0) * (1. / (A - 1));
        m[CENTRAL] = tables[IC]->get(cfc, cf0) + tables[ICC]->get(cfc, cfc);
        m[TENSOR] = tables[IT]->get(cft, cf0) + tables[ITT]->get(cft, cft);
        m[SPIN] = tables[IS]->get(cfs, cf0) + tables[ISS]->get(cfs, cfs);
        m[CT] = tables[ICT]->get(cfc, cft);
        m[CS] = tables[ICS]->get(cfc, cfs);
        m[TS] = tables[IST]->get(cfs, cft);
        m[CORR] = m[CENTRAL] + m[TENSOR] + m[SPIN] + m[CT] + m[CS] + m[TS];
        m[TOTAL] = m[MF] + m[CORR];
        std::array<std::array<double, COLUMNS>, 2> r;
        for (int c = 0; c < COLUMNS; c++) {
            r[0][c] = unit * m[c].getValue(0);
            r[1][c] = unit * (m[c].getValue(2) + m[c].getValue(3));
        }
        return r;
    }
private:
    static double nothing(double) { return 1.; }
    options::Settings settings;
    std::array<std::unique_ptr<density_iso_ob_integrand3>, 10> tables;
};

/// Closed form of the mean field, normalised to A nucleons with p^2 dp
double closed_form(int A, double p) {
    const double y = p * p / nu;
    return 16. / std::sqrt(M_PI) / std::pow(nu, 1.5) * std::exp(-y) * (A == 4 ? 1. : A == 16 ? 1. + 2. * y : 2.5 + 2. * y * y);
}
}

int main(int argc, char** argv) {
    const std::string which = argc == 2 ? argv[1] : "";
    const int A = which == "He4" ? 4 : which == "O16" ? 16 : which == "Ca40" ? 40 : 0;
    if (!A) { std::cerr << "usage: test_obmd_shape He4|O16|Ca40" << std::endl; return 2; }
    provenance::init(argc, argv);
    options::Settings settings;
    nu = settings.nu(A);
    char name[] = "/tmp/lca_obmd_shape_XXXXXX";
    const std::string dir = mkdtemp(name);
    NucleusIso nucleus(DATA_MOSH_DIR, dir, A, A / 2);

    { // mean field, closed form
        options::Settings uncorrelated = settings;
        uncorrelated.corr = options::Correlations(false, false, false);
        Fine fine(&nucleus, uncorrelated);
        double worst = 0., worst_pairs = 0.;
        const Pairs even = scalar(A, true, [](double) { return 1.; }), odd = scalar(A, false, [](double) { return 1.; });
        for (double p : {0., 0.3, 0.6, 1., 1.5, 2., 3.}) {
            const auto r = fine.rows(p);
            worst = std::max(worst, std::fabs(2. * r[0][MF] + r[1][MF] - closed_form(A, p)) / closed_form(A, 0.5));
            if (A < 40) worst_pairs = std::max(worst_pairs, std::fabs((6. * even.distribution(p) + 10. * odd.distribution(p)) / (A - 1) - closed_form(A, p)) / closed_form(A, 0.5));
        }
        std::cout << "mean field, closed form: deviation " << worst << ", from the pair states: " << worst_pairs << std::endl;
        CHECK(worst < 1e-3);       // interpolation in P
        CHECK(worst_pairs < 1e-7);
    }
    if (A < 40)
        for (options::Central type : {options::Central::HardCore, options::Central::VMC}) {
            settings.central = type;
            const std::string label = settings.hard() ? "hard " : "VMC ";
            const Reference reference(A, type);
            const IsoMatrixElement norm = driver::total_norm(nucleus, settings);
            const double norms[2] = {reference.norm(0, A), reference.norm(1, A)};
            CHECK_NEAR(norms[0], norm.getValue(0), 1e-4); // the integral over kappa ends at 14 fm^-1 (hard core: 5e-5 beyond)
            CHECK_NEAR(norms[1], norm.getValue(2), 1e-4);
            // 1. fine grid in P
            Fine fine(&nucleus, settings);
            Deviations pp, np;
            for (double p : {0., 0.2, 0.4, 0.7, 1., 1.4, 1.9, 2.5, 3.3, 4.5}) {
                const auto r = fine.rows(p);
                pp.add(r[0], reference.row(0, A, p));
                np.add(r[1], reference.row(1, A, p));
            }
            pp.check(label + "pp fine", 1e-3);
            np.check(label + "np fine", 1e-3);
            // 2. the files of the drivers: all nucleons, each channel divided by its norm
            double mf, corr;
            const std::vector<std::string> files = layout::tree_files("obmd", dir, which, settings);
            density_iso_ob3(&nucleus, norm, settings).write_files(files, mf, corr);
            std::ifstream in(files[6]);
            std::string line;
            Deviations all;
            while (std::getline(in, line)) {
                if (line.empty() || line[0] == '#') continue;
                std::istringstream s(line);
                double p;
                s >> p;
                std::array<double, COLUMNS> row, expected;
                for (int c : {MF, CORR, TOTAL, CENTRAL, TENSOR, SPIN, CT, CS, TS}) s >> row[c];
                if (!s) break;
                const auto a = reference.row(0, A, p), b = reference.row(1, A, p);
                for (int c = 0; c < COLUMNS; c++) expected[c] = 2. * a[c] / norms[0] + b[c] / norms[1];
                all.add(row, expected);
            }
            CHECK(all.points == 50);
            all.check(label + "all file", 1e-2);
        }
    std::filesystem::remove_all(dir);
    return test_report();
}
