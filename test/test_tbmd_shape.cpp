// Test: shape of the two-body momentum distributions n2(k) (lca::TripletRelativeDensity) and n2(k, P) (lca::PairSumDensity) against an independent calculation.
//
//   test_tbmd_shape He4 | O16 | Ca40 [vmc]   (Ca40: mean field only, closed form; vmc: VMC central correlation, a = 40, b = 10, divided by a norm)
//
// For nuclei with closed LS shells the distributions can be written down without coupled pair states, Moshinsky brackets or 3j symbols:
//  - x = (r1 - r2)/sqrt(2), X = (r1 + r2)/sqrt(2) are oscillator coordinates with the same nu as r1, r2. The spatial states of an ordered pair,
//    summed over all magnetic quantum numbers, are the products (relative n l; c.m. N L) with the weights in pair_states(). For 16O the
//    0p0p pairs follow from a1 = (A + a)/sqrt(2), a2 = (A - a)/sqrt(2) for the creation operators; the l = L = 0 states with two quanta appear
//    in the combination (0s;1s) - (1s;0s), whose interference is visible in n2(k, P) and drops out of n2(k).
//  - antisymmetry: l + S + T odd, each (S, T) with (2S+1)(2T+1) states.
//  - two-body part: the relative function phi becomes [1 - g_c + f_s (4S-3)(4T-3)] phi for the same l plus the tensor part, for which only the
//    squares of the angular matrix elements of S12 summed over j occur (the interference with the other two averages to zero).
//  - three-body part (4He only, all nucleons in 0s): the pair 12 is measured and 23 is correlated. k12 is a sum of independent momenta: that of the
//    relative motion of 23 (correlated) and two Gaussian ones, so the distribution is the folding of the correlated relative distribution of a
//    pair with a Gaussian. There are 6 pairs with 4 correlated pairs each that share one nucleon.
// The Fourier-Bessel transforms are done numerically in this file; only the fitted correlation functions are taken from the library.
//
// Tolerances: lca::TripletRelativeDensity writes 4 digits, lca::PairSumDensity 6; the values themselves (16O part) agree to 1e-8.
#include "check.h"
#include "triplet_relative_density.h"
#include "pair_sum_density.h"
#include "correlation_functions.h"
#include "driver.h"
#include "nucleus_iso.h"
#include "nucleusall.h"
#include "pair_density.h"
#include "provenance.h"
#include <gsl/gsl_sf_bessel.h>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

static double nu; ///< oscillator parameter [fm^-2]
static options::Settings settings; ///< of the classes under test; default: hard core, a = 45, b = 25

/// Radial oscillator function (0s, 0p, 0d, 1s), normalised with x^2 dx, positive at small x
static double oscillator(int n, int l, double x) {
    const double y = nu * x * x, gauss = std::exp(-0.5 * y) * std::pow(nu, 0.75) * 2. / std::pow(M_PI, 0.25);
    if (n == 0 && l == 0) return gauss;
    if (n == 0 && l == 1) return gauss * std::sqrt(2. / 3. * y);
    if (n == 0 && l == 2) return gauss * std::sqrt(4. / 15.) * y;
    return gauss * std::sqrt(1.5) * (1. - 2. / 3. * y);
}

enum Function { NONE, CENTRAL, TENSOR, SPINISOSPIN };

/// Fourier-Bessel transform of order lp of (correlation function) x (oscillator function n l), Simpson rule, stored per argument
static double transform(Function f, int n, int l, int lp, double p) {
    static std::map<std::tuple<int, int, int, int, double>, double> done;
    const auto key = std::make_tuple(int(f), n, l, lp, p);
    const auto it = done.find(key);
    if (it != done.end()) return it->second;
    const int steps = 3000;
    const double h = 14. / steps; // the functions are below 1e-12 at 14 fm
    double sum = 0.;
    for (int i = 1; i < steps; i++) {
        const double x = i * h; // the fits are functions of x = |r1 - r2| / sqrt(2), see correlation_functions.h
        const double corr = f == NONE ? 1. : f == CENTRAL ? (settings.hard() ? lca::min_central_fit_Hard(x) : lca::min_central_fit_VMC(x)) : f == TENSOR ? lca::tensor_fit(x) : lca::spinisospin_fit(x);
        sum += (i % 2 ? 4. : 2.) * x * x * corr * oscillator(n, l, x) * gsl_sf_bessel_jl(lp, p * x);
    }
    return done[key] = sum * h / 3. * std::sqrt(2. / M_PI);
}

struct Component { double c; int n, l, N, L; };
struct PairState { double weight; std::vector<Component> parts; };

/// Spatial states of the ordered pairs, summed over the magnetic quantum numbers; the weights add up to (A/4)^2
static std::vector<PairState> pair_states(int A) {
    std::vector<PairState> s = {{1., {{1., 0, 0, 0, 0}}}};
    if (A == 16) {
        const double c = std::sqrt(0.5);
        s.push_back({3., {{1., 0, 0, 0, 1}}});                       // 0s0p
        s.push_back({3., {{1., 0, 1, 0, 0}}});
        s.push_back({2.5, {{1., 0, 0, 0, 2}}});                      // 0p0p
        s.push_back({2.5, {{1., 0, 2, 0, 0}}});
        s.push_back({3., {{1., 0, 1, 0, 1}}});
        s.push_back({1., {{c, 0, 0, 1, 0}, {-c, 1, 0, 0, 0}}});
    }
    return s;
}

struct Switches { bool c, t, s; };

/// sum over j of (2j+1)/(3(2l+1)) |<lp 1 j|S12|l 1 j>|^2
static double tensor_strength(int l, int lp) {
    double sum = 0.;
    for (int j = std::max(0, l - 1); j <= l + 1; j++) {
        double me = 0.;
        if (lp == l) me = (j == l && l > 0) ? 2. : j == l + 1 ? -2. * l / (2. * l + 3.) : l > 0 ? -2. * (l + 1.) / (2. * l - 1.) : 0.;
        else if (std::abs(lp - l) == 2 && j == (l + lp) / 2) me = 6. * std::sqrt(j * (j + 1.)) / (2. * j + 1.);
        sum += (2. * j + 1.) / (3. * (2. * l + 1.)) * me * me;
    }
    return sum;
}

/// Distribution in the oscillator momenta p (relative) and Q (c.m.) of the pairs with spin S, isospin T; Q < 0: integrated over Q.
/// corr = false: mean field, true: the two-body correlated part
static double two_body(int A, double p, double Q, int S, int T, bool corr, Switches on) {
    const int iso = 4 * T - 3, spin = 4 * S - 3;
    double sum = 0.;
    for (const PairState& state : pair_states(A)) {
        const int l = state.parts[0].l;
        if ((l + S + T) % 2 == 0) continue;
        // amplitude per c.m. state (added coherently at fixed Q, the c.m. functions are orthogonal otherwise)
        const auto square = [&](const std::function<double(int)>& relative) {
            double amplitude = 0., squares = 0.;
            for (const Component& q : state.parts) {
                const double a = q.c * relative(q.n);
                squares += a * a;
                if (Q >= 0.) amplitude += a * transform(NONE, q.N, q.L, q.L, Q);
            }
            return Q >= 0. ? amplitude * amplitude : squares;
        };
        const auto bare = [&](int n) { return transform(NONE, n, l, l, p); };
        double value = square(bare);
        if (corr) {
            value = square([&](int n) { return bare(n) + (on.c ? transform(CENTRAL, n, l, l, p) : 0.) + (on.s ? spin * iso * transform(SPINISOSPIN, n, l, l, p) : 0.); }) - value;
            if (on.t && S == 1)
                for (int lp = l % 2; lp <= l + 2; lp += 2)
                    value += iso * iso * tensor_strength(l, lp) * square([&](int n) { return transform(TENSOR, n, l, lp, p); });
        }
        sum += state.weight * (2 * S + 1) * (2 * T + 1) * value;
    }
    return sum;
}

/// Three-body correlated part of 4He: correlated relative distribution of the pair 23 folded with the Gaussian of the other two momenta
static double three_body(double q, Switches on) {
    const double variance = 3. * nu / 8.;
    const int steps = 600;
    const double h = 18. / steps;
    double sum = 0.;
    for (int i = 1; i < steps; i++) {
        const double p = i * h, s = 0.5 * p, z = q * s / variance;
        const double kernel = 4. * M_PI * std::pow(2. * M_PI * variance, -1.5)
                              * (z < 1e-8 ? std::exp(-(q * q + s * s) / (2. * variance)) : (std::exp(-(q - s) * (q - s) / (2. * variance)) - std::exp(-(q + s) * (q + s) / (2. * variance))) / (2. * z));
        sum += (i % 2 ? 4. : 2.) * p * p * kernel * (two_body(4, p, -1., 1, 0, true, on) + two_body(4, p, -1., 0, 1, true, on));
    }
    return 4. * sum * h / 3.;
}

static const int all = -1; ///< no selection

/// Sum over the (S, T) of two_body
static double total(int A, double p, double Q, bool corr, Switches on) {
    double sum = 0.;
    for (int S = 0; S < 2; S++)
        for (int T = 0; T < 2; T++) sum += two_body(A, p, Q, S, T, corr, on);
    return sum;
}

/// Closed form of the mean field in the oscillator momenta p, Q (manual, section "Two-body momentum distributions of closed-shell nuclei")
static double closed_form(int A, double p, double Q) {
    const double y = p * p / nu, Y = Q * Q / nu, s = 0.5 * (y + Y), d = y * Y;
    double f = 6.;
    if (A == 16) f = 6. + 20. * y + 12. * Y + 6. * y * y + 6. * Y * Y + 28. / 3. * d;
    if (A == 40) {
        const double exchange = 2.5 - 2. * y + 0.5 * (Y - y) * (Y - y);
        f = 8. * (6.25 + 10. * s * s + 10. / 3. * d + 4. * s * s * s * s - 8. / 3. * s * s * d + 0.8 * d * d) - 2. * exchange * exchange;
    }
    return 16. / (M_PI * nu * nu * nu) * std::exp(-y - Y) * f;
}

/// Largest deviation of a column, relative to the value and to the maximum of the column
class Deviation {
public:
    explicit Deviation(const std::string& name) : name(name) {}
    void add(double x, double value, double reference) { points.push_back({x, value, reference}); }
    /// every point within relative * |reference| + absolute * maximum
    void check(double relative, double absolute) const {
        double maximum = 0., worst = 0., at = 0.;
        for (const auto& p : points) maximum = std::max(maximum, std::fabs(p[2]));
        for (const auto& p : points) {
            const double d = std::fabs(p[1] - p[2]) / (relative * std::fabs(p[2]) + absolute * maximum + 1e-14);
            if (d > worst) { worst = d; at = p[0]; }
        }
        std::cout << name << ": " << points.size() << " points, maximum " << maximum << ", largest deviation " << worst << " of the tolerance at " << at << std::endl;
        CHECK(worst < 1.);
        CHECK(points.size() > 0);
    }
private:
    std::string name;
    std::vector<std::array<double, 3>> points;
};

/// Rows of numbers of a file written by the two classes
static std::vector<std::vector<double>> read(const std::string& dir, const std::string& start) {
    std::vector<std::vector<double>> rows;
    for (const auto& entry : std::filesystem::directory_iterator(dir)) {
        if (entry.path().filename().string().rfind(start, 0) != 0) continue;
        std::ifstream in(entry.path());
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream s(line);
            std::vector<double> row;
            double v;
            while (s >> v) row.push_back(v);
            if (!row.empty()) rows.push_back(row);
        }
    }
    return rows;
}

int main(int argc, char** argv) {
    const std::string which = argc >= 2 ? argv[1] : "";
    if ((which != "He4" && which != "O16" && which != "Ca40") || argc > 3 || (argc == 3 && std::string(argv[2]) != "vmc")) { std::cerr << "usage: test_tbmd_shape He4|O16|Ca40 [vmc]" << std::endl; return 2; }
    const int A = which == "He4" ? 4 : which == "O16" ? 16 : 40;
    settings.qmax = lca::TripletRelativeDensity::QMAX;
    double norm = 1.;
    if (argc == 3) {
        settings.central = options::Central::VMC;
        settings.a = 40.;
        settings.b = 10.;
        norm = driver::pair_norm({A, A / 2, which}, settings);
    }
    nu = 938. * (settings.a * std::pow(A, -1. / 3.) - settings.b * std::pow(A, -2. / 3.)) / 197.327 / 197.327;
    provenance::init(argc, argv);
    char name[] = "/tmp/lca_tbmd_shape_XXXXXX";
    const std::string dir = mkdtemp(name);
    Nucleusall nucleus(DATA_MOSH_DIR, dir, A, A / 2);
    const Switches full = {true, true, true};
    // p = sqrt(2) k, Q = P / sqrt(2): the volume elements p^2 dp Q^2 dQ = k^2 dk P^2 dP are the same, n2(k) alone has the factor sqrt(8)
    if (A == 40) {
        lca::PairSumDensity td(&nucleus, settings, norm);
        Deviation td_mf("n2(k,P) mean field, closed form");
        for (double p : {0., 0.35, 0.7, 1.2, 1.9})
            for (double Q : {0., 0.3, 0.6, 1.1, 1.6}) {
                lca::PairSumParams params = {p, Q};
                td_mf.add(p, td.sum_me(params), closed_form(A, p, Q) / norm);
            }
        td_mf.check(1e-6, 1e-6);
    } else if (A == 4) {
        double mf, b2, b3;
        lca::TripletRelativeDensity(&nucleus, settings, norm).write(dir.c_str(), "He4", -1, -1, -1, -1, -1, -1, &mf, &b2, &b3);
        CHECK_NEAR((mf + b2 + b3) / 6., (norm == 1. ? driver::pair_norm({4, 2, which}, settings) : 1.), 3e-3); // the norm; the k grid is finite
        const Switches c = {true, false, false}, t = {false, true, false}, s = {false, false, true}, cs = {true, false, true};
        Deviation rel_mf("n2(k) mean field"), rel_2b("n2(k) two-body"), rel_3b("n2(k) three-body"), rel_c("n2(k) central"), rel_t("n2(k) tensor"), rel_s("n2(k) spin-isospin"), rel_cs("n2(k) central x spin-isospin");
        const auto rows = read(dir, "dens_rel.");
        CHECK(rows.size() == 50);
        for (const auto& r : rows) {
            const double k = r[0], p = std::sqrt(2.) * k, f = std::sqrt(8.) / norm;
            const auto both = [&](Switches on) { return f * (total(4, p, -1., true, on) + three_body(p, on)); };
            rel_mf.add(k, r[1], f * total(4, p, -1., false, full));
            rel_2b.add(k, r[2], f * total(4, p, -1., true, full));
            rel_3b.add(k, r[3], f * three_body(p, full));
            rel_c.add(k, r[5], both(c));
            rel_t.add(k, r[6], both(t));
            rel_s.add(k, r[7], both(s));
            rel_cs.add(k, r[9], both(cs) - both(c) - both(s));
        }
        for (const Deviation* d : {&rel_mf, &rel_2b, &rel_3b, &rel_c, &rel_t, &rel_s, &rel_cs}) d->check(6e-4, 1e-6);
        NucleusIso iso(DATA_MOSH_DIR, dir, A, A / 2);
        const options::PairGrid pair_grid;
        lca::PairOutput out;
        out.norm = norm;
        out.normalised = norm != 1.;
        const lca::PairDensity density(iso, settings, pair_grid.k(), pair_grid.P(), 0);
        for (const lca::PairDensity::Type type : {lca::PairDensity::PP, lca::PairDensity::NN, lca::PairDensity::NP}) {
            out.type = type;
            lca::write_pair_density(lca::pair_density_file(dir, which, settings, pair_grid, out, false), density, nullptr, out, settings, A, A / 2);
        }
        Deviation td_mf("n2(k,P) mean field"), td_2b("n2(k,P) two-body");
        auto grid = read(dir, "dens_td.11."); // all pairs: the sum of the three files
        for (const char* file : {"dens_td.-1-1.", "dens_td.-11."}) {
            const auto more = read(dir, file);
            CHECK(more.size() == grid.size());
            for (size_t i = 0; i < std::min(grid.size(), more.size()); i++) {
                grid[i][2] += more[i][2];
                grid[i][3] += more[i][3];
            }
        }
        CHECK(grid.size() == 10000);
        for (const auto& r : grid) {
            const double P = r[0], k = r[1];
            td_mf.add(k, r[2], total(4, std::sqrt(2.) * k, P / std::sqrt(2.), false, full) / norm);
            td_2b.add(k, r[3], total(4, std::sqrt(2.) * k, P / std::sqrt(2.), true, full) / norm);
        }
        td_mf.check(1e-5, 1e-8);
        td_2b.check(1e-5, 1e-8);
    } else {
        lca::TripletRelativeDensity rel(&nucleus, settings, norm);
        lca::PairSumDensity td(&nucleus, settings, norm);
        Deviation td_mf("n2(k,P) mean field"), td_2b("n2(k,P) two-body"), td_closed("n2(k,P) mean field, closed form");
        for (int S = 0; S < 2; S++)
            for (int T = 0; T < 2; T++) {
                const std::string st = " S=" + std::to_string(S) + " T=" + std::to_string(T);
                Deviation rel_mf("n2(k) mean field" + st), rel_2b("n2(k) two-body" + st);
                for (double p : {0., 0.337, 0.71, 1.2, 1.923, 2.8, 4.04, 5.5}) {
                    lca::TripletRelativeParams params = {p, all, all, all, all, S, T, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
                    rel_mf.add(p, rel.sum_me(params), two_body(A, p, -1., S, T, false, full) / norm);
                    rel_2b.add(p, rel.sum_me_corr_coefs(params), two_body(A, p, -1., S, T, true, full) / norm);
                }
                rel_mf.check(1e-8, 1e-8);
                rel_2b.check(1e-8, 1e-8);
            }
        for (double p : {0.35, 0.7, 1.2, 2.8, 4.})
            for (double Q : {0., 0.3, 0.6, 1.1}) {
                lca::PairSumParams params = {p, Q};
                const double mf = td.sum_me(params);
                td_mf.add(p, mf, total(A, p, Q, false, full) / norm);
                td_closed.add(p, mf, closed_form(A, p, Q) / norm);
                td_2b.add(p, td.sum_me_corr(params), total(A, p, Q, true, full) / norm);
            }
        td_mf.check(1e-8, 1e-8);
        td_2b.check(1e-8, 1e-8);
        td_closed.check(1e-8, 1e-8);
    }
    std::filesystem::remove_all(dir);
    return test_report();
}
