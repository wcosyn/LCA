// Test: shape of the three-body part of n2(k) (lca::TripletRelativeDensity) for p-shell nuclei against an independent calculation.
//
// Also n2(k, P, theta) from the same amplitudes at a point: mean field and two-body part (lca::PairDensity) and, per type of the measured pair, the three-body
// part (lca::SpectatorDensity), also for every total spin and isospin of the measured pair.
//
//   test_tbmd_threebody He4 | C12 | O16 [vmc|hardcore] [print]   (vmc: VMC central correlation, a = 40, b = 10)
//
// The nuclei are Slater determinants of closed j shells with N = Z (4He: 0s, 12C: 0s 0p3/2, 16O: 0s 0p). The pair 12 is correlated, the
// pair 23 is measured (manual, section "Two-body momentum distributions of closed-shell nuclei", "p shell"):
//   n(s) = 2 sqrt(2) int dOmega_s d^3kappa d^3K sum_abc sum_perm (-1)^perm [ <abc|(1 + l12)^+ ... (1 + l12)|perm abc> - <abc|...|perm abc> ],
// everything at one point (p1, p2, p3) in momentum space, with kappa = (p1 - p2)/sqrt(2), K = (p1 + p2)/sqrt(2), s = (p2 - p3)/sqrt(2).
//  - Orbitals: Cartesian oscillator functions 0s and 0p_x,y,z times spin, combined to j shells. A product of two of them is a polynomial in the
//    relative and c.m. coordinates, on whose relative part l12 = -g_c + f_t S12 tau.tau + f_s sigma.sigma tau.tau acts.
//  - A polynomial in r is a derivative in kappa: FT[r_i r_j ... g(r)] = (i d_i)(i d_j) ... G(kappa), with G^(m) = ((1/kappa) d/dkappa)^m G
//    = (-1)^m sqrt(2/pi) int dr r^(2+2m) g(r) j_m(kappa r)/(kappa r)^m.
//  - The integrand is a polynomial times a Gaussian in K: exact with a Gauss-Hermite rule. The density is invariant under rotations, so s is taken
//    along z and kappa in the xz plane; two numerical integrals are left.
// No triplets, Jacobi coordinates, Moshinsky brackets, 3j symbols or multipole expansion; only the fitted correlation functions are taken from the
// library. The same amplitudes give the two-body part, which is included in the columns per correlation function.
//
// Tolerance: lca::TripletRelativeDensity writes 4 digits (5e-4). The 16O case takes about a minute and is not part of ctest; 12C is sensitive to the same terms and, unlike 16O, to the linear tensor and tensor x spin-isospin terms.
#include "check.h"
#include "correlation_functions.h"
#include "triplet_relative_density.h"
#include "driver.h"
#include "nucleus_iso.h"
#include "nucleusall.h"
#include "pair_density.h"
#include "provenance.h"
#include "spectator_density.h"
#include "threebodycoef.h"
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_bessel.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

using Complex = std::complex<double>;
using Spin4 = std::array<std::array<Complex, 4>, 4>; ///< operator on the spins of two nucleons, index 2*s1 + s2 (0 = up)
using Vec = std::array<double, 3>;

static const Complex I(0., 1.);
using Channels = lca::SpectatorDensity::Channels; ///< a value for every choice of the charges of nucleons 1, 2 and 3
static double nu; ///< oscillator parameter [fm^-2]
static options::Settings settings; ///< of the class under test; default: hard core, a = 45, b = 25

enum Term { BARE, CENTRAL, TENSOR, SPINISOSPIN, TERMS };

struct Rule { std::vector<double> x, w; };

/// Gauss-Legendre rule on [a, b], or (hermite) Gauss-Hermite rule with weight exp(-x^2)
static Rule rule(int n, double a, double b, bool hermite = false) {
    gsl_integration_fixed_workspace* w = gsl_integration_fixed_alloc(hermite ? gsl_integration_fixed_hermite : gsl_integration_fixed_legendre, n, a, b, 0., 0.);
    const double *x = gsl_integration_fixed_nodes(w), *y = gsl_integration_fixed_weights(w);
    const Rule r = {std::vector<double>(x, x + n), std::vector<double>(y, y + n)};
    gsl_integration_fixed_free(w);
    return r;
}

/// j_m(z) / z^m
static double reduced_bessel(int m, double z) {
    if (z > 0.3) return gsl_sf_bessel_jl(m, z) / std::pow(z, m);
    double term = 1., sum = 0.;
    for (int i = 1; i <= m; i++) term /= 2. * i + 1.;
    for (int i = 0; i < 9; i++) { sum += term; term *= -0.5 * z * z / ((i + 1.) * (2. * (m + i) + 3.)); }
    return sum;
}


/// sigma_1k sigma_2l
static Spin4 sigma_sigma(int k, int l) {
    static const Complex pauli[3][2][2] = {{{0., 1.}, {1., 0.}}, {{0., -I}, {I, 0.}}, {{1., 0.}, {0., -1.}}};
    Spin4 m{};
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) m[i][j] = pauli[k][i / 2][j / 2] * pauli[l][i % 2][j % 2];
    return m;
}

/// Relative functions of one correlation term at one kappa: Fourier transforms of g, r_i g, r_i r_j g with their spin operators; index 0 = no factor, 1..3 = r_x,y,z
struct Relative { Spin4 one[4][4]; };

/// i d_i i d_j ... of G for the given Cartesian indices; G[m] = ((1/kappa) d/dkappa)^m G
static Complex derivative(const std::vector<int>& index, const Vec& kappa, const std::array<double, 5>& G) {
    // sum over all ways to pair some of the indices (delta) and give a factor kappa to the others
    struct Pairing {
        static double sum(std::vector<int> rest, const Vec& kappa, const std::array<double, 5>& G, size_t order) {
            if (rest.empty()) return G.at(order);
            const int i = rest.back();
            rest.pop_back();
            double value = kappa[i] * sum(rest, kappa, G, order + 1);
            for (size_t j = 0; j < rest.size(); j++) {
                if (rest[j] != i) continue;
                std::vector<int> other = rest;
                other.erase(other.begin() + j);
                value += sum(other, kappa, G, order + 1);
            }
            return value;
        }
    };
    static const Complex phase[4] = {1., I, -1., -I};
    return phase[index.size() % 4] * Pairing::sum(index, kappa, G, 0);
}

static Relative relative(Term term, const Vec& kappa) {
    static const Rule r = rule(160, 0., 14.);
    const double q = std::sqrt(kappa[0] * kappa[0] + kappa[1] * kappa[1] + kappa[2] * kappa[2]);
    static thread_local std::array<double, TERMS> last = {{-1., -1., -1., -1.}}; // the integral depends on |kappa| only: reused for the azimuths
    static thread_local std::array<std::array<double, 5>, TERMS> stored;
    std::array<double, 5>& G = stored[term];
    const bool known = std::fabs(q - last[term]) < 1e-13 * q;
    last[term] = q;
    if (!known) G.fill(0.);
    for (size_t i = 0; i < r.x.size() && !known; i++) {
        const double x = r.x[i];
        double g = std::exp(-0.5 * nu * x * x) * r.w[i] * x * x * std::sqrt(2. / M_PI);
        if (term == CENTRAL) g *= (settings.hard() ? lca::min_central_fit_Hard : lca::min_central_fit_VMC)(x);
        if (term == TENSOR) g *= lca::tensor_fit(x) / (x * x);
        if (term == SPINISOSPIN) g *= lca::spinisospin_fit(x);
        for (int m = 0; m < 5; m++) { G[m] += g * reduced_bessel(m, q * x); g *= -x * x; }
    }
    Relative result{};
    Spin4 unit{}, dot{};
    for (int i = 0; i < 4; i++) unit[i][i] = 1.;
    for (int k = 0; k < 3; k++) { const Spin4 m = sigma_sigma(k, k); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) dot[i][j] += m[i][j]; }
    for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++) {
            std::vector<int> index;
            if (a) index.push_back(a - 1);
            if (b) index.push_back(b - 1);
            const auto accumulate = [&](Complex f, const Spin4& op) { for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) result.one[a][b][i][j] += f * op[i][j]; };
            if (term == TENSOR) { // S12 = sum_kl r_k r_l / r^2 (3 sigma_1k sigma_2l - delta_kl sigma.sigma)
                for (int k = 0; k < 3; k++)
                    for (int l = 0; l < 3; l++) {
                        std::vector<int> all = index;
                        all.push_back(k);
                        all.push_back(l);
                        const Complex f = derivative(all, kappa, G);
                        accumulate(3. * f, sigma_sigma(k, l));
                        if (k == l) accumulate(-f, dot);
                    }
            } else accumulate(derivative(index, kappa, G), term == SPINISOSPIN ? dot : unit);
        }
    return result;
}

/// Occupied orbitals (same for protons and neutrons): coefficients of (0s, 0p_x, 0p_y, 0p_z) x (up, down), index 2*i + s
static std::vector<std::array<Complex, 8>> orbitals(int A) {
    std::vector<std::array<Complex, 8>> o(2);
    o[0][0] = o[1][1] = 1.;
    if (A == 16)
        for (int i = 2; i < 8; i++) { o.push_back({}); o.back()[i] = 1.; }
    if (A == 12) { // 0p3/2, with |1 +-1> = -+(x +- iy)/sqrt(2), |1 0> = z
        const double h = std::sqrt(0.5), t = std::sqrt(1. / 3.), u = std::sqrt(2. / 3.);
        std::array<Complex, 8> m{};
        m[2] = -h; m[4] = -h * I; o.push_back(m);                              // 3/2
        m = {}; m[6] = u; m[3] = -h * t; m[5] = -h * t * I; o.push_back(m);    // 1/2
        m = {}; m[7] = u; m[2] = h * t; m[4] = -h * t * I; o.push_back(m);     // -1/2
        m = {}; m[3] = h; m[5] = -h * I; o.push_back(m);                       // -3/2
    }
    return o;
}

using Matrix = std::vector<Complex>;       ///< n x n
using PairAmplitude = std::vector<std::array<Complex, 4>>; ///< [a*n + b][spin of 1 and 2]

/// l12 |a(1) b(2)> at (kappa, K) for all occupied a, b
static PairAmplitude pair_amplitude(const std::vector<std::array<Complex, 8>>& orb, const Relative& rel, const Vec& K) {
    const double K2 = K[0] * K[0] + K[1] * K[1] + K[2] * K[2], G = std::pow(nu, -1.5) * std::exp(-0.5 * K2 / nu);
    Complex cm[4][4]; // Fourier transforms of the c.m. functions 1, R_i, R_i R_j times exp(-nu R^2/2)
    cm[0][0] = G;
    for (int i = 0; i < 3; i++) {
        cm[i + 1][0] = cm[0][i + 1] = -I * K[i] / nu * G;
        for (int j = 0; j < 3; j++) cm[i + 1][j + 1] = -(K[i] * K[j] / nu / nu - (i == j ? 1. / nu : 0.)) * G;
    }
    const double norm = std::pow(nu / M_PI, 1.5), root = std::sqrt(nu);
    const size_t n = orb.size();
    std::vector<std::array<std::array<Complex, 4>, 8>> half(n, std::array<std::array<Complex, 4>, 8>{}); // first orbital transformed
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            // r1 = (R + r)/sqrt(2), r2 = (R - r)/sqrt(2), 0p_i = sqrt(2 nu) r_i 0s
            Complex c00 = 0., ci = 0., cj = 0., cij = 0.; // factors of the relative functions 1, r_i, r_j, r_i r_j
            if (!i && !j) c00 = cm[0][0];
            else if (!j) { c00 = root * cm[i][0]; ci = root * cm[0][0]; }
            else if (!i) { c00 = root * cm[j][0]; cj = -root * cm[0][0]; }
            else { c00 = nu * cm[i][j]; ci = nu * cm[j][0]; cj = -nu * cm[i][0]; cij = -nu * cm[0][0]; }
            for (int s = 0; s < 4; s++) { // spins of the uncorrelated state
                std::array<Complex, 4> v;
                for (int f = 0; f < 4; f++) v[f] = norm * (c00 * rel.one[0][0][f][s] + ci * rel.one[i][0][f][s] + cj * rel.one[0][j][f][s] + cij * rel.one[i][j][f][s]);
                for (size_t a = 0; a < n; a++) {
                    const Complex c = orb[a][2 * i + s / 2];
                    if (c != 0.) for (int f = 0; f < 4; f++) half[a][2 * j + s % 2][f] += c * v[f];
                }
            }
        }
    PairAmplitude result(n * n, std::array<Complex, 4>{});
    for (size_t a = 0; a < n; a++)
        for (size_t b = 0; b < n; b++)
            for (int t = 0; t < 8; t++)
                if (orb[b][t] != 0.) for (int f = 0; f < 4; f++) result[a * n + b][f] += orb[b][t] * half[a][t][f];
    return result;
}

/// Isospin trace over the three nucleons: sum <ta tb tc| (tau1.tau2)^m |perm(ta tb tc)>, perm = (order of the labels in the ket)
static double isospin_trace(int m, const std::array<int, 3>& perm) {
    double sum = 0.;
    for (int t = 0; t < 8; t++) {
        const int bra[3] = {t & 1, t >> 1 & 1, t >> 2 & 1}, ket[3] = {bra[perm[0]], bra[perm[1]], bra[perm[2]]};
        if (bra[2] != ket[2]) continue;
        // tau1.tau2 = 2 P12 - 1; its square is 3 - 2 tau1.tau2
        const double same = bra[0] == ket[0] && bra[1] == ket[1], swapped = bra[0] == ket[1] && bra[1] == ket[0], tau = 2. * swapped - same;
        sum += m == 0 ? same : m == 1 ? tau : 3. * same - 2. * tau;
    }
    return sum;
}

using Columns = std::array<double, 6>; ///< central, tensor, spin-isospin, c-t, c-s, t-s

/// Adds the products of all pairs of terms to the columns; f(x, y) = real part of <x|...|y>
template <class F>
static void add_columns(Columns& c, double w, F f) {
    c[0] += w * (2. * f(BARE, CENTRAL) + f(CENTRAL, CENTRAL));
    c[1] += w * (2. * f(BARE, TENSOR) + f(TENSOR, TENSOR));
    c[2] += w * (2. * f(BARE, SPINISOSPIN) + f(SPINISOSPIN, SPINISOSPIN));
    c[3] += w * 2. * f(CENTRAL, TENSOR);
    c[4] += w * 2. * f(CENTRAL, SPINISOSPIN);
    c[5] += w * 2. * f(TENSOR, SPINISOSPIN);
}

static int tau_power(int x) { return x == TENSOR || x == SPINISOSPIN; }

/// sum over a, b of <V_ab|U_ab> and <V_ab|U_ba>
static std::array<Complex, 2> direct_exchange(const PairAmplitude& V, const PairAmplitude& U, size_t n) {
    std::array<Complex, 2> r{};
    for (size_t a = 0; a < n; a++)
        for (size_t b = 0; b < n; b++)
            for (int f = 0; f < 4; f++) { r[0] += std::conj(V[a * n + b][f]) * U[a * n + b][f]; r[1] += std::conj(V[a * n + b][f]) * U[b * n + a][f]; }
    return r;
}

/// Two-body part (12 is correlated and measured) in kappa = |p1 - p2|/sqrt(2); the volume element is kappa^2 dkappa
static Columns two_body(int A, double kappa) {
    const auto orb = orbitals(A);
    const size_t n = orb.size();
    std::vector<Relative> rel;
    for (int x = 0; x < TERMS; x++) rel.push_back(relative(Term(x), {0., 0., kappa}));
    const Rule h = rule(4, 0., 1., true);
    Columns c{};
    for (int ix = 0; ix < 4; ix++) for (int iy = 0; iy < 4; iy++) for (int iz = 0; iz < 4; iz++) {
        const double root = std::sqrt(nu);
        const Vec K = {root * h.x[ix], root * h.x[iy], root * h.x[iz]};
        const double w = 0.5 * 4. * M_PI * std::pow(nu, 1.5) * h.w[ix] * h.w[iy] * h.w[iz] * std::exp((K[0] * K[0] + K[1] * K[1] + K[2] * K[2]) / nu);
        std::vector<PairAmplitude> V;
        for (int x = 0; x < TERMS; x++) V.push_back(pair_amplitude(orb, rel[x], K));
        add_columns(c, w, [&](int x, int y) {
            const auto s = direct_exchange(V[x], V[y], n);
            const int m = tau_power(x) + tau_power(y);
            return (s[0] * isospin_trace(m, {0, 1, 2}) - s[1] * isospin_trace(m, {1, 0, 2})).real() / 2.; // the third isospin is a spectator
        });
    }
    return c;
}

/// Pairs per k^2 dk P^2 dP dcos(theta), mean field [0] and two-body part [1], with kappa = sqrt(2) k along z and K = P/sqrt(2) in the xz plane
static std::array<double, 2> at_angle(int A, double k, double P, double theta) {
    const auto orb = orbitals(A);
    const Vec K = {P / std::sqrt(2.) * std::sin(theta), 0., P / std::sqrt(2.) * std::cos(theta)};
    std::vector<PairAmplitude> V;
    for (int x = 0; x < TERMS; x++) V.push_back(pair_amplitude(orb, relative(Term(x), {0., 0., std::sqrt(2.) * k}), K));
    const auto product = [&](int x, int y) {
        const auto s = direct_exchange(V[x], V[y], orb.size());
        const int m = tau_power(x) + tau_power(y);
        return (s[0] * isospin_trace(m, {0, 1, 2}) - s[1] * isospin_trace(m, {1, 0, 2})).real() / 2.; // the third isospin is a spectator
    };
    const double w = 0.5 * 4. * M_PI * 2. * M_PI; // unordered pairs, directions of kappa, azimuth of K
    Columns c{};
    add_columns(c, w, product);
    double corr = 0.;
    for (double value : c) corr += value;
    return {w * product(BARE, BARE), corr};
}

/// lca::PairDensity (multipoles in the angle between k and P) against at_angle()
static void check_angle(int A, const std::string& cache) {
    NucleusIso iso(DATA_MOSH_DIR, cache, A, A / 2);
    const std::vector<double> ks = {0.25, 0.9, 1.8, 3.2}, Ps = {0.3, 0.9, 1.9};
    const lca::PairDensity density(iso, settings, ks, Ps, lca::PairDensity::largest_multipole(iso, true));
    for (const lca::PairDensity::Part part : {lca::PairDensity::MF, lca::PairDensity::TWO_BODY}) {
        double worst = 0., maximum = 0., anisotropy = 0.;
        for (size_t iP = 0; iP < Ps.size(); iP++)
            for (size_t ik = 0; ik < ks.size(); ik++)
                for (double theta : {0., 0.6, 1.1, 1.5}) {
                    const double reference = at_angle(A, ks[ik], Ps[iP], theta)[part], value = density.at_angle(lca::PairDensity::ALL, part, std::cos(theta), iP, ik);
                    maximum = std::max(maximum, std::fabs(reference));
                    worst = std::max(worst, std::fabs(value - reference));
                    anisotropy = std::max(anisotropy, std::fabs(reference - 0.5 * density.get(lca::PairDensity::ALL, part, 0, iP, ik)));
                }
        std::cout << "[test] n2(k,P,theta) " << (part ? "two-body part" : "mean field") << ": deviation " << worst / maximum << " of the maximum, dependence on the angle " << anisotropy / maximum << std::endl;
        CHECK(worst < 1e-7 * maximum);
        CHECK((anisotropy > 1e-3 * maximum) == (A > 4));
    }
}

/// Three-body part in s = |p2 - p3|/sqrt(2); the volume element is s^2 ds
static Columns three_body(int A, double s, int points) {
    const auto orb = orbitals(A);
    const size_t n = orb.size();
    const double range = 6. * std::sqrt(1.5 * nu); // exp(-|kappa + 2 s|^2 / (3 nu)) from the integral over K
    const Rule az = rule(points, -range, range), ax = rule(points / 2, 0., range), h = rule(4, 0., 1., true);
    static const std::array<int, 3> perms[6] = {{0, 1, 2}, {1, 0, 2}, {0, 2, 1}, {2, 1, 0}, {1, 2, 0}, {2, 0, 1}};
    static const double sign[6] = {1., -1., -1., -1., 1., 1.};
    double c0 = 0., c1 = 0., c2 = 0., c3 = 0., c4 = 0., c5 = 0.;
    #pragma omp parallel for collapse(2) schedule(dynamic) reduction(+ : c0, c1, c2, c3, c4, c5)
    for (int i = 0; i < points; i++)
        for (int j = 0; j < points / 2; j++) {
            const Vec a = {ax.x[j], 0., az.x[i]}, kappa = {a[0], 0., a[2] - 2. * s};
            std::vector<Relative> rel;
            for (int x = 0; x < TERMS; x++) rel.push_back(relative(Term(x), kappa));
            Columns c{};
            for (int ix = 0; ix < 4; ix++) for (int iy = 0; iy < 4; iy++) for (int iz = 0; iz < 4; iz++) {
                // p3 = (K - a)/sqrt(2); exp(-K^2/nu - p3^2/nu) = exp(-3/(2 nu) (K - a/3)^2 - a^2/(3 nu))
                const double root = std::sqrt(2. * nu / 3.), e = h.x[ix] * h.x[ix] + h.x[iy] * h.x[iy] + h.x[iz] * h.x[iz];
                const Vec K = {a[0] / 3. + root * h.x[ix], root * h.x[iy], a[2] / 3. + root * h.x[iz]};
                Vec p3;
                for (int d = 0; d < 3; d++) p3[d] = (K[d] - a[d]) / std::sqrt(2.);
                const double w = 4. * M_PI * std::sqrt(8.) * 2. * M_PI * a[0] * ax.w[j] * az.w[i] * root * root * root * h.w[ix] * h.w[iy] * h.w[iz] * std::exp(e);
                std::vector<PairAmplitude> V;
                for (int x = 0; x < TERMS; x++) V.push_back(pair_amplitude(orb, rel[x], K));
                // spectator: M[c*n + d] = sum over the spin of c(p3)^* d(p3)
                const double g = std::pow(M_PI * nu, -0.75) * std::exp(-0.5 * (p3[0] * p3[0] + p3[1] * p3[1] + p3[2] * p3[2]) / nu);
                std::vector<std::array<Complex, 2>> phi(n);
                for (size_t o = 0; o < n; o++)
                    for (int t = 0; t < 2; t++) {
                        phi[o][t] = orb[o][t] * g;
                        for (int d = 0; d < 3; d++) phi[o][t] += orb[o][2 * (d + 1) + t] * (-I) * std::sqrt(2. / nu) * p3[d] * g;
                    }
                Matrix M(n * n);
                Complex trace = 0.;
                for (size_t o = 0; o < n; o++) {
                    for (size_t d = 0; d < n; d++) M[o * n + d] = std::conj(phi[o][0]) * phi[d][0] + std::conj(phi[o][1]) * phi[d][1];
                    trace += M[o * n + o];
                }
                // ket pairs with one label replaced by the spectator: L_ab = sum_c M_ca U_cb, R_ab = sum_c M_cb U_ac
                std::vector<PairAmplitude> L(TERMS, PairAmplitude(n * n)), R = L;
                for (int x = 0; x < TERMS; x++)
                    for (size_t p = 0; p < n; p++) for (size_t q = 0; q < n; q++) for (size_t o = 0; o < n; o++) for (int f = 0; f < 4; f++) {
                        L[x][p * n + q][f] += M[o * n + p] * V[x][o * n + q][f];
                        R[x][p * n + q][f] += M[o * n + q] * V[x][p * n + o][f];
                    }
                add_columns(c, w, [&](int x, int y) {
                    const auto d = direct_exchange(V[x], V[y], n), l = direct_exchange(V[x], L[y], n), r = direct_exchange(V[x], R[y], n);
                    // ket labels: abc, bac, acb, cba, bca, cab. bca: sum V*_ab M_ca U_bc = <V_ab|R_ba>, cab: sum V*_ab M_cb U_ca = <V_ab|L_ba>
                    const Complex value[6] = {d[0] * trace, d[1] * trace, r[0], l[0], r[1], l[1]};
                    const int m = tau_power(x) + tau_power(y);
                    double sum = 0.;
                    for (int p = 0; p < 6; p++) sum += sign[p] * isospin_trace(m, perms[p]) * value[p].real();
                    return sum;
                });
            }
            c0 += c[0]; c1 += c[1]; c2 += c[2]; c3 += c[3]; c4 += c[4]; c5 += c[5];
        }
    return {c0, c1, c2, c3, c4, c5};
}

/// <bra| (tau1.tau2)^mx P(1) P(2) (tau1.tau2)^my P(3) |perm(bra)> for the charges of the three nucleons (P: projector on the charge)
static Channels charge_trace(int mx, int my, const std::array<int, 3>& perm) {
    Channels sum = {};
    for (int t = 0; t < 8; t++) {
        const int bra[3] = {t & 1, t >> 1 & 1, t >> 2 & 1}, ket[3] = {bra[perm[0]], bra[perm[1]], bra[perm[2]]}; // 1 = proton
        if (bra[2] != ket[2]) continue;
        for (int m = 0; m < 4; m++) { // charges of 1 and 2 at the measurement
            const int c1 = m & 1, c2 = m >> 1;
            const auto tau = [&](const int* s, int power) { // tau1.tau2 = 2 P12 - 1
                const double same = s[0] == c1 && s[1] == c2, swapped = s[1] == c1 && s[0] == c2;
                return power ? 2. * swapped - same : same;
            };
            sum[lca::SpectatorChannel{1 - c1, 1 - c2, 1 - bra[2]}.index()] += tau(bra, mx) * tau(ket, my);
        }
    }
    return sum;
}

/// As charge_trace(), with an operator P(1) that also exchanges the charges of nucleons 2 and 3 (one proton, one neutron); half of it to each of the two channels
static Channels charge_exchange_trace(int mx, int my, const std::array<int, 3>& perm) {
    Channels sum = {};
    for (int t = 0; t < 8; t++) {
        const int bra[3] = {t & 1, t >> 1 & 1, t >> 2 & 1}, ket[3] = {bra[perm[0]], bra[perm[1]], bra[perm[2]]};
        for (int m = 0; m < 4; m++) { // charges at the measurement: c1, c2, 1 - c2 in the bra, c1, 1 - c2, c2 in the ket
            const int c1 = m & 1, c2 = m >> 1;
            if (bra[2] != 1 - c2 || ket[2] != c2) continue;
            const auto tau = [&](const int* s, int second, int power) {
                const double same = s[0] == c1 && s[1] == second, swapped = s[1] == c1 && s[0] == second;
                return power ? 2. * swapped - same : same;
            };
            const double value = 0.5 * tau(bra, c2, mx) * tau(ket, 1 - c2, my);
            sum[lca::SpectatorChannel{1 - c1, 1 - c2, c2}.index()] += value;
            sum[lca::SpectatorChannel{1 - c1, c2, 1 - c2}.index()] += value;
        }
    }
    return sum;
}

/// Pauli matrix i = 0, 1, 2 applied to a spinor; the unit matrix for i = 3
static std::array<Complex, 2> pauli(int i, Complex up, Complex down) {
    if (i == 0) return {down, up};
    if (i == 1) return {-I * down, I * up};
    if (i == 2) return {up, -down};
    return {up, down};
}

/// The three-body part for S = 0, 1 and T = 0, 1 of nucleons 2 and 3: [S][T]
using SpinIsospin = std::array<std::array<Channels, 2>, 2>;

/// Three-body part for nucleon 2 (of the correlated pair) with momentum p2 along z and the spectator with p3 in the xz plane: density in d^3p2 d^3p3 for the charges of the three nucleons
static SpinIsospin three_body_density(int A, double p2, double p3, double cos23) {
    const auto orb = orbitals(A);
    const size_t n = orb.size();
    const double range = 6.5 * std::sqrt(nu);
    const int nz = 32, nx = 16, nphi = 8;
    const Rule Kz = rule(nz, -range, range), Kx = rule(nx, 0., range);
    static const std::array<int, 3> perms[6] = {{0, 1, 2}, {1, 0, 2}, {0, 2, 1}, {2, 1, 0}, {1, 2, 0}, {2, 0, 1}};
    static const double sign[6] = {1., -1., -1., -1., 1., 1.};
    const Vec q3 = {p3 * std::sqrt(std::max(0., 1. - cos23 * cos23)), 0., p3 * cos23};
    const double g = std::pow(M_PI * nu, -0.75) * std::exp(-0.5 * p3 * p3 / nu);
    std::array<Matrix, 4> M; // spectator: c(p3)^+ sigma_i d(p3), i = 3: without sigma
    std::array<Complex, 4> trace = {};
    std::vector<std::array<Complex, 2>> phi(n);
    for (size_t o = 0; o < n; o++)
        for (int t = 0; t < 2; t++) {
            phi[o][t] = orb[o][t] * g;
            for (int d = 0; d < 3; d++) phi[o][t] += orb[o][2 * (d + 1) + t] * (-I) * std::sqrt(2. / nu) * q3[d] * g;
        }
    for (int i = 0; i < 4; i++) {
        M[i].resize(n * n);
        for (size_t o = 0; o < n; o++) {
            for (size_t d = 0; d < n; d++) {
                const std::array<Complex, 2> x = pauli(i, phi[d][0], phi[d][1]);
                M[i][o * n + d] = std::conj(phi[o][0]) * x[0] + std::conj(phi[o][1]) * x[1];
            }
            trace[i] += M[i][o * n + o];
        }
    }
    double sum[4 * lca::SpectatorChannel::COUNT] = {}; // the unit operator, sigma2.sigma3, the exchange of the charges, both
    #pragma omp parallel for collapse(3) schedule(dynamic, nphi) reduction(+ : sum[:4 * lca::SpectatorChannel::COUNT])
    for (int iz = 0; iz < nz; iz++)
        for (int ix = 0; ix < nx; ix++)
            for (int ip = 0; ip < nphi; ip++) {
                const double angle = 2. * M_PI * ip / nphi;
                const Vec K = {Kx.x[ix] * std::cos(angle), Kx.x[ix] * std::sin(angle), Kz.x[iz]}, kappa = {K[0], K[1], K[2] - std::sqrt(2.) * p2};
                // [0] 1 - g_c, [1] the operators with tau1.tau2, [2] without correlation
                std::vector<PairAmplitude> V(3, PairAmplitude(n * n, std::array<Complex, 4>{}));
                for (int x = 0; x < TERMS; x++) {
                    const PairAmplitude v = pair_amplitude(orb, relative(Term(x), kappa), K);
                    for (size_t i = 0; i < n * n; i++)
                        for (int f = 0; f < 4; f++) {
                            V[tau_power(x)][i][f] += v[i][f];
                            if (x == BARE) V[2][i][f] = v[i][f];
                        }
                }
                for (int i = 0; i < 4; i++) {
                    std::vector<PairAmplitude> W = V; // sigma_i on nucleon 2
                    for (PairAmplitude& v : W)
                        for (std::array<Complex, 4>& f : v)
                            for (int s1 = 0; s1 < 2; s1++) {
                                const std::array<Complex, 2> changed = pauli(i, f[2 * s1], f[2 * s1 + 1]);
                                f[2 * s1] = changed[0];
                                f[2 * s1 + 1] = changed[1];
                            }
                    std::vector<PairAmplitude> L(3, PairAmplitude(n * n, std::array<Complex, 4>{})), R = L; // as in three_body()
                    for (int x = 0; x < 3; x++)
                        for (size_t p = 0; p < n; p++) for (size_t q = 0; q < n; q++) for (size_t o = 0; o < n; o++) for (int f = 0; f < 4; f++) {
                            L[x][p * n + q][f] += M[i][o * n + p] * W[x][o * n + q][f];
                            R[x][p * n + q][f] += M[i][o * n + q] * W[x][p * n + o][f];
                        }
                    const double w = 2. * M_PI / nphi * Kx.x[ix] * Kx.w[ix] * Kz.w[iz] * std::sqrt(8.); // d^3p1 = sqrt(8) d^3K
                    const auto add = [&](int x, int y, double factor) {
                        const auto d = direct_exchange(V[x], W[y], n), l = direct_exchange(V[x], L[y], n), r = direct_exchange(V[x], R[y], n);
                        const Complex value[6] = {d[0] * trace[i], d[1] * trace[i], r[0], l[0], r[1], l[1]};
                        for (int p = 0; p < 6; p++) {
                            const Channels c[2] = {charge_trace(x == 1, y == 1, perms[p]), charge_exchange_trace(x == 1, y == 1, perms[p])};
                            for (int kind = 0; kind < 2; kind++)
                                for (int j = 0; j < lca::SpectatorChannel::COUNT; j++) sum[(2 * kind + (i < 3)) * lca::SpectatorChannel::COUNT + j] += factor * w * sign[p] * c[kind][j] * value[p].real();
                        }
                    };
                    for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) add(x, y, 1.);
                    add(2, 2, -1.);
                }
            }
    SpinIsospin result;
    for (int j = 0; j < lca::SpectatorChannel::COUNT; j++) {
        const lca::SpectatorChannel c = lca::SpectatorChannel::at(j);
        const auto kind = [&](int i) { return sum[i * lca::SpectatorChannel::COUNT + j]; };
        for (int S = 0; S < 2; S++) { // projectors (3 + sigma2.sigma3)/4 and (1 - sigma2.sigma3)/4; T: like nucleons 1, np 1/2 plus or minus the exchange
            const auto spin = [&](int i) { return S ? 0.75 * kind(i) + 0.25 * kind(i + 1) : 0.25 * (kind(i) - kind(i + 1)); };
            for (int T = 0; T < 2; T++) result[S][T][j] = c.measured == c.spectator ? T * spin(0) : 0.5 * (spin(0) + (T ? 1. : -1.) * spin(2));
        }
    }
    return result;
}

/// lca::SpectatorDensity against the Cartesian calculation: at points (k, P, theta) per pair type, correlated pair and spectator, and integrated over P and the angle against three_body()
static void check_spectator(int A, const std::string& cache) {
    NucleusIso iso(DATA_MOSH_DIR, cache, A, A / 2);
    const lca::SpectatorDensity density(iso, settings, 8.);
    std::vector<std::vector<lca::SpectatorDensity>> measured(3); // [S+1][T+1]
    for (int S = -1; S < 2; S++) for (int T = -1; T < 2; T++) measured[S + 1].emplace_back(iso, settings, 5., lca::StateSelection(), false, lca::MeasuredPair{S, T});
    double worst = 0., maximum = 0.;
    for (const Vec& p : std::vector<Vec>{{0.6, 0.8, 0.9}, {2., 3., 0.2}}) { // k, P, theta
        Channels reference = {};
        SpinIsospin separate = {};
        for (double kPu : {p[0] * p[1] * std::cos(p[2]), -p[0] * p[1] * std::cos(p[2])}) {
            const double sum = p[1] * p[1] / 4. + p[0] * p[0], p2 = std::sqrt(sum + kPu), p3 = std::sqrt(sum - kPu);
            const SpinIsospin r = three_body_density(A, p2, p3, (p[1] * p[1] / 4. - p[0] * p[0]) / (p2 * p3));
            for (int S = 0; S < 2; S++) for (int T = 0; T < 2; T++) for (size_t i = 0; i < reference.size(); i++) {
                separate[S][T][i] += 0.5 * 8. * M_PI * M_PI * r[S][T][i];
                reference[i] += 0.5 * 8. * M_PI * M_PI * r[S][T][i];
            }
        }
        const double u = std::cos(p[2]), pp = density.at_angle(lca::PairDensity::PP, p[0], p[1], u), np = density.at_angle(lca::PairDensity::NP, p[0], p[1], u);
        CHECK_NEAR(density.at_angle(lca::PairDensity::NN, p[0], p[1], u), pp, 1e-9 * std::fabs(pp));
        // relative to the value itself: at large k it is much smaller than the maximum
        const Channels split = density.channels_at_angle(p[0], p[1], u);
        double types[3] = {0., 0., 0.}, error = 0.;
        for (size_t i = 0; i < split.size(); i++) types[lca::SpectatorChannel::at(i).type()] += reference[i];
        error = std::max(std::fabs(pp / types[0] - 1.), std::fabs(np / types[2] - 1.));
        for (size_t i = 0; i < split.size(); i++) {
            const lca::SpectatorChannel c = lca::SpectatorChannel::at(i);
            if (c.spectator == 0) std::cout << "[test]   " << c.name() << (c.type() == 0 ? " (pp) " : " (np) ") << split[i] << " / " << reference[i] << std::endl;
            error = std::max(error, std::fabs(split[i] - reference[i]) / std::fabs(types[c.type()]));
        }
        std::cout << "[test] three-body part at k = " << p[0] << ", P = " << p[1] << ", theta = " << p[2] << ": pp " << pp << ", np " << np << ", deviation " << error << std::endl;
        CHECK(error < 1e-5);
        // S and T of the measured pair
        for (int S = -1; S < 2; S++)
            for (int T = -1; T < 2; T++) {
                const Channels value = measured[S + 1][T + 1].channels_at_angle(p[0], p[1], u);
                double worst_channel = 0., total[2] = {0., 0.};
                for (size_t i = 0; i < value.size(); i++) {
                    double expected = 0.;
                    for (int s = 0; s < 2; s++) for (int t = 0; t < 2; t++) if ((S < 0 || s == S) && (T < 0 || t == T)) expected += separate[s][t][i];
                    const int type = lca::SpectatorChannel::at(i).type();
                    if (type != 1) total[type / 2] += expected;
                    worst_channel = std::max(worst_channel, std::fabs(value[i] - expected) / types[type]);
                }
                std::cout << "[test]   measured S = " << S << ", T = " << T << ": pp " << total[0] << ", np " << total[1] << ", deviation " << worst_channel << std::endl;
                CHECK(worst_channel < 1e-5);
            }
    }
    const Rule rP = rule(60, 0., 12.);
    for (double k : {0.2, 1.4}) {
        const Columns three = three_body(A, std::sqrt(2.) * k, 32);
        double reference = 0., value = 0.;
        for (double c : three) reference += std::sqrt(8.) * c;
        for (size_t i = 0; i < rP.x.size(); i++) {
            const auto r = density.multipoles(k, rP.x[i], 0)[0];
            value += rP.w[i] * rP.x[i] * rP.x[i] * (r[0] + r[1] + r[2]);
        }
        maximum = std::max(maximum, std::fabs(reference));
        worst = std::max(worst, std::fabs(value - reference));
    }
    std::cout << "[test] three-body part integrated over P and theta: deviation " << worst / maximum << " of the maximum" << std::endl;
    CHECK(worst < 1e-5 * maximum);
}

/// Brackets for the rotation (R12, r3) -> (r123, R123) up to two quanta. Exact values from the creation operators with
/// R12 = sqrt(2/3) R123 + sqrt(1/3) r123, r3 = sqrt(1/3) R123 - sqrt(2/3) r123; the sign of (l123 + L12) odd was wrong
static void check_brackets() {
    Threebodycoef c(DATA_MOSH_DIR, DATA_MOSH_DIR, 0, 0, 1, 1, 1, 0, 0, 1, -1, 1, 0, 0, 1, 1, -1, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0);
    const double s = std::sqrt(1. / 3.), q = std::sqrt(2. / 3.), t = 1. / 3., u = 2. / 3.;
    CHECK_NEAR(c.stb(0, 0, 0, 1, 0, 1, 0, 0, 1), q, 1e-6);
    CHECK_NEAR(c.stb(0, 1, 0, 0, 0, 1, 0, 0, 1), s, 1e-6);
    CHECK_NEAR(c.stb(0, 0, 0, 1, 0, 0, 0, 1, 1), s, 1e-6);
    CHECK_NEAR(c.stb(0, 1, 0, 0, 0, 0, 0, 1, 1), -q, 1e-6);
    const int from[3][4] = {{1, 0, 0, 0}, {0, 0, 1, 0}, {0, 1, 0, 1}}, to[3][4] = {{0, 0, 1, 0}, {1, 0, 0, 0}, {0, 1, 0, 1}}; // Lambda = 0
    const double exact[3][3] = {{u, t, u}, {t, u, -u}, {u, -u, -t}};
    for (int i = 0; i < 3; i++)
        for (int f = 0; f < 3; f++) CHECK_NEAR(c.stb(to[f][0], to[f][1], to[f][2], to[f][3], from[i][0], from[i][1], from[i][2], from[i][3], 0), exact[i][f], 1e-6);
}

int main(int argc, char** argv) {
    const std::string which = argc >= 2 ? argv[1] : "";
    const int A = which == "He4" ? 4 : which == "C12" ? 12 : which == "O16" ? 16 : 0;
    if (!A) { std::cerr << "usage: test_tbmd_threebody He4|C12|O16" << std::endl; return 2; }
    settings.qmax = lca::TripletRelativeDensity::QMAX;
    if (argc > 2 && std::string(argv[2]) == "vmc") {
        settings.central = options::Central::VMC;
        settings.a = 40.;
        settings.b = 10.;
    }
    nu = 938. * (settings.a * std::pow(A, -1. / 3.) - settings.b * std::pow(A, -2. / 3.)) / 197.327 / 197.327;
    provenance::init(argc, argv);
    check_brackets();
    char name[] = "/tmp/lca_tbmd_threebody_XXXXXX";
    const std::string dir = mkdtemp(name);
    check_angle(A, dir);
    check_spectator(A, dir);
    Nucleusall nucleus(DATA_MOSH_DIR, dir, A, A / 2);
    double mf, b2, b3;
    lca::TripletRelativeDensity(&nucleus, settings, 1.).write(dir.c_str(), which.c_str(), -1, -1, -1, -1, -1, -1, &mf, &b2, &b3);
    const char* names[8] = {"two-body", "three-body", "central", "tensor", "spin-isospin", "central x tensor", "central x spin-isospin", "tensor x spin-isospin"};
    std::vector<std::array<std::array<double, 2>, 8>> rows;
    std::vector<double> ks;
    for (const auto& entry : std::filesystem::directory_iterator(dir)) {
        if (entry.path().filename().string().rfind("dens_rel.", 0) != 0) continue;
        std::ifstream in(entry.path());
        std::string line;
        for (int row = 0; std::getline(in, line);) {
            if (line.empty() || line[0] == '#') continue;
            if (row++ % 5) continue;
            std::istringstream stream(line);
            std::vector<double> r;
            for (double v; stream >> v;) r.push_back(v);
            const double p = std::sqrt(2.) * r[0], f = std::sqrt(8.); // k^2 dk with k = |p1 - p2|/2
            const Columns two = two_body(A, p), three = three_body(A, p, 32);
            std::array<std::array<double, 2>, 8> out{};
            out[0][0] = r[2];
            out[1][0] = r[3];
            for (int c = 0; c < 6; c++) {
                out[0][1] += f * two[c];
                out[1][1] += f * three[c];
                out[c + 2] = {r[5 + c], f * (two[c] + three[c])};
            }
            ks.push_back(r[0]);
            rows.push_back(out);
        }
    }
    CHECK(rows.size() == 10);
    for (int c = 0; c < 8; c++) {
        double maximum = 0.;
        for (const auto& r : rows) maximum = std::max(maximum, std::fabs(r[c][1]));
        for (size_t i = 0; i < rows.size(); i++) {
            if (argc > 3) std::cout << names[c] << " " << ks[i] << " " << rows[i][c][0] << " " << rows[i][c][1] << " " << (rows[i][c][0] - rows[i][c][1]) / maximum << std::endl;
            CHECK_NEAR(rows[i][c][0], rows[i][c][1], 6e-4 * std::fabs(rows[i][c][1]) + 1e-5 * maximum + 1e-12);
        }
    }
    std::filesystem::remove_all(dir);
    return test_report();
}
