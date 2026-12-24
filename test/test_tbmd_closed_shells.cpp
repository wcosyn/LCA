// Test: n2(k, P, theta) of nuclei with closed j shells up to the sd shell (and further), also with N != Z, against an independent calculation.
//
//   test_tbmd_closed_shells Z N [vmc]      e.g. 14 14 (28Si), 8 14 (22O), 16 16 (32S), 20 28 (48Ca, by hand)
//
// Compared at points (k, P, theta): mean field and two-body part per pair type (lca::PairDensity) and the three-body part per charge of the correlated
// pair and the spectator (lca::SpectatorDensity), with k = (k_n - k_p)/2 for np pairs, and for every total spin and isospin of the measured pair.
//
// The nucleus is a Slater determinant. As in test_tbmd_threebody (manual, section "Two-body momentum distributions of closed-shell nuclei"), with orbitals of
// any degree and different shells for protons and neutrons:
//  - An orbital is a polynomial in x, y, z for spin up and down, times exp(-r^2/2) (coordinates in units of the oscillator length). The shell j = l + 1/2
//    is made with J_- from (x + iy)^l |up>, the shell j = l - 1/2 is sigma.r times the shell of l - 1 with the same j. Radial excitation: factor l + 3/2 - r^2.
//  - A product of two orbitals is a polynomial in r = (r1 - r2)/sqrt(2) and R = (r1 + r2)/sqrt(2). The correlation operator acts on r only.
//  - Fourier transforms: a power of r_i is i d/dkappa_i acting on a function G(kappa); powers of R_i follow from integration by parts.
//  - Three-body part: the momentum of nucleon 1 is integrated numerically. p2 is along z and p3 in the xz plane.
// No Moshinsky brackets, 3j symbols, partial waves or triplets; only the correlation functions are taken from the library.
#include "check.h"
#include "correlation_functions.h"
#include "nucleus_iso.h"
#include "pair_density.h"
#include "spectator_density.h"
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_bessel.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

using Complex = std::complex<double>;
using Vec = std::array<double, 3>;
using Powers = std::array<int, 3>;                         ///< exponents of x, y, z
using Polynomial = std::map<Powers, Complex>;
using Spinor = std::array<Polynomial, 2>;                  ///< spin up, spin down; times exp(-r^2/2)
using Spin4 = std::array<std::array<Complex, 4>, 4>;       ///< operator on the spins of two nucleons, index 2*s1 + s2
using Channels = lca::SpectatorDensity::Channels;

static const Complex I(0., 1.);
static double nu; ///< oscillator parameter [fm^-2]
static options::Settings settings;

/// A closed-shell nucleus: the orbitals of the species with the most shells; protons and neutrons fill the first ones
struct Orbitals {
    std::vector<Spinor> states;
    std::array<size_t, 2> occupied; ///< number of protons, neutrons
    int two_j = 1; ///< largest j
};

// ---------------------------------------------------------------- orbitals
static void add(Polynomial& p, const Powers& e, Complex c) { p[e] += c; }

/// Powers e with some of them raised (or lowered)
static Powers shift(Powers e, int up, int down = -1) {
    e[up]++;
    if (down >= 0) e[down]--;
    return e;
}

/// L_- = L_x - i L_y with L = -i r x grad
static Polynomial lower(const Polynomial& p) {
    Polynomial r;
    for (const auto& [e, c] : p) {
        const auto term = [&](int i, int j, Complex f) { if (e[j]) add(r, shift(e, i, j), f * double(e[j]) * c); }; // r_i d/dr_j
        term(1, 2, -I); term(2, 1, I);  // L_x = -i (y d/dz - z d/dy)
        term(2, 0, -1.); term(0, 2, 1.); // -i L_y = -(z d/dx - x d/dz)
    }
    return r;
}

/// int x^m exp(-x^2) dx
static double moment(int m) { return m % 2 ? 0. : std::tgamma(0.5 * (m + 1)); }

static Complex overlap(const Spinor& a, const Spinor& b) {
    Complex sum = 0.;
    for (int s = 0; s < 2; s++)
        for (const auto& [e, c] : a[s])
            for (const auto& [f, d] : b[s]) sum += std::conj(c) * d * moment(e[0] + f[0]) * moment(e[1] + f[1]) * moment(e[2] + f[2]);
    return sum;
}

static Spinor normalised(Spinor s) {
    const double n = 1. / std::sqrt(overlap(s, s).real());
    for (Polynomial& p : s) for (auto& term : p) term.second *= n;
    return s;
}

/// The 2l + 2 states of the shell j = l + 1/2 without radial excitation
static std::vector<Spinor> stretched(int l) {
    Spinor top;
    top[0][{0, 0, 0}] = 1.;
    for (int i = 0; i < l; i++) {
        Polynomial next;
        for (const auto& [e, c] : top[0]) { add(next, shift(e, 0), c); add(next, shift(e, 1), I * c); }
        top[0] = next;
    }
    std::vector<Spinor> shell = {normalised(top)};
    while (int(shell.size()) < 2 * l + 2) {
        const Spinor& s = shell.back();
        Spinor next = {lower(s[0]), lower(s[1])};
        for (const auto& [e, c] : s[0]) add(next[1], e, c); // S_-
        shell.push_back(normalised(next));
    }
    return shell;
}

static std::vector<Spinor> shell(int n, int l, int two_j) {
    std::vector<Spinor> states = stretched(two_j > 2 * l ? l : l - 1);
    for (Spinor& s : states) {
        if (two_j < 2 * l) { // sigma.r
            Spinor r;
            for (const auto& [e, c] : s[0]) { add(r[0], shift(e, 2), c); add(r[1], shift(e, 0), c); add(r[1], shift(e, 1), I * c); }
            for (const auto& [e, c] : s[1]) { add(r[1], shift(e, 2), -c); add(r[0], shift(e, 0), c); add(r[0], shift(e, 1), -I * c); }
            s = r;
        }
        if (n == 1) {
            Spinor r;
            for (int t = 0; t < 2; t++)
                for (const auto& [e, c] : s[t]) {
                    add(r[t], e, (l + 1.5) * c);
                    for (int i = 0; i < 3; i++) add(r[t], shift(shift(e, i), i), -c);
                }
            s = r;
        }
        s = normalised(s);
    }
    return states;
}

static Orbitals make_orbitals(int Z, int N) {
    static const int order[7][3] = {{0, 0, 1}, {0, 1, 3}, {0, 1, 1}, {0, 2, 5}, {1, 0, 1}, {0, 2, 3}, {0, 3, 7}};
    Orbitals o;
    o.occupied = {0, 0};
    for (const auto& s : order) {
        if (int(o.states.size()) >= std::max(Z, N)) break;
        for (const Spinor& state : shell(s[0], s[1], s[2])) o.states.push_back(state);
        o.two_j = std::max(o.two_j, s[2]);
        for (int t = 0; t < 2; t++) if (int(o.states.size()) == (t ? N : Z)) o.occupied[t] = o.states.size();
    }
    return o;
}

// ---------------------------------------------------------------- Fourier transforms
struct Rule { std::vector<double> x, w; };

/// Gauss-Legendre rule on [a, b]
static Rule rule(int n, double a, double b) {
    gsl_integration_fixed_workspace* w = gsl_integration_fixed_alloc(gsl_integration_fixed_legendre, n, a, b, 0., 0.);
    const double *x = gsl_integration_fixed_nodes(w), *y = gsl_integration_fixed_weights(w);
    const Rule r = {std::vector<double>(x, x + n), std::vector<double>(y, y + n)};
    gsl_integration_fixed_free(w);
    return r;
}

/// j_m(z) / z^m
static double reduced_bessel(int m, double z) {
    if (z > 1.) return gsl_sf_bessel_jl(m, z) / std::pow(z, m);
    double term = 1., sum = 0.;
    for (int i = 1; i <= m; i++) term /= 2. * i + 1.;
    for (int i = 0; i < 12; i++) { sum += term; term *= -0.5 * z * z / ((i + 1.) * (2. * (m + i) + 3.)); }
    return sum;
}

/// Transforms of 1, x, x^2, ... times exp(-x^2/2) in one dimension
static std::vector<Complex> powers_transform(int largest, double p) {
    std::vector<Complex> h = {std::exp(-0.5 * p * p)};
    for (int m = 1; m <= largest; m++) h.push_back((m > 1 ? (m - 1.) * h[m - 2] : 0.) - I * p * h[m - 1]);
    return h;
}

static Complex value(const Polynomial& p, const Vec& momentum) {
    int largest = 0;
    for (const auto& term : p) largest = std::max({largest, term.first[0], term.first[1], term.first[2]});
    const std::vector<Complex> x = powers_transform(largest, momentum[0]), y = powers_transform(largest, momentum[1]), z = powers_transform(largest, momentum[2]);
    Complex sum = 0.;
    for (const auto& [e, c] : p) sum += c * x[e[0]] * y[e[1]] * z[e[2]];
    return sum;
}

/// The parts of 1 + l12: 1 - g_c, the operators with tau1.tau2, and 1 alone
enum Part { SCALAR, ISOVECTOR, BARE, PARTS };
/// sigma_1k sigma_2l
static Spin4 sigma_sigma(int k, int l) {
    static const Complex pauli[3][2][2] = {{{0., 1.}, {1., 0.}}, {{0., -I}, {I, 0.}}, {{1., 0.}, {0., -1.}}};
    Spin4 m{};
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) m[i][j] = pauli[k][i / 2][j / 2] * pauli[l][i % 2][j % 2];
    return m;
}

/// Radial integrals G^(m) = ((1/kappa) d/dkappa)^m G of the correlated relative functions for one |kappa|
struct Radial {
    static constexpr int ORDERS = 11;
    std::array<std::array<double, ORDERS>, 4> G; ///< bare, bare - central, tensor/r^2, spin-isospin

    explicit Radial(double kappa) {
        static const Rule r = rule(160, 0., 10.);
        for (auto& g : G) g.fill(0.);
        for (size_t i = 0; i < r.x.size(); i++) {
            const double x = r.x[i], fm = x / std::sqrt(nu), g = std::exp(-0.5 * x * x) * r.w[i] * x * x * std::sqrt(2. / M_PI);
            double f[4] = {g, g * (1. + (settings.hard() ? lca::min_central_fit_Hard : lca::min_central_fit_VMC)(fm)), g * lca::tensor_fit(fm) / (x * x), g * lca::spinisospin_fit(fm)};
            for (int m = 0; m < ORDERS; m++) {
                const double j = reduced_bessel(m, kappa * x);
                for (int t = 0; t < 4; t++) { G[t][m] += f[t] * j; f[t] *= -x * x; }
            }
        }
    }
};

/// Transform of x^e0 y^e1 z^e2 g(r) = (i d/dkappa_x)^e0 ... G
static Complex derivative(const Powers& e, const Vec& kappa, const std::array<double, Radial::ORDERS>& G) {
    std::array<std::vector<double>, 3> c; // d^m/dkappa_i^m = sum over the number j of pairs m!/(j! (m-2j)! 2^j) kappa_i^(m-2j) G^(m-j)
    for (int d = 0; d < 3; d++)
        for (int j = 0; 2 * j <= e[d]; j++) c[d].push_back(std::tgamma(e[d] + 1.) / std::tgamma(j + 1.) / std::tgamma(e[d] - 2. * j + 1.) / std::pow(2., j) * std::pow(kappa[d], e[d] - 2 * j));
    const int total = e[0] + e[1] + e[2];
    double sum = 0.;
    for (size_t a = 0; a < c[0].size(); a++) for (size_t b = 0; b < c[1].size(); b++) for (size_t g = 0; g < c[2].size(); g++) sum += c[0][a] * c[1][b] * c[2][g] * G.at(total - a - b - g);
    static const Complex phase[4] = {1., I, -1., -I};
    return phase[total % 4] * sum;
}

/// Correlated pairs of the orbitals in momentum space: the amplitudes of |a(1) b(2)>
class Pairs
{
public:
    using Amplitude = std::vector<std::array<Complex, 4>>; ///< [a*n + b][spins of 1 and 2]

    explicit Pairs(const Orbitals& o) : n(o.states.size()) {
        std::map<Powers, int> known;
        entries.resize(n);
        for (size_t a = 0; a < n; a++)
            for (int s = 0; s < 2; s++)
                for (const auto& [e, c] : o.states[a][s]) {
                    if (std::abs(c) < 1e-14) continue;
                    const auto [it, isnew] = known.emplace(e, monomials.size());
                    if (isnew) monomials.push_back(e);
                    entries[a].push_back({it->second, s, c});
                    degree = std::max(degree, e[0] + e[1] + e[2]);
                }
        // x1^a x2^b = sum_m c r^m R^(a+b-m) with x1 = (R + r)/sqrt(2), x2 = (R - r)/sqrt(2)
        for (int a = 0; a <= degree; a++)
            for (int b = 0; b <= degree; b++) {
                std::vector<double> c(a + b + 1, 0.);
                c[0] = 1.;
                for (int i = 0; i < a + b; i++) for (int m = i + 1; m >= 0; m--) c[m] = std::sqrt(0.5) * (c[m] + (m ? (i < a ? 1. : -1.) * c[m - 1] : 0.));
                split.push_back(c);
            }
    }

    /// @param radial integrals at |kappa| @param kappa (p1 - p2)/sqrt(2) @param K (p1 + p2)/sqrt(2)
    std::vector<Amplitude> operator()(const Radial& radial, const Vec& kappa, const Vec& K) const {
        std::map<Powers, std::array<Spin4, PARTS>> relative;
        const std::array<std::vector<Complex>, 3> cm = {powers_transform(2 * degree, K[0]), powers_transform(2 * degree, K[1]), powers_transform(2 * degree, K[2])};
        std::vector<Amplitude> half(PARTS, Amplitude(n * 2 * monomials.size())), result(PARTS, Amplitude(n * n)); // half: first orbital transformed
        for (size_t i = 0; i < monomials.size(); i++)
            for (size_t j = 0; j < monomials.size(); j++) {
                const Powers &e = monomials[i], &f = monomials[j];
                const auto &x = split[e[0] * (degree + 1) + f[0]], &y = split[e[1] * (degree + 1) + f[1]], &z = split[e[2] * (degree + 1) + f[2]];
                std::array<Spin4, PARTS> sum{};
                for (size_t a = 0; a < x.size(); a++) for (size_t b = 0; b < y.size(); b++) for (size_t c = 0; c < z.size(); c++) {
                    const double factor = x[a] * y[b] * z[c];
                    if (factor == 0.) continue;
                    const Powers m = {int(a), int(b), int(c)};
                    auto it = relative.find(m);
                    if (it == relative.end()) it = relative.emplace(m, operators(m, kappa, radial)).first;
                    const Complex g = factor * cm[0][x.size() - 1 - a] * cm[1][y.size() - 1 - b] * cm[2][z.size() - 1 - c];
                    for (int p = 0; p < PARTS; p++) for (int s = 0; s < 4; s++) for (int t = 0; t < 4; t++) sum[p][s][t] += g * it->second[p][s][t];
                }
                for (size_t a = 0; a < n; a++)
                    for (const Entry& entry : entries[a])
                        if (entry.monomial == int(i))
                            for (int p = 0; p < PARTS; p++) for (int s2 = 0; s2 < 2; s2++) for (int s = 0; s < 4; s++)
                                half[p][(a * monomials.size() + j) * 2 + s2][s] += entry.c * sum[p][s][2 * entry.spin + s2];
            }
        for (int p = 0; p < PARTS; p++)
            for (size_t a = 0; a < n; a++) for (size_t b = 0; b < n; b++)
                for (const Entry& entry : entries[b])
                    for (int s = 0; s < 4; s++) result[p][a * n + b][s] += entry.c * half[p][(a * monomials.size() + entry.monomial) * 2 + entry.spin][s];
        return result;
    }

private:
    struct Entry { int monomial, spin; Complex c; };

    /// The transforms of r^m times the parts of the correlation operator
    static std::array<Spin4, PARTS> operators(const Powers& m, const Vec& kappa, const Radial& radial) {
        std::array<Spin4, PARTS> r{};
        const auto accumulate = [&](Part part, Complex f, const Spin4& op) { for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) r[part][i][j] += f * op[i][j]; };
        Spin4 unit{}, dot{};
        for (int i = 0; i < 4; i++) unit[i][i] = 1.;
        for (int k = 0; k < 3; k++) { const Spin4 s = sigma_sigma(k, k); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) dot[i][j] += s[i][j]; }
        accumulate(BARE, derivative(m, kappa, radial.G[0]), unit);
        accumulate(SCALAR, derivative(m, kappa, radial.G[1]), unit);
        accumulate(ISOVECTOR, derivative(m, kappa, radial.G[3]), dot);
        for (int k = 0; k < 3; k++) // S12 = sum_kl r_k r_l / r^2 (3 sigma_1k sigma_2l - delta_kl sigma.sigma)
            for (int l = 0; l < 3; l++) {
                const Complex f = derivative(shift(shift(m, k), l), kappa, radial.G[2]);
                accumulate(ISOVECTOR, 3. * f, sigma_sigma(k, l));
                if (k == l) accumulate(ISOVECTOR, -f, dot);
            }
        return r;
    }

    size_t n;
    int degree = 0;
    std::vector<Powers> monomials;
    std::vector<std::vector<Entry>> entries;
    std::vector<std::vector<double>> split;
};

// ---------------------------------------------------------------- isospin; 0 = proton, 1 = neutron
using Charges = std::array<int, 3>;
static const Charges perms[6] = {{0, 1, 2}, {1, 0, 2}, {0, 2, 1}, {2, 1, 0}, {1, 2, 0}, {2, 0, 1}}; ///< labels in the ket
static const double sign[6] = {1., -1., -1., -1., 1., 1.};

/// <s1 s2| 1 or tau1.tau2 |c1 c2>, tau1.tau2 = 2 P12 - 1
static double tau(int s1, int s2, int c1, int c2, bool isovector) {
    const double same = s1 == c1 && s2 == c2, swapped = s1 == c2 && s2 == c1;
    return isovector ? 2. * swapped - same : same;
}

/// The weights of the channels for the charges of the three labels in the bra; exchange: with an operator that exchanges the charges of nucleons 2 and 3
static Channels isospin(int x, int y, int perm, const Charges& bra, bool exchange) {
    Channels sum = {};
    const Charges ket = {bra[perms[perm][0]], bra[perms[perm][1]], bra[perms[perm][2]]};
    for (int c1 = 0; c1 < 2; c1++)
        for (int c2 = 0; c2 < 2; c2++) {
            if (!exchange && bra[2] == ket[2]) sum[lca::SpectatorChannel{c1, c2, bra[2]}.index()] += tau(bra[0], bra[1], c1, c2, x == ISOVECTOR) * tau(ket[0], ket[1], c1, c2, y == ISOVECTOR);
            if (exchange && bra[2] == 1 - c2 && ket[2] == c2) { // half of it to each of the two channels
                const double value = 0.5 * tau(bra[0], bra[1], c1, c2, x == ISOVECTOR) * tau(ket[0], ket[1], c1, 1 - c2, y == ISOVECTOR);
                sum[lca::SpectatorChannel{c1, c2, 1 - c2}.index()] += value;
                sum[lca::SpectatorChannel{c1, 1 - c2, c2}.index()] += value;
            }
        }
    return sum;
}

using Block = std::array<std::array<Complex, 2>, 2>; ///< sums over the labels a, b occupied by the species [ta][tb]
/// sum_ab <V_ab|U_ab>, or <V_ab|U_ba>
static Block product(const Pairs::Amplitude& V, const Pairs::Amplitude& U, const Orbitals& o, bool exchange) {
    Block r{};
    const size_t n = o.states.size();
    for (size_t a = 0; a < n; a++)
        for (size_t b = 0; b < n; b++) {
            const auto &v = V[a * n + b], &u = exchange ? U[b * n + a] : U[a * n + b];
            Complex s = 0.;
            for (int f = 0; f < 4; f++) s += std::conj(v[f]) * u[f];
            for (int ta = 0; ta < 2; ta++) for (int tb = 0; tb < 2; tb++) if (a < o.occupied[ta] && b < o.occupied[tb]) r[ta][tb] += s;
        }
    return r;
}

/// Mean field and two-body part: pairs per k^2 dk P^2 dP dcos(theta) for pp, nn, np with k = (k_n - k_p)/2
static std::array<std::array<double, 3>, 2> two_body(const Orbitals& o, double k, double P, double theta) {
    const double kappa = std::sqrt(2. / nu) * k, K = P / std::sqrt(2. * nu);
    const auto V = Pairs(o)(Radial(kappa), {0., 0., kappa}, {K * std::sin(theta), 0., K * std::cos(theta)});
    std::array<std::array<double, 3>, 2> r{};
    const auto add_product = [&](int x, int y, double factor, std::array<double, 3>& result) {
        const Block d = product(V[x], V[y], o, false), e = product(V[x], V[y], o, true);
        for (int ta = 0; ta < 2; ta++) for (int tb = 0; tb < 2; tb++) for (int type = 0; type < 3; type++) {
            const int c1 = type == 0 ? 0 : 1, c2 = type == 1 ? 1 : 0; // np: nucleon 1 is the neutron, every pair once
            const double bra = tau(ta, tb, c1, c2, x == ISOVECTOR) * (type == 2 ? 1. : 0.5) * factor * 8. * M_PI * M_PI * std::pow(nu, -3.);
            result[type] += bra * (d[ta][tb].real() * tau(ta, tb, c1, c2, y == ISOVECTOR) - e[ta][tb].real() * tau(tb, ta, c1, c2, y == ISOVECTOR));
        }
    };
    add_product(BARE, BARE, 1., r[0]);
    for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) add_product(x, y, 1., r[1]);
    add_product(BARE, BARE, -1., r[1]);
    return r;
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

/// Density in d^3p2 d^3p3 of nucleon 2 (of the correlated pair) with p2 along z and the spectator with p3 in the xz plane
static SpinIsospin three_body(const Orbitals& o, double p2, double p3, double cos23, int nodes) {
    const size_t n = o.states.size();
    p2 /= std::sqrt(nu);
    p3 /= std::sqrt(nu);
    const int nz = nodes, nx = nodes / 2, nphi = o.two_j + 3; // the integrand has harmonics of the azimuth up to 2j + 1
    const Rule Kz = rule(nz, -6.5, 6.5), Kx = rule(nx, 0., 6.5);
    const Vec q3 = {p3 * std::sqrt(std::max(0., 1. - cos23 * cos23)), 0., p3 * cos23};
    std::array<std::vector<Complex>, 4> M; // spectator: c(p3)^+ sigma_i d(p3), i = 3: without sigma
    std::array<std::array<Complex, 2>, 4> trace = {};
    std::vector<std::array<Complex, 2>> phi(n);
    for (size_t a = 0; a < n; a++) phi[a] = {value(o.states[a][0], q3), value(o.states[a][1], q3)};
    for (int i = 0; i < 4; i++)
        for (size_t c = 0; c < n; c++)
            for (size_t d = 0; d < n; d++) {
                const std::array<Complex, 2> x = pauli(i, phi[d][0], phi[d][1]);
                M[i].push_back(std::conj(phi[c][0]) * x[0] + std::conj(phi[c][1]) * x[1]);
                if (c == d) for (int t = 0; t < 2; t++) if (c < o.occupied[t]) trace[i][t] += M[i].back();
            }
    Channels weights[2][PARTS][PARTS][6][8];
    for (int e = 0; e < 2; e++) for (int x = 0; x < PARTS; x++) for (int y = 0; y < PARTS; y++) for (int p = 0; p < 6; p++) for (int t = 0; t < 8; t++)
        weights[e][x][y][p][t] = isospin(x, y, p, {t >> 2, t >> 1 & 1, t & 1}, e);
    const Pairs pairs(o);
    constexpr int COUNT = lca::SpectatorChannel::COUNT;
    double sum[4 * COUNT] = {}; // the unit operator, sigma2.sigma3, the exchange of the charges, both
    #pragma omp parallel for collapse(2) schedule(dynamic) reduction(+ : sum[:4 * COUNT])
    for (int iz = 0; iz < nz; iz++)
        for (int ix = 0; ix < nx; ix++) {
            const Radial radial(std::hypot(Kx.x[ix], Kz.x[iz] - std::sqrt(2.) * p2));
            for (int ip = 0; ip < nphi; ip++) {
                const double angle = 2. * M_PI * ip / nphi;
                const Vec K = {Kx.x[ix] * std::cos(angle), Kx.x[ix] * std::sin(angle), Kz.x[iz]}, kappa = {K[0], K[1], K[2] - std::sqrt(2.) * p2};
                const double w = 2. * M_PI / nphi * Kx.x[ix] * Kx.w[ix] * Kz.w[iz] * std::sqrt(8.) * std::pow(nu, -3.); // d^3p1 = sqrt(8) d^3K
                const std::vector<Pairs::Amplitude> V = pairs(radial, kappa, K);
                for (int i = 0; i < 4; i++) {
                    std::vector<Pairs::Amplitude> W = V; // sigma_i on nucleon 2
                    for (auto& v : W) for (auto& f : v) for (int s1 = 0; s1 < 2; s1++) {
                        const std::array<Complex, 2> changed = pauli(i, f[2 * s1], f[2 * s1 + 1]);
                        f[2 * s1] = changed[0];
                        f[2 * s1 + 1] = changed[1];
                    }
                    // ket pairs with one label replaced by the spectator c of species tc: L_ab = sum_c M_ca W_cb, R_ab = sum_c M_cb W_ac
                    std::vector<Pairs::Amplitude> L(2 * PARTS, Pairs::Amplitude(n * n)), R = L;
                    for (int x = 0; x < PARTS; x++) for (int tc = 0; tc < 2; tc++)
                        for (size_t c = 0; c < o.occupied[tc]; c++) for (size_t a = 0; a < n; a++) {
                            const Complex m = M[i][c * n + a];
                            for (size_t b = 0; b < n; b++) for (int f = 0; f < 4; f++) {
                                L[2 * x + tc][a * n + b][f] += m * W[x][c * n + b][f];
                                R[2 * x + tc][b * n + a][f] += m * W[x][b * n + c][f];
                            }
                        }
                    const auto add_product = [&](int x, int y, double factor) {
                        const Block direct = product(V[x], W[y], o, false), exchange = product(V[x], W[y], o, true);
                        for (int tc = 0; tc < 2; tc++) {
                            // ket labels abc, bac, acb, cba, bca, cab. bca: sum V*_ab M_ca W_bc = <V_ab|R_ba>, cab: sum V*_ab M_cb W_ca = <V_ab|L_ba>
                            const Pairs::Amplitude &l = L[2 * y + tc], &r = R[2 * y + tc];
                            const Block block[6] = {direct, exchange, product(V[x], r, o, false), product(V[x], l, o, false), product(V[x], r, o, true), product(V[x], l, o, true)};
                            for (int p = 0; p < 6; p++) for (int ta = 0; ta < 2; ta++) for (int tb = 0; tb < 2; tb++) {
                                const double term = factor * w * sign[p] * (block[p][ta][tb] * (p < 2 ? trace[i][tc] : 1.)).real();
                                for (int e = 0; e < 2; e++) for (int j = 0; j < COUNT; j++) sum[(2 * e + (i < 3)) * COUNT + j] += term * weights[e][x][y][p][4 * ta + 2 * tb + tc][j];
                            }
                        }
                    };
                    for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) add_product(x, y, 1.);
                    add_product(BARE, BARE, -1.);
                }
            }
        }
    SpinIsospin result;
    for (int j = 0; j < COUNT; j++) {
        const lca::SpectatorChannel c = lca::SpectatorChannel::at(j);
        for (int S = 0; S < 2; S++) { // projectors (3 + sigma2.sigma3)/4 and (1 - sigma2.sigma3)/4; T: like nucleons 1, np 1/2 plus or minus the exchange
            const auto spin = [&](int e) { const double u = sum[2 * e * COUNT + j], s = sum[(2 * e + 1) * COUNT + j]; return S ? 0.75 * u + 0.25 * s : 0.25 * (u - s); };
            for (int T = 0; T < 2; T++) result[S][T][j] = c.measured == c.spectator ? T * spin(0) : 0.5 * (spin(0) + (T ? 1. : -1.) * spin(1));
        }
    }
    return result;
}

static double sum_of(const SpinIsospin& r, int S, int T, size_t channel) {
    double sum = 0.;
    for (int s = 0; s < 2; s++) for (int t = 0; t < 2; t++) if ((S < 0 || s == S) && (T < 0 || t == T)) sum += r[s][t][channel];
    return sum;
}

int main(int argc, char** argv) {
    const int Z = argc > 2 ? std::atoi(argv[1]) : 0, N = argc > 2 ? std::atoi(argv[2]) : 0, A = Z + N;
    const Orbitals o = Z > 0 && N > 0 ? make_orbitals(Z, N) : Orbitals{{}, {0, 0}};
    if (!o.occupied[0] || !o.occupied[1]) { std::cerr << "usage: test_tbmd_closed_shells Z N [vmc]   (closed shells up to 28)" << std::endl; return 2; }
    if (argc > 3 && std::string(argv[3]) == "vmc") { settings.central = options::Central::VMC; settings.a = 40.; settings.b = 10.; }
    nu = settings.nu(A);
    for (size_t a = 0; a < o.states.size(); a++) for (size_t b = 0; b <= a; b++) CHECK(std::abs(overlap(o.states[a], o.states[b]) - double(a == b)) < 1e-12);

    char name[] = "/tmp/lca_tbmd_closed_XXXXXX";
    const std::string cache = mkdtemp(name);
    const NucleusIso iso(DATA_MOSH_DIR, cache, A, Z);
    const char* types[3] = {"pp", "nn", "np"};

    // mean field and two-body part
    const std::vector<double> ks = {0.25, 0.9, 3.2}, Ps = {0.3, 1.4}, thetas = {0.4, 1.3, 2.3};
    const lca::PairDensity pair(iso, settings, ks, Ps, lca::PairDensity::largest_multipole(iso, true, true), lca::StateSelection(), true);
    double error[2][3] = {}, maximum[2][3] = {}, odd = 0.;
    for (size_t ik = 0; ik < ks.size(); ik++) for (size_t iP = 0; iP < Ps.size(); iP++) for (double theta : thetas) {
        const auto reference = two_body(o, ks[ik], Ps[iP], theta);
        for (int part = 0; part < 2; part++) for (int t = 0; t < 3; t++) {
            const double v = pair.at_angle(lca::PairDensity::Type(t + 1), lca::PairDensity::Part(part), std::cos(theta), iP, ik);
            error[part][t] = std::max(error[part][t], std::fabs(v - reference[part][t]));
            maximum[part][t] = std::max(maximum[part][t], std::fabs(reference[part][t]));
        }
        odd = std::max(odd, std::fabs(pair.at_angle(lca::PairDensity::NP, lca::PairDensity::MF, std::cos(theta), iP, ik) - pair.at_angle(lca::PairDensity::NP, lca::PairDensity::MF, -std::cos(theta), iP, ik)));
    }
    for (int part = 0; part < 2; part++) for (int t = 0; t < 3; t++) {
        std::cout << "[test] " << (part ? "two-body part " : "mean field ") << types[t] << ": deviation " << error[part][t] / maximum[part][t] << " of the maximum" << std::endl;
        CHECK(error[part][t] < 1e-7 * maximum[part][t]);
    }
    std::cout << "[test] np mean field, difference between theta and pi - theta: " << odd / maximum[0][2] << " of the maximum" << std::endl;
    CHECK((odd > 1e-4 * maximum[0][2]) == (N != Z)); // otherwise the orientation of k is not tested

    // three-body part, relative to the value itself: at large k it is much smaller than the maximum
    std::vector<lca::MeasuredPair> selections;
    for (int S = -1; S < 2; S++) for (int T = -1; T < 2; T++) selections.push_back({S, T});
    const std::vector<lca::SpectatorDensity> density = lca::SpectatorDensity::calculate(iso, settings, 5., selections, lca::SpectatorDensity::Accuracy());
    for (const Vec& p : std::vector<Vec>{{0.6, 0.8, 0.9}, {2., 3., 0.2}}) { // k, P, theta
        const double u = std::cos(p[2]), mean = p[1] * p[1] / 4. + p[0] * p[0], kPu = p[0] * p[1] * u, cosine = p[1] * p[1] / 4. - p[0] * p[0];
        SpinIsospin r[2]; // k parallel to p2 - p3, k parallel to p3 - p2
        for (int d = 0; d < 2; d++) {
            const double p2 = std::sqrt(mean + (d ? -kPu : kPu)), p3 = std::sqrt(mean + (d ? kPu : -kPu));
            r[d] = three_body(o, p2, p3, cosine / (p2 * p3), 40);
        }
        const double factor = 8. * M_PI * M_PI;
        for (size_t s = 0; s <= selections.size(); s++) {
            const bool orientation = s == selections.size(); // the last one: all S and T, k = (k_n - k_p)/2 for np pairs
            const lca::MeasuredPair which = orientation ? lca::MeasuredPair() : selections[s];
            const Channels v = density[orientation ? 0 : s].channels_at_angle(p[0], p[1], u, orientation);
            double total[3] = {}, worst = 0.;
            for (size_t i = 0; i < v.size(); i++) total[lca::SpectatorChannel::at(i).type()] += factor * 0.5 * (sum_of(r[0], -1, -1, i) + sum_of(r[1], -1, -1, i));
            for (size_t i = 0; i < v.size(); i++) {
                const lca::SpectatorChannel c = lca::SpectatorChannel::at(i);
                const double forward = sum_of(r[0], which.S, which.T, i), backward = sum_of(r[1], which.S, which.T, i);
                const double expected = factor * (orientation && c.type() == 2 ? (c.measured == 1 ? forward : backward) : 0.5 * (forward + backward));
                worst = std::max(worst, std::fabs(v[i] - expected) / std::fabs(total[c.type()]));
                if (s == 0) std::cout << "[test]   measured " << types[c.type()] << ", correlated " << c.name() << ": " << v[i] << " / " << expected << std::endl;
            }
            std::cout << "[test] three-body part at k = " << p[0] << ", P = " << p[1] << (orientation ? ", oriented np pairs" : which.describe()) << ": deviation " << worst << std::endl;
            CHECK(worst < 5e-7);
        }
    }
    std::filesystem::remove_all(cache);
    return test_report();
}
