#include "density_at_rest.h"

#include "lca_error.h"
#include "shell.h"
#include "sphbessel.h"
#include "threej.h"

#include <algorithm>
#include <cmath>
#include <complex>

namespace lca {

namespace {

typedef std::complex<double> Complex;
typedef std::vector<Complex> Matrix; ///< square, by rows

/// A shell with nucleons
struct Level {
    int l, two_j, nucleons;
    std::vector<double> wave; ///< R(r) at the nodes
};

/**
 * @brief Determinant of K and the trace of K^-1 M, by elimination with pivots.
 * @param K, M matrices of size n, overwritten
 * @param n size
 * @param[out] trace the trace
 * @return the determinant
 */
Complex determinant(Matrix& K, Matrix& M, int n, Complex& trace) {
    Complex det = 1.;
    for (int c = 0; c < n; c++) {
        int pivot = c;
        for (int i = c + 1; i < n; i++)
            if (std::abs(K[i * n + c]) > std::abs(K[pivot * n + c])) pivot = i;
        if (std::abs(K[pivot * n + c]) == 0.) throw Error("DensityAtRest: the overlap of the determinants vanishes");
        if (pivot != c) {
            for (int k = 0; k < n; k++) {
                std::swap(K[pivot * n + k], K[c * n + k]);
                std::swap(M[pivot * n + k], M[c * n + k]);
            }
            det = -det;
        }
        const Complex p = K[c * n + c];
        det *= p;
        for (int k = 0; k < n; k++) {
            K[c * n + k] /= p;
            M[c * n + k] /= p;
        }
        for (int i = 0; i < n; i++) {
            const Complex f = K[i * n + c];
            if (i == c || f == 0.) continue;
            for (int k = 0; k < n; k++) {
                K[i * n + k] -= f * K[c * n + k];
                M[i * n + k] -= f * M[c * n + k];
            }
        }
    }
    trace = 0.;
    for (int i = 0; i < n; i++)
        trace += M[i * n + i];
    return det;
}

/**
 * @brief The angular factors of <l j m| P_L(cos theta) |l' j' m>, for the shells of one species.
 *
 * With the phase i^l in the wave functions the matrix elements of exp(i q z) are real.
 */
struct Angular {
    int a, b, two_m, L;
    double factor;
};

/// The matrix elements of exp(i q z) between the shells of a species, and what follows from them for one value of q
class Overlaps {
public:
    Overlaps(const std::vector<Level>& levels, const Nodes& r) : levels(levels), r(r) {
        for (const Level& s : levels) {
            largest = std::max(largest, s.two_j);
            lmax = std::max(lmax, s.l);
        }
        for (int a = 0; a < size(); a++)
            for (int b = 0; b < size(); b++) {
                const Level &x = levels[a], &y = levels[b];
                for (int L = std::abs(x.l - y.l); L <= x.l + y.l; L += 2) {
                    const double reduced = std::sqrt((x.two_j + 1.) * (y.two_j + 1.)) * threej::local().get(x.two_j, 2 * L, y.two_j, 1, 0, -1);
                    for (int two_m = 1; two_m <= std::min(x.two_j, y.two_j); two_m += 2) {
                        // (-1)^(j-m) (-1)^(j-1/2), and i^L i^(l'-l)
                        const int sign = (two_m - 1) / 2 + (L + y.l - x.l) / 2;
                        const double f = (2 * L + 1.) * reduced * threej::local().get(x.two_j, 2 * L, y.two_j, two_m, 0, -two_m);
                        if (f != 0.) angular.push_back({a, b, two_m, L, sign % 2 == 0 ? f : -f});
                    }
                }
            }
    }
    int size() const { return levels.size(); }
    /// @param q [fm^-1] momentum @return [(two_m-1)/2][a, b] the matrices
    std::vector<std::vector<double>> matrices(double q) const {
        const int n = size(), orders = 2 * lmax + 1;
        std::vector<double> radial(orders * n * n, 0.);
        for (int L = 0; L < orders; L++) {
            std::vector<double> j(r.x.size());
            for (size_t i = 0; i < r.x.size(); i++)
                j[i] = r.w[i] * r.x[i] * r.x[i] * sph_bessel_jl(L, q * r.x[i]);
            for (int a = 0; a < n; a++)
                for (int b = 0; b <= a; b++) {
                    if ((levels[a].l + levels[b].l + L) % 2 != 0 || L > levels[a].l + levels[b].l) continue;
                    double sum = 0.;
                    for (size_t i = 0; i < r.x.size(); i++)
                        sum += j[i] * levels[a].wave[i] * levels[b].wave[i];
                    radial[(L * n + a) * n + b] = radial[(L * n + b) * n + a] = sum;
                }
        }
        std::vector<std::vector<double>> result((largest + 1) / 2, std::vector<double>(n * n, 0.));
        for (const Angular& x : angular)
            result[(x.two_m - 1) / 2][x.a * n + x.b] += x.factor * radial[(x.L * n + x.a) * n + x.b];
        return result;
    }
    /**
     * @brief Expectation values for one momentum.
     * @param q [fm^-1] the momentum
     * @param A mass number
     * @param[out] one <sum_i exp(i q (1-1/A) z_i) prod_(j != i) exp(-i q z_j/A)>
     * @return <prod_j exp(-i q z_j/A)>
     */
    double at(double q, int A, double& one) const {
        const int n = size(), last = levels.back().nucleons, states = levels.back().two_j + 1;
        const bool open = last < states;
        std::vector<std::vector<double>> B = matrices(q / A), M = matrices(q * (1. - 1. / A));
        for (auto& block : B) // exp(-iqz): opposite sign between shells of different parity
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++)
                    if ((levels[a].l + levels[b].l) % 2 != 0) block[a * n + b] *= -1.;
        // open shell: the sum over the choices of N of its states is the coefficient of z^N in a determinant with z in the rows of the shell
        const int points = open ? states + 1 : 1;
        Complex sum = 0., sum_one = 0.;
        double choices = 1.;
        for (int i = 1; i <= last && open; i++) choices *= double(states - last + i) / i;
        for (int k = 0; k < points; k++) {
            const Complex z = std::polar(1., 2. * M_PI * k / points);
            Complex det = 1., trace = 0.;
            for (size_t m = 0; m < B.size(); m++) {
                std::vector<int> index;
                for (int a = 0; a < n; a++)
                    if (levels[a].two_j >= int(2 * m + 1)) index.push_back(a);
                const int size = index.size();
                Matrix K(size * size), O(size * size);
                for (int a = 0; a < size; a++) {
                    const bool row = open && index[a] == n - 1;
                    for (int b = 0; b < size; b++) {
                        const int i = index[a] * n + index[b];
                        K[a * size + b] = row ? z * B[m][i] + (a == b ? 1. : 0.) : Complex(B[m][i]);
                        O[a * size + b] = row ? z * M[m][i] : Complex(M[m][i]);
                    }
                }
                Complex t;
                const Complex d = determinant(K, O, size, t);
                det *= d * d; // m and -m
                trace += 2. * t;
            }
            const Complex weight = open ? std::polar(1., -2. * M_PI * k * last / points) / double(points) : 1.;
            sum += weight * det;
            sum_one += weight * det * trace;
        }
        one = sum_one.real() / choices;
        return sum.real() / choices;
    }

private:
    std::vector<Level> levels;
    const Nodes& r;
    std::vector<Angular> angular;
    int largest = 0, lmax = 0;
};

} // namespace

DensityAtRest::DensityAtRest(const MeanField& field, int A, int Z, double oscillator, Space space) {
    const bool momentum = space == Space::Momentum;
    const double nu = momentum ? 1. / oscillator : oscillator; // the functions of p are oscillator functions with 1/nu
    if (A < 2) throw Error("DensityAtRest: a nucleus needs at least two nucleons");
    int quanta = 0;
    std::array<std::vector<Level>, 2> levels;
    const std::array<int, 2> number = {{Z, A - Z}};
    for (int t = 0; t < 2; t++)
        for (int shell = 0, left = number[t]; left > 0; shell++) {
            const Shell& s = Shell::shells.at(shell);
            levels[t].push_back({s.getL(), s.getTwo_j(), std::min(left, s.getTwo_j() + 1), {}});
            left -= levels[t].back().nucleons;
            quanta = std::max(quanta, 2 * (int(field.expansion(Species(t), shell).size()) - 1) + s.getL());
        }
    // the wave functions end at the classical turning point of the largest number of quanta, plus the Gaussian tail; the form factor has a Gaussian with (1-1/A)/(4 nu)
    const double end = (std::sqrt(2. * quanta + 3.) + 7.) / std::sqrt(nu);
    const Nodes r = gauss_legendre(60 + 6 * quanta, 0., end);
    rule = gauss_legendre(320, 0., 2. * (std::sqrt(2. * quanta + 3.) + 6.) * std::sqrt(nu / (1. - 1. / A)));
    for (int t = 0; t < 2; t++) {
        F[t].assign(rule.x.size(), 0.);
        for (size_t shell = 0; shell < levels[t].size(); shell++)
            for (double x : r.x)
                levels[t][shell].wave.push_back((momentum ? momentum_function : radial_function)(field.expansion(Species(t), shell), levels[t][shell].l, oscillator, x));
    }
    std::array<std::vector<Overlaps>, 2> overlaps;
    for (int t = 0; t < 2; t++)
        if (number[t] > 0) overlaps[t].emplace_back(levels[t], r);
#pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < rule.x.size(); i++) {
        std::array<double, 2> all = {{1., 1.}}, one = {{0., 0.}};
        for (int t = 0; t < 2; t++)
            if (number[t] > 0) all[t] = overlaps[t][0].at(rule.x[i], A, one[t]);
        for (int t = 0; t < 2; t++)
            if (number[t] > 0) F[t][i] = one[t] * all[1 - t] / number[t];
    }
}

double DensityAtRest::density(Species species, double r) const {
    const std::vector<double>& f = F[int(species)];
    double sum = 0.;
    for (size_t i = 0; i < rule.x.size(); i++)
        sum += rule.w[i] * rule.x[i] * rule.x[i] * sph_bessel_jl(0, rule.x[i] * r) * f[i];
    return 2. / M_PI * sum;
}

} // namespace lca
