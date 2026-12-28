#include "wigner_at_rest.h"

#include "lca_error.h"
#include "log.h"
#include "pair_waves.h"
#include "shell.h"

#include <gsl/gsl_sf_legendre.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <complex>

namespace lca {

double bounded_factor(double l) {
    return std::exp(l / (1. + 0.5 * l));
}

namespace {

typedef std::complex<double> Complex;

/// Complex matrix by rows, real and imaginary parts apart
struct Matrix {
    int rows = 0, columns = 0;
    std::vector<double> re, im;
    void resize(int r, int c) {
        rows = r;
        columns = c;
        re.assign((size_t)r * c, 0.);
        im.assign((size_t)r * c, 0.);
    }
    Complex operator()(int i, int j) const { return {re[(size_t)i * columns + j], im[(size_t)i * columns + j]}; }
    void set(int i, int j, Complex z) {
        re[(size_t)i * columns + j] = z.real();
        im[(size_t)i * columns + j] = z.imag();
    }
};

/**
 * @brief Solves for the columns behind the first square block by elimination with pivots: afterwards they are the inverse of the block times the former ones.
 * @param m the matrix, overwritten @return the determinant of the first block
 */
Complex eliminate(Matrix& m) {
    const int n = m.rows, w = m.columns;
    Complex det = 1.;
    for (int c = 0; c < n; c++) {
        int pivot = c;
        for (int i = c + 1; i < n; i++)
            if (std::norm(m(i, c)) > std::norm(m(pivot, c))) pivot = i;
        const Complex p = m(pivot, c);
        if (p == 0.) throw Error("WignerAtRest: the overlap of the determinants vanishes");
        if (pivot != c) {
            for (int k = c; k < w; k++) {
                std::swap(m.re[(size_t)pivot * w + k], m.re[(size_t)c * w + k]);
                std::swap(m.im[(size_t)pivot * w + k], m.im[(size_t)c * w + k]);
            }
            det = -det;
        }
        det *= p;
        const Complex inverse = 1. / p;
        for (int k = c; k < w; k++) m.set(c, k, m(c, k) * inverse);
        const double *xr = &m.re[(size_t)c * w], *xi = &m.im[(size_t)c * w];
        for (int i = 0; i < n; i++) {
            if (i == c) continue;
            const Complex f = m(i, c);
            const double fr = f.real(), fi = f.imag();
            double *yr = &m.re[(size_t)i * w], *yi = &m.im[(size_t)i * w];
#pragma omp simd
            for (int k = c; k < w; k++) {
                yr[k] -= fr * xr[k] - fi * xi[k];
                yi[k] -= fr * xi[k] + fi * xr[k];
            }
        }
    }
    return det;
}

/// Matrix elements <n| exp(i(X pi + Y xi)) |m> between oscillator functions of one direction, xi and pi in units of the oscillator
class Displacement {
public:
    /// @param quanta largest number of quanta @param X @param Y the displacements
    void calculate(int quanta, double X, double Y) {
        size = quanta + 1;
        re.assign(size * size, 0.);
        im.assign(size * size, 0.);
        const Complex alpha(-X * M_SQRT1_2, Y * M_SQRT1_2);
        const double t = std::norm(alpha);
        Complex up = std::exp(-0.5 * t); // alpha^d / sqrt(d!) exp(-|alpha|^2/2)
        for (int d = 0; d < size; d++) {
            // normalised Laguerre polynomials: sqrt(m! d!/(m+d)!) L_m^d(t)
            double last = 0., value = 1.;
            const Complex down = (d % 2 == 0 ? 1. : -1.) * std::conj(up);
            for (int m = 0; m + d < size; m++) {
                put(m + d, m, up * value);
                put(m, m + d, down * value);
                const double next = ((2 * m + 1 + d - t) * value - std::sqrt(double(m) * (m + d)) * last) / std::sqrt((m + 1.) * (m + 1. + d));
                last = value;
                value = next;
            }
            up *= alpha / std::sqrt(d + 1.);
        }
    }
    /// Multiplies the elements by i^(m-n): real for X = 0
    void rotate() {
        for (int n = 0; n < size; n++)
            for (int m = 0; m < size; m++) {
                const double a = re[n * size + m], b = im[n * size + m];
                switch (((m - n) % 4 + 4) % 4) {
                case 1: put(n, m, {-b, a}); break;
                case 2: put(n, m, {-a, -b}); break;
                case 3: put(n, m, {b, -a}); break;
                }
            }
    }
    int size = 0;
    std::vector<double> re, im;

private:
    void put(int n, int m, Complex z) {
        re[n * size + m] = z.real();
        im[n * size + m] = z.imag();
    }
};

/// The occupied states of one species in Cartesian oscillator functions |n1 n2 n3>: 3 is the axis of m_j, x and y are in the plane of 1 and 2
class Occupied {
public:
    Occupied(const MeanField& field, Species species, int number) : nucleons(number) {
        for (int shell = 0, left = number; left > 0; shell++) {
            const Shell& s = Shell::shells.at(shell);
            Level x{s.getL(), s.getTwo_j(), std::min(left, s.getTwo_j() + 1), field.expansion(species, shell)};
            left -= x.nucleons;
            quanta = std::max(quanta, 2 * (int(x.wave.size()) - 1) + x.l);
            levels.push_back(x);
        }
        // the functions with an even and an odd number of quanta along the axis
        for (int odd = 0; odd < 2; odd++)
            for (int n3 = odd; n3 <= quanta; n3 += 2) {
                blocks[odd].push_back({quanta - n3, int(rows[odd].size())});
                for (int n1 = 0; n1 <= quanta - n3; n1++)
                    for (int n2 = 0; n1 + n2 <= quanta - n3; n2++) rows[odd].push_back({{n1, n2, n3}});
            }
        expand();
        for (size_t shell = 0; shell < levels.size(); shell++) {
            const Level& x = levels[shell];
            const bool is_open = x.nucleons < x.two_j + 1;
            for (int two_m = -x.two_j; two_m <= x.two_j; two_m += 2) {
                const int up = (two_m - 1) / 2, down = up + 1;
                const double a = std::sqrt((x.l + 0.5 + 0.5 * two_m) / (2 * x.l + 1)), b = std::sqrt((x.l + 0.5 - 0.5 * two_m) / (2 * x.l + 1));
                State state{is_open, -1, -1, x.two_j > 2 * x.l ? a : -b, x.two_j > 2 * x.l ? b : a};
                const int block = (x.l + up) & 1; // parity of the quanta along the axis for spin up
                if (std::abs(up) <= x.l) state.up = place[shell][up + x.l];
                if (std::abs(down) <= x.l) state.down = place[shell][down + x.l];
                states[block].push_back(state);
            }
        }
        for (auto& block : states) std::stable_partition(block.begin(), block.end(), [](const State& s) { return !s.open; });
        const Level& last = levels.back();
        projections = last.two_j + 1;
        occupied = last.nucleons;
        open = occupied < projections;
        for (int i = 1; i <= occupied && open; i++) choices *= double(projections - occupied + i) / i;
    }

    int quanta = 0;
    const int nucleons;

    /// Work space of a thread
    struct Work {
        Displacement one, two;
        std::vector<double> moved, re, im;
    };

    /**
     * @brief Matrix elements between the orbitals.
     * @param X @param Y displacements in units of the oscillator @param c cosine of the angle between them @param w work space
     * @param[out] overlaps for an even and an odd number of quanta along the axis
     */
    void matrices(double X, double Y, double c, Work& w, std::array<Matrix, 2>& overlaps) const {
        for (int odd = 0; odd < 2; odd++) {
            const int number = orbitals[odd];
            overlaps[odd].resize(number, number);
            if (number == 0) continue;
            displace(X, Y, c, odd, w);
            const std::vector<double>& f = coefficients[odd];
            for (size_t row = 0; row < rows[odd].size(); row++) {
                const double *x = &w.re[row * number], *y = &w.im[row * number];
                for (int a = 0; a < number; a++) {
                    const double v = f[row * number + a];
                    if (v == 0.) continue;
                    double *re = &overlaps[odd].re[(size_t)a * number], *im = &overlaps[odd].im[(size_t)a * number];
#pragma omp simd
                    for (int b = 0; b < number; b++) {
                        re[b] += v * x[b];
                        im[b] += v * y[b];
                    }
                }
            }
        }
    }

    /// @return the real part of <sum over the nucleons of exp(i(x.p + y.r))>, arguments as in matrices()
    double sum(double X, double Y, double c, Work& w) const {
        double total = 0.;
        for (int odd = 0; odd < 2; odd++) {
            const int number = orbitals[odd];
            if (number == 0) continue;
            displace(X, Y, c, odd, w);
            for (size_t row = 0; row < rows[odd].size(); row++)
                for (int a = 0; a < number; a++) total += weights[odd][a] * coefficients[odd][row * number + a] * w.re[row * number + a];
        }
        return total;
    }

    /**
     * @brief The expectation values in the determinant.
     * @param X @param Y @param c see matrices() @param A mass number @param w work space
     * @param[out] one <sum_i exp(i(1-1/A)(x.p_i + y.r_i)) prod_(j != i) exp(-i(x.p_j + y.r_j)/A)>
     * @return <prod_j exp(-i(x.p_j + y.r_j)/A)>
     */
    Complex determinant(double X, double Y, double c, int A, Work& w, Complex& one) const {
        std::array<Matrix, 2> B, M;
        matrices(-X / A, -Y / A, c, w, B);
        matrices(X * (1. - 1. / A), Y * (1. - 1. / A), c, w, M);
        Complex det = 1., trace = 0.;
        std::array<Matrix, 2> C, D; // of the open shell after the elimination of the closed ones, and its change with M
        for (int block = 0; block < 2; block++) {
            const std::vector<State>& s = states[block];
            const int all = s.size(), n = std::count_if(s.begin(), s.end(), [](const State& x) { return !x.open; }), rest = all - n;
            const auto element = [&](const std::array<Matrix, 2>& O, int a, int b) {
                Complex z = 0.;
                if (s[a].up >= 0 && s[b].up >= 0) z += s[a].a * s[b].a * O[block](s[a].up, s[b].up);
                if (s[a].down >= 0 && s[b].down >= 0) z += s[a].b * s[b].b * O[1 - block](s[a].down, s[b].down);
                return z;
            };
            Matrix m; // Bcc | Mcc Mco Bco
            m.resize(n, 2 * n + 2 * rest);
            for (int a = 0; a < n; a++) {
                for (int b = 0; b < n; b++) m.set(a, b, element(B, a, b));
                for (int b = 0; b < all; b++) m.set(a, n + b, element(M, a, b));
                for (int b = 0; b < rest; b++) m.set(a, 2 * n + rest + b, element(B, a, n + b));
            }
            det *= eliminate(m);
            for (int a = 0; a < n; a++) trace += m(a, n + a);
            C[block].resize(rest, rest);
            D[block].resize(rest, rest);
            Matrix ZX; // Bcc^-1 Mcc Bcc^-1 Bco
            ZX.resize(n, rest);
            for (int a = 0; a < n && rest > 0; a++)
                for (int b = 0; b < rest; b++) {
                    Complex z = 0.;
                    for (int k = 0; k < n; k++) z += m(a, n + k) * m(k, 2 * n + rest + b);
                    ZX.set(a, b, z);
                }
            for (int a = 0; a < rest; a++)
                for (int b = 0; b < rest; b++) {
                    Complex x = element(B, n + a, n + b), y = element(M, n + a, n + b);
                    for (int k = 0; k < n; k++) {
                        const Complex Bok = element(B, n + a, k);
                        x -= Bok * m(k, 2 * n + rest + b);
                        y -= element(M, n + a, k) * m(k, 2 * n + rest + b) + Bok * (m(k, 2 * n + b) - ZX(k, b));
                    }
                    C[block].set(a, b, x);
                    D[block].set(a, b, y);
                }
        }
        if (!open) {
            one = det * trace;
            return det;
        }
        // The sum over the choices of N of the projections is the coefficient of z^N of det(1 + zC)
        Complex sum = 0., sum_one = 0.;
        const int points = projections + 1;
        for (int k = 0; k < points; k++) {
            const Complex z = std::polar(1., 2. * M_PI * k / points), weight = std::polar(1. / points, -2. * M_PI * k * occupied / points);
            Complex d = 1., t = 0.;
            for (int block = 0; block < 2; block++) {
                const int n = C[block].rows;
                Matrix m;
                m.resize(n, 2 * n);
                for (int a = 0; a < n; a++)
                    for (int b = 0; b < n; b++) {
                        m.set(a, b, z * C[block](a, b) + (a == b ? 1. : 0.));
                        m.set(a, n + b, z * D[block](a, b));
                    }
                d *= eliminate(m);
                for (int a = 0; a < n; a++) t += m(a, n + a);
            }
            sum += weight * d;
            sum_one += weight * d * t;
        }
        one = det * (trace * sum + sum_one) / choices;
        return det * sum / choices;
    }

private:
    struct Level {
        int l, two_j, nucleons;
        MeanField::Expansion wave;
    };
    struct Block {
        int largest; ///< of n1 + n2
        int first;   ///< row
    };
    /// a |up> + b |down>
    struct State {
        bool open;
        int up, down; ///< orbitals, -1: none
        double a, b;
    };
    std::vector<Level> levels;
    std::array<std::vector<Block>, 2> blocks;
    std::array<std::vector<std::array<int, 3>>, 2> rows;
    std::array<int, 2> orbitals = {{0, 0}};
    std::array<std::vector<double>, 2> coefficients; ///< [row][orbital], times i^n2
    std::array<std::vector<double>, 2> weights;      ///< of the orbitals: nucleons per projection
    std::vector<std::vector<int>> place;             ///< [shell][m+l] number of the orbital
    std::array<std::vector<State>, 2> states;        ///< closed shells first
    int projections, occupied;
    bool open;
    double choices = 1.;

    /// Row of n1, n2 = 0 in a block; the rows of one n1 follow each other
    static int offset(const Block& b, int n1) { return b.first + n1 * (b.largest + 1) - n1 * (n1 - 1) / 2; }

    /// The expansion coefficients of the orbitals R(r) Y_lm, with a Gauss rule that is exact
    void expand() {
        for (const Level& x : levels) {
            place.emplace_back();
            for (int m = -x.l; m <= x.l; m++) {
                const int odd = (x.l + m) & 1;
                place.back().push_back(orbitals[odd]++);
                weights[odd].push_back(double(x.nucleons) / (2 * x.l + 1));
            }
        }
        for (int odd = 0; odd < 2; odd++) coefficients[odd].assign(rows[odd].size() * orbitals[odd], 0.);
        // Gauss-Hermite rule: the zeros of the function with 2k+1 quanta are 0 and those of R_k0 on both sides; the weights contain the inverse of the Gaussians
        std::vector<double> z = {0.}, w;
        for (double x : oscillator_rule(quanta / 2 + 1, 1.).x) {
            z.push_back(x);
            z.push_back(-x);
        }
        const int n = z.size();
        std::vector<std::vector<double>> h; // [node][quanta]
        for (double x : z) {
            std::vector<double> f = {std::pow(M_PI, -0.25) * std::exp(-0.5 * x * x)};
            double sum = f[0] * f[0];
            for (int k = 0; k + 1 < n; k++) {
                f.push_back(std::sqrt(2. / (k + 1)) * x * f[k] - (k > 0 ? std::sqrt(k / (k + 1.)) * f[k - 1] : 0.));
                sum += f.back() * f.back();
            }
            w.push_back(1. / sum);
            h.push_back(f);
        }
        const int size = quanta + 1;
        for (size_t shell = 0; shell < levels.size(); shell++) {
            const Level& x = levels[shell];
            std::vector<double> radial(n * n * n), cosine(n * n * n), phi(n * n);
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) {
                    phi[i * n + j] = std::atan2(z[j], z[i]);
                    for (int k = 0; k < n; k++) {
                        const double r = std::sqrt(z[i] * z[i] + z[j] * z[j] + z[k] * z[k]);
                        radial[(i * n + j) * n + k] = radial_function(x.wave, x.l, 1., r) * w[i] * w[j] * w[k];
                        cosine[(i * n + j) * n + k] = r > 0. ? z[k] / r : 0.;
                    }
                }
            for (int m = -x.l; m <= x.l; m++) {
                const int odd = (x.l + m) & 1, number = orbitals[odd], orbital = place[shell][m + x.l];
                // [n1][n2][n3] in three steps; the part with cos(m phi) has even n2, the one with sin(m phi) odd n2
                std::vector<double> one(n * n * size, 0.), two(n * size * size, 0.), three(size * size * size, 0.);
                for (int i = 0; i < n * n; i++)
                    for (int k = 0; k < n; k++) {
                        const double angular = gsl_sf_legendre_sphPlm(x.l, std::abs(m), cosine[i * n + k]) * (m < 0 && m % 2 != 0 ? -1. : 1.);
                        for (int n3 = odd; n3 < size; n3 += 2) one[i * size + n3] += radial[i * n + k] * angular * h[k][n3];
                    }
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++)
                        for (int n2 = 0; n2 < size; n2++) {
                            const double f = h[j][n2] * (n2 % 2 == 0 ? std::cos(m * phi[i * n + j]) : std::sin(m * phi[i * n + j]));
                            for (int n3 = odd; n3 < size; n3 += 2) two[(i * size + n2) * size + n3] += f * one[(i * n + j) * size + n3];
                        }
                for (int i = 0; i < n; i++)
                    for (int n1 = 0; n1 < size; n1++)
                        for (int n2 = 0; n2 < size; n2++)
                            for (int n3 = odd; n3 < size; n3 += 2) three[(n1 * size + n2) * size + n3] += h[i][n1] * two[(i * size + n2) * size + n3];
                double largest = 0.;
                for (size_t row = 0; row < rows[odd].size(); row++) {
                    const std::array<int, 3>& q = rows[odd][row];
                    const double value = ((q[1] / 2) % 2 == 0 ? 1. : -1.) * three[(q[0] * size + q[1]) * size + q[2]];
                    largest = std::max(largest, std::fabs(value));
                    coefficients[odd][row * number + orbital] = value;
                }
                for (size_t row = 0; row < rows[odd].size(); row++)
                    if (std::fabs(coefficients[odd][row * number + orbital]) < 1e-14 * largest) coefficients[odd][row * number + orbital] = 0.;
            }
        }
    }

    /// The operator applied to all orbitals of one kind: w.re, w.im [row][orbital]
    void displace(double X, double Y, double c, int odd, Work& w) const {
        w.one.calculate(quanta, X, Y * c); // x along direction 1
        w.two.calculate(quanta, 0., Y * std::sqrt(std::max(0., 1. - c * c)));
        w.two.rotate();
        const int number = orbitals[odd], size = quanta + 1;
        const std::vector<double>& f = coefficients[odd];
        w.moved.resize((size_t)size * number);
        w.re.assign(f.size(), 0.);
        w.im.assign(f.size(), 0.);
        for (const Block& b : blocks[odd])
            for (int n1 = 0; n1 <= b.largest; n1++) {
                // direction 2 for this n1, then its part of direction 1
                std::fill(w.moved.begin(), w.moved.end(), 0.);
                const double* in = &f[(size_t)offset(b, n1) * number];
                for (int to = 0; to <= b.largest; to++) {
                    double* out = &w.moved[(size_t)to * number];
                    for (int from = 0; from <= b.largest - n1; from++) {
                        const double v = w.two.re[to * size + from], *x = in + (size_t)from * number;
#pragma omp simd
                        for (int a = 0; a < number; a++) out[a] += v * x[a];
                    }
                }
                for (int to = 0; to <= b.largest; to++) {
                    const double vr = w.one.re[to * size + n1], vi = w.one.im[to * size + n1];
                    const size_t length = (size_t)(b.largest - to + 1) * number, start = (size_t)offset(b, to) * number;
                    const double* x = w.moved.data();
                    double *re = &w.re[start], *im = &w.im[start];
#pragma omp simd
                    for (size_t a = 0; a < length; a++) {
                        re[a] += vr * x[a];
                        im[a] += vi * x[a];
                    }
                }
            }
    }
};

/// Both species
std::array<std::vector<Occupied>, 2> occupied_states(const MeanField& field, int A, int Z) {
    if (A < 2) throw Error("WignerAtRest: a nucleus needs at least two nucleons");
    std::array<std::vector<Occupied>, 2> result;
    const int number[2] = {Z, A - Z};
    for (int t = 0; t < 2; t++)
        if (number[t] > 0) result[t].emplace_back(field, Species(t), number[t]);
    return result;
}

/// The two form factors per nucleon
std::array<double, 2> expectation(const std::array<std::vector<Occupied>, 2>& states, int A, double X, double Y, double c, Occupied::Work& w) {
    std::array<Complex, 2> all = {{1., 1.}}, one = {{0., 0.}};
    for (int t = 0; t < 2; t++)
        if (!states[t].empty()) all[t] = states[t][0].determinant(X, Y, c, A, w, one[t]);
    std::array<double, 2> F = {{0., 0.}};
    for (int t = 0; t < 2; t++)
        if (!states[t].empty()) F[t] = (one[t] * all[1 - t]).real() / states[t][0].nucleons;
    return F;
}

/// w from F at the nodes of a rule: [x][y] values, functions of the Gaussian exp(-nu(x^2)/2), exp(-(y^2)/2 ...) in units of the oscillator
struct Transform {
    Nodes rule;
    std::vector<std::vector<double>> functions; ///< [node][n]
    double width;
    int number;
    /// @param size number of nodes @param number of functions @param width parameter of the functions
    Transform(int size, int number, double width) : rule(oscillator_rule(size, width)), width(width), number(number) {
        std::vector<double> R(number);
        for (double x : rule.x) {
            oscillator(number - 1, 0, x, width, R.data());
            functions.push_back(R);
        }
    }
    /// @param F [x][y] at the nodes @param p @param r in units of the oscillator @return [p][r]
    std::vector<double> operator()(const std::vector<double>& F, const std::vector<double>& p, const std::vector<double>& r) const {
        const int n = rule.x.size();
        std::vector<double> half(n * number, 0.), c(number * number, 0.);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                for (int b = 0; b < number; b++) half[i * number + b] += rule.w[j] * functions[j][b] * F[i * n + j];
        double largest = 0.;
        for (int i = 0; i < n; i++)
            for (int a = 0; a < number; a++)
                for (int b = 0; b < number; b++) c[a * number + b] += rule.w[i] * functions[i][a] * half[i * number + b];
        for (double x : c) largest = std::max(largest, std::fabs(x));
        for (int a = 0; a < number; a++)
            for (int b = 0; b < number; b++) {
                double& x = c[a * number + b];
                if (std::fabs(x) < 1e-14 * largest) x = 0.;
                x *= 2. / M_PI * ((a + b) % 2 == 0 ? 1. : -1.);
            }
        std::vector<double> R(number), rows, result(p.size() * r.size(), 0.);
        for (double y : r) {
            oscillator(number - 1, 0, y, 1. / width, R.data());
            rows.insert(rows.end(), R.begin(), R.end());
        }
        for (size_t i = 0; i < p.size(); i++) {
            oscillator(number - 1, 0, p[i], 1. / width, R.data());
            for (size_t j = 0; j < r.size(); j++)
                for (int a = 0; a < number; a++)
                    for (int b = 0; b < number; b++) result[i * r.size() + j] += R[a] * rows[j * number + b] * c[a * number + b];
        }
        return result;
    }
};

} // namespace

std::array<double, 2> WignerAtRest::form_factor(const MeanField& field, int A, int Z, double nu, double x, double y, double cosine) {
    Occupied::Work w;
    return expectation(occupied_states(field, A, Z), A, x * std::sqrt(nu), y / std::sqrt(nu), cosine, w);
}

WignerAtRest::WignerAtRest(const MeanField& field, int A, int Z, double nu, const std::vector<double>& p, const std::vector<double>& r, double reference_nu, double refine) : nr(r.size()) {
    const double start = omp_get_wtime(), root = std::sqrt(nu);
    const std::array<std::vector<Occupied>, 2> states = occupied_states(field, A, Z);
    int quanta = 0;
    for (const auto& s : states)
        if (!s.empty()) quanta = std::max(quanta, s[0].quanta);
    // F is a polynomial of this degree in x^2 and y^2 times a Gaussian, apart from the small changes by the other nucleons and by the bounded factor
    const int more = (int)std::lround((6 + 40 / A) * refine), many = (int)std::lround((12 + 40 / A) * refine);
    const Transform exact(quanta + 2 + more, quanta + 1 + more / 2, 0.5 * (1. - 1. / A)), moving(quanta + 2 + many, quanta + 1 + many / 2, 0.5);
    const Nodes angle = gauss_legendre((int)std::lround(8 * refine), 0., 1.); // even in the cosine: time reversal and parity
    const int n = exact.rule.x.size(), m = moving.rule.x.size(), nc = angle.x.size();
    std::array<std::vector<double>, 2> F, G;
    for (int t = 0; t < 2; t++) {
        F[t].assign(n * n, 0.);
        G[t].assign(m * m, 0.);
    }
#pragma omp parallel
    {
        Occupied::Work w;
#pragma omp for schedule(dynamic)
        for (int i = 0; i < n * n; i++)
            for (int k = 0; k < nc; k++) {
                const std::array<double, 2> f = expectation(states, A, exact.rule.x[i / n], exact.rule.x[i % n], angle.x[k], w);
                for (int t = 0; t < 2; t++) F[t][i] += angle.w[k] * f[t];
            }
#pragma omp for schedule(dynamic)
        for (int i = 0; i < m * m; i++) {
            const double X = moving.rule.x[i / m], Y = moving.rule.x[i % m];
            const double factor = bounded_factor(reference_nu / nu * X * X / (4. * A)) * bounded_factor(nu / reference_nu * Y * Y / (4. * A));
            for (int k = 0; k < nc; k++)
                for (int t = 0; t < 2; t++)
                    if (!states[t].empty()) G[t][i] += angle.w[k] * factor * states[t][0].sum(X, Y, angle.x[k], w) / states[t][0].nucleons;
        }
    }
    std::vector<double> P, R;
    for (double x : p) P.push_back(x / root);
    for (double x : r) R.push_back(x * root);
    for (int t = 0; t < 2; t++) {
        rest[t] = exact(F[t], P, R);
        change[t] = moving(G[t], P, R);
    }
    logger::debug() << "[WignerAtRest] " << quanta << " quanta, " << n << " x " << n << " x " << nc << " nodes, " << omp_get_wtime() - start << " s" << std::endl;
}

} // namespace lca
