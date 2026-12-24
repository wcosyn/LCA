#include "wigner_density.h"
#include "correlation_functions.h"
#include "flat_key_map.h"
#include "log.h"
#include "pair_waves.h"
#include "sphbessel.h"
#include "tensor_me.h"

#include <gsl/gsl_sf_coupling.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <omp.h>

namespace lca {

namespace {

const int CHANNELS = 4;               // pp, nn, np_p, np_n
const int TYPES = 3;                  // operator on one side: 1 or central (the same strengths), tensor, spin-isospin
const int CLASSES = TYPES * TYPES;    // types of bra and ket
const int WIDTH = CLASSES * CHANNELS; // numbers per c.m. pair

/*
 * Interchanging bra and ket gives the coefficient of chi_tq Theta_qm (relative) chi_kb Theta_bm (c.m.) a sign (-1)^(q+b). So the types (i,j) and (j,i) are
 * needed only as S_ij + (-1)^(q+b) S_ji. For even q+b these are 6 numbers per channel, for odd q+b 3, because the other integrals vanish. "Slots" of a strength:
 * 0-2 (i,i), 3-5 S_ij + S_ji for (i,j) = (0,1), (0,2), (1,2), 6-8 S_ij - S_ji.
 */
constexpr int SLOTS[2] = {6, 3}, FIRST_SLOT[2] = {0, 6}; // for even and odd q+b
const int TERMS = WignerDensity::TERMS;
const int COLUMNS = TERMS * CHANNELS;
const int LOCAL = 12;  // points of the interpolation in rho
const double NEGLIGIBLE = 1e-60; // smaller values in the angular integrals are zero
const int ANGULAR = 8; // different angular integrals of the products of correlation functions

double sign(int n) {
    return n & 1 ? -1. : 1.;
}

/// Position of a quantum number set in a list without repetitions
template <class Key>
int position(std::map<Key, int>& known, std::vector<Key>& list, const Key& key) {
    const auto found = known.insert({key, (int)list.size()});
    if (found.second)
        list.push_back(key);
    return found.first->second;
}

/// Theta_lm(c): spherical harmonics Y_lm at phi = 0 for l <= lmax, 0 <= m <= l; the index of (l, m) is l(l+1)/2+m
int harmonic(int l, int m) {
    return l * (l + 1) / 2 + m;
}
void harmonics(int lmax, double c, double* out) {
    const double s = std::sqrt(std::max(0., 1. - c * c));
    double diagonal = 1. / std::sqrt(4. * M_PI);
    for (int m = 0; m <= lmax; m++) {
        if (m)
            diagonal *= -s * std::sqrt((2. * m + 1.) / (2. * m));
        out[harmonic(m, m)] = diagonal;
        for (int l = m + 1; l <= lmax; l++) {
            const double f = std::sqrt((4. * l * l - 1.) / (l * l - m * m));
            double value = c * out[harmonic(l - 1, m)];
            if (l > m + 1)
                value -= std::sqrt(((l - 1.) * (l - 1.) - m * m) / (4. * (l - 1.) * (l - 1.) - 1.)) * out[harmonic(l - 2, m)];
            out[harmonic(l, m)] = f * value;
        }
    }
}

/**
 * The same functions at several points together.
 * @param lmax largest l
 * @param c cosines
 * @param out [m], for every m that is wanted: Theta_lm in out[m][(l-m)*(number of points) + j]
 */
void harmonics(int lmax, const std::vector<double>& c, const std::vector<double*>& out) {
    const int number = c.size();
    std::vector<double> diagonal(number, 1. / std::sqrt(4. * M_PI));
    for (int m = 0; m < (int)out.size(); m++) {
        double* first = out[m];
        for (int j = 0; j < number; j++) {
            if (m)
                diagonal[j] *= -std::sqrt(std::max(0., 1. - c[j] * c[j])) * std::sqrt((2. * m + 1.) / (2. * m));
            first[j] = std::fabs(diagonal[j]) < NEGLIGIBLE ? 0. : diagonal[j];
        }
        for (int l = m + 1; l <= lmax; l++) {
            const double f = std::sqrt((4. * l * l - 1.) / (l * l - m * m)), g = l > m + 1 ? std::sqrt(((l - 1.) * (l - 1.) - m * m) / (4. * (l - 1.) * (l - 1.) - 1.)) : 0.;
            double* here = first + (l - m) * number;
            const double *before = here - number, *second = l > m + 1 ? before - number : before;
#pragma omp simd
            for (int j = 0; j < number; j++)
                here[j] = f * (c[j] * before[j] - g * second[j]);
            for (int j = 0; j < number; j++)
                if (std::fabs(here[j]) < NEGLIGIBLE)
                    here[j] = 0.;
        }
    }
}

/// Coefficient of an oscillator function chi_nl Theta_lm
struct Index {
    int l, n;
    int degree() const { return l + 2 * n; }
};

/// All (l, n) with l >= m and l+2n <= degree, sorted by the degree
std::vector<Index> indices(int m, int degree) {
    std::vector<Index> list;
    for (int d = m; d <= degree; d++)
        for (int l = d; l >= m; l -= 2)
            list.push_back({l, (d - l) / 2});
    return list;
}

/// number of (l, n) of indices(m, ...) with a degree <= degree
int count(int m, int degree) {
    int sum = 0;
    for (int d = m; d <= degree; d++)
        sum += (d - m) / 2 + 1;
    return sum;
}

/// number of (l, n) with m <= l+2n <= degree and l+2n even (odd = 0) or odd (odd = 1)
int count(int m, int degree, int odd) {
    int sum = 0;
    for (int d = m + ((m + odd) & 1); d <= degree; d += 2)
        sum += (d - m) / 2 + 1;
    return sum;
}

/// One radial function with its angular momentum: R_nl(r), times r^2 for the tensor operator (its correlation function is divided by r^2)
struct Function {
    int n, l, lp, tensor;
    int degree() const { return 2 * n + l + 2 * tensor; }
    bool operator<(const Function& o) const { return std::array<int, 4>{{n, l, lp, tensor}} < std::array<int, 4>{{o.n, o.l, o.lp, o.tensor}}; }
};

/// Four numbers at a time. Only used by pointer or as a local variable, never as an argument by value (its ABI depends on the compiler flags)
typedef double Four __attribute__((vector_size(32), aligned(8), may_alias));

Four* four(double* p) {
    return reinterpret_cast<Four*>(p);
}
const Four* four(const double* p) {
    return reinterpret_cast<const Four*>(p);
}

/// All links with the same relative functions of bra and ket and the same rank
struct Entry {
    int a, b, rank, degree;       ///< functions, rank, degree of the product of the functions
    std::vector<int> classes;     ///< types of bra and ket, after merge_functions() empty: all slots
    std::vector<int> centres;     ///< c.m. pairs
    std::vector<double> strengths; ///< [c.m. pair][class][channel], after merge_functions() for even b
    std::vector<double> odd;       ///< after merge_functions(): the same for odd b
};

/// @param q c.m. pair N L N' L' @return degree of its product of functions
int centre_degree(const std::array<int, 4>& q) {
    return 2 * (q[0] + q[2]) + q[1] + q[3];
}

/// @param centres c.m. pairs N L N' L', all pairs of some functions N L @return the numbers of the ones with bra and ket interchanged
std::vector<int> interchange(const std::vector<std::array<int, 4>>& centres) {
    std::map<std::array<int, 4>, int> known;
    for (size_t i = 0; i < centres.size(); i++)
        known[centres[i]] = i;
    std::vector<int> numbers;
    for (const std::array<int, 4>& c : centres)
        numbers.push_back(known.at({{c[2], c[3], c[0], c[1]}}));
    return numbers;
}

/**
 * The entries in terms of the oscillator functions with the angular momentum l' after the operator. The function r^2 R_nl(r) of a tensor operator is r^l'
 * times a polynomial in r^2 times the same Gaussian, i.e. a finite sum of functions R_n'l'(r), so all operators and all l with the same l' share a few
 * functions and the pairs of them are much fewer than the entries. Of the pairs (a,b) and (b,a) only one is kept, see SLOTS.
 * @param[in,out] functions old functions, replaced by the new ones
 * @param[in,out] entries sorted out by the new pairs of functions, with slots in place of types and the c.m. pairs with the largest degree first.
 * Interchanging N L and N' L' gives the c.m. coefficient a sign (-1)^(K+L+L'+b), so the two pairs are added, separately for even and odd b.
 * @param centres c.m. pairs N L N' L'
 * @param nu oscillator parameter
 */
void merge_functions(std::vector<Function>& functions, std::vector<Entry>& entries, const std::vector<std::array<int, 4>>& centres, double nu) {
    struct Part {
        int function;
        double factor;
    };
    std::map<Function, int> known;
    std::vector<Function> merged;
    std::vector<std::vector<Part>> parts;
    for (const Function& f : functions) {
        const int nmax = (f.degree() - f.lp) / 2;
        std::vector<double> c(nmax + 1, 0.);
        if (f.tensor) {
            const Nodes rule = oscillator_rule(f.degree() + 2, nu);
            std::vector<double> R(f.n + 1), Rp(nmax + 1);
            for (size_t i = 0; i < rule.x.size(); i++) {
                oscillator(f.n, f.l, rule.x[i], nu, R.data());
                oscillator(nmax, f.lp, rule.x[i], nu, Rp.data());
                for (int n = 0; n <= nmax; n++)
                    c[n] += rule.w[i] * rule.x[i] * rule.x[i] * R[f.n] * Rp[n];
            }
        } else
            c[f.n] = 1.;
        parts.push_back({});
        for (int n = 0; n <= nmax; n++)
            if (std::fabs(c[n]) * nu > 1e-13 || (!f.tensor && c[n] != 0.))
                parts.back().push_back({position(known, merged, Function{n, f.lp, f.lp, 0}), c[n]});
    }
    const std::vector<int> interchanged = interchange(centres);
    // groups of entries with the same angular momenta: they do not share new entries
    std::map<std::array<int, 3>, std::vector<int>> by_waves;
    for (size_t i = 0; i < entries.size(); i++) {
        const int la = functions[entries[i].a].lp, lb = functions[entries[i].b].lp;
        by_waves[{{std::min(la, lb), std::max(la, lb), entries[i].rank}}].push_back(i);
    }
    std::vector<std::vector<int>> groups;
    for (auto& g : by_waves)
        groups.push_back(std::move(g.second));
    std::vector<std::vector<Entry>> out(groups.size());
#pragma omp parallel
    {
        std::vector<int> where(centres.size(), -1);
#pragma omp for schedule(dynamic, 1)
        for (size_t g = 0; g < groups.size(); g++) {
            struct Source {
                int entry;
                bool swap; // bra and ket interchanged
                double factor;
            };
            std::map<std::pair<int, int>, std::vector<Source>> targets;
            for (int i : groups[g])
                for (const Part& a : parts[entries[i].a])
                    for (const Part& b : parts[entries[i].b]) {
                        const bool swap = merged[b.function] < merged[a.function];
                        targets[swap ? std::make_pair(b.function, a.function) : std::make_pair(a.function, b.function)].push_back({i, swap, a.factor * b.factor});
                    }
            std::vector<double> sum;
            for (const auto& target : targets) {
                Entry e;
                e.a = target.first.first;
                e.b = target.first.second;
                e.rank = entries[groups[g][0]].rank;
                e.degree = merged[e.a].degree() + merged[e.b].degree();
                sum.clear();
                for (const Source& source : target.second) {
                    const Entry& old = entries[source.entry];
                    const size_t width = old.classes.size() * CHANNELS;
                    for (size_t j = 0; j < old.centres.size(); j++) {
                        const int given = source.swap ? interchanged[old.centres[j]] : old.centres[j], centre = std::min(given, interchanged[given]);
                        const double fold = given == centre ? 1. : sign(e.rank + centres[given][1] + centres[given][3]); // for even b
                        int& index = where[centre];
                        if (index < 0) {
                            index = e.centres.size();
                            e.centres.push_back(centre);
                            sum.resize(sum.size() + 2 * WIDTH, 0.); // for even and odd b
                        }
                        const double* in = &old.strengths[j * width];
                        double* to = &sum[(size_t)index * 2 * WIDTH];
                        for (size_t c = 0; c < old.classes.size(); c++) {
                            int i = old.classes[c] / TYPES, j = old.classes[c] % TYPES;
                            if (source.swap)
                                std::swap(i, j);
                            const int slot = i == j ? i : i + j + 2;
                            for (int odd = 0; odd < 2; odd++) {
                                const double f = source.factor * (odd && given != centre ? -fold : fold);
                                double* here = to + odd * WIDTH;
                                for (int k = 0; k < CHANNELS; k++)
                                    here[slot * CHANNELS + k] += f * in[c * CHANNELS + k];
                                if (i != j)
                                    for (int k = 0; k < CHANNELS; k++)
                                        here[(slot + 3) * CHANNELS + k] += (i < j ? f : -f) * in[c * CHANNELS + k];
                            }
                        }
                    }
                }
                std::vector<int> order(e.centres.size());
                std::iota(order.begin(), order.end(), 0);
                std::stable_sort(order.begin(), order.end(), [&](int i, int j) { return centre_degree(centres[e.centres[i]]) > centre_degree(centres[e.centres[j]]); });
                std::vector<int> sorted;
                e.strengths.reserve(sum.size() / 2);
                e.odd.reserve(sum.size() / 2);
                for (int j : order) {
                    where[e.centres[j]] = -1;
                    sorted.push_back(e.centres[j]);
                    const double* first = &sum[(size_t)j * 2 * WIDTH];
                    e.strengths.insert(e.strengths.end(), first, first + WIDTH);
                    e.odd.insert(e.odd.end(), first + WIDTH, first + 2 * WIDTH);
                }
                e.centres = std::move(sorted);
                out[g].push_back(std::move(e));
            }
            for (int i : groups[g]) { // not needed any more
                std::vector<double>().swap(entries[i].strengths);
                std::vector<int>().swap(entries[i].centres);
            }
        }
    }
    entries.clear();
    for (auto& g : out)
        for (Entry& e : g)
            entries.push_back(std::move(e));
    functions = std::move(merged);
}

/// sum[i][e] = sum_j weights[i*stride + j] rows[j][e] for N numbers e of four channels and P points i together; the sums stay in registers
template <int N, int P>
void product_sum(int number, const double* weights, size_t stride, const double* rows, Four* sum) {
    Four a[P * N] = {};
    for (int j = 0; j < number; j++) {
        const Four* x = four(rows + (size_t)j * (N * CHANNELS));
        for (int i = 0; i < P; i++) {
            const double w = weights[i * stride + j];
            for (int e = 0; e < N; e++)
                a[i * N + e] += w * x[e];
        }
    }
    for (int e = 0; e < P * N; e++)
        sum[e] = a[e];
}

/// out[t][e] += sum_j weights[t*stride + j] rows[j][e] for t < points
template <int N, int P>
void add_products(int points, int number, const double* weights, size_t stride, const double* rows, double* out) {
    Four sum[P * N];
    int t = 0;
    for (; t + P <= points; t += P) {
        product_sum<N, P>(number, weights + t * stride, stride, rows, sum);
        for (int e = 0; e < P * N; e++)
            four(out)[t * N + e] += sum[e];
    }
    for (; t < points; t++) {
        product_sum<N, 1>(number, weights + t * stride, stride, rows, sum);
        for (int e = 0; e < N; e++)
            four(out)[t * N + e] += sum[e];
    }
}

/**
 * sum[i][e] = sum_n value[i*stride + n] coefficients[place[n]][e] for N numbers e of four channels and P points i together, so that the sums stay in
 * registers and do not wait for each other.
 */
template <int N, int P>
void radial_sum(int number, const double* value, size_t stride, const double* coefficients, const int* place, Four* sum) {
    Four a[P * N] = {};
    for (int n = 0; n < number; n++) {
        const Four* x = four(coefficients + (size_t)place[n] * (N * CHANNELS));
        for (int i = 0; i < P; i++) {
            const double v = value[i * stride + n];
            for (int e = 0; e < N; e++)
                a[i * N + e] += v * x[e];
        }
    }
    for (int e = 0; e < P * N; e++)
        sum[e] = a[e];
}

/// out[i] = sum_j y[i][j] in[j] for N functions y together; in and out have ANGULAR numbers
template <int N>
void angular_sum(int number, const double* const* y, const double* in, double* const* out) {
    Four low[N] = {}, high[N] = {};
    for (int j = 0; j < number; j++) {
        const Four *a = four(in + j * ANGULAR), *b = a + 1;
        for (int i = 0; i < N; i++) {
            low[i] += y[i][j] * *a;
            high[i] += y[i][j] * *b;
        }
    }
    for (int i = 0; i < N; i++) {
        four(out[i])[0] = low[i];
        four(out[i])[1] = high[i];
    }
}

/// Two dimensional grid for the coefficients of products of shifted oscillator functions
class Shifted {
public:
    Shifted(int degree, int lmax, double nu) : nu(nu), lmax(lmax), radial(oscillator_rule(degree / 2 + 2, 2. * nu)), angle(gauss_legendre(degree + 2, -1., 1.)), points(radial.x.size() * angle.x.size()) {
        const int nmax = degree / 2;
        chi.resize(degree + 1);
        std::vector<double> R(nmax + 1);
        for (int l = 0; l <= degree; l++) {
            chi[l].resize((nmax + 1) * radial.x.size());
            for (size_t i = 0; i < radial.x.size(); i++) {
                oscillator(nmax, l, radial.x[i], 2. * nu, R.data());
                for (int n = 0; n <= nmax; n++)
                    chi[l][n * radial.x.size() + i] = 2. * M_PI * R[n] * radial.w[i];
            }
        }
        stride = (degree + 4) / 4 * 4;
        theta.assign((degree + 1) * angle.x.size() * stride, 0.);
        std::vector<double> Y(harmonic(degree + 1, 0));
        for (size_t j = 0; j < angle.x.size(); j++) {
            harmonics(degree, angle.x[j], Y.data());
            for (int m = 0; m <= degree; m++)
                for (int l = m; l <= degree; l++)
                    theta[(m * angle.x.size() + j) * stride + l - m] = Y[harmonic(l, m)] * angle.w[j];
        }
    }

    /// The functions at one shift, before the use of couple() and project()
    struct Values {
        std::vector<double> minus, plus;                     ///< distances |r -+ xi/2|
        std::vector<std::vector<double>> Yminus, Yplus;      ///< harmonics at these points
        std::map<std::array<int, 3>, std::vector<double>> B; ///< angular functions for one projection
        int projection = -1;
    };

    Values values(double xi) const {
        Values v;
        const int number = harmonic(lmax + 1, 0);
        v.Yminus.assign(number, std::vector<double>(points));
        v.Yplus.assign(number, std::vector<double>(points));
        std::vector<double> Y(number);
        for (size_t i = 0, k = 0; i < radial.x.size(); i++) {
            for (size_t j = 0; j < angle.x.size(); j++, k++) {
                const double r = radial.x[i], z = r * angle.x[j], perpendicular = r * r * (1. - angle.x[j] * angle.x[j]);
                for (int side = 0; side < 2; side++) {
                    const double shifted = z + (side ? 0.5 : -0.5) * xi, d = std::sqrt(perpendicular + shifted * shifted);
                    (side ? v.plus : v.minus).push_back(d);
                    harmonics(lmax, d > 0. ? shifted / d : 1., Y.data());
                    for (int h = 0; h < number; h++)
                        (side ? v.Yplus : v.Yminus)[h][k] = Y[h];
                }
            }
        }
        return v;
    }

    /// Radial function at the points of one side
    std::vector<double> function(const Function& f, const std::vector<double>& r) const {
        std::vector<double> R(f.n + 1), out(points);
        for (size_t k = 0; k < points; k++) {
            oscillator(f.n, f.l, r[k], nu, R.data());
            out[k] = R[f.n] * (f.tensor ? r[k] * r[k] : 1.);
        }
        return out;
    }

    /**
     * @brief Component m of rank K of Y*_la(r - xi/2) Y_lb(r + xi/2): (2K+1) sum over ma-mb = m of (-1)^(la-ma) (la K lb; -ma m mb) Y*_la,ma Y_lb,mb.
     *
     * The matrix elements between states with projections are these components times those of a tensor operator with reduced matrix element 1.
     */
    const std::vector<double>& coupled(Values& v, int la, int lb, int K, int m) const {
        if (v.projection != m) {
            v.B.clear();
            v.projection = m;
        }
        const auto found = v.B.insert({{{la, lb, K}}, {}});
        std::vector<double>& B = found.first->second;
        if (!found.second)
            return B;
        B.assign(points, 0.);
        for (int ma = std::max(-la, m - lb); ma <= std::min(la, m + lb); ma++) {
            const int mb = ma - m;
            const double three = gsl_sf_coupling_3j(2 * la, 2 * K, 2 * lb, -2 * ma, 2 * m, 2 * mb);
            if (three == 0.)
                continue;
            const double c = (2. * K + 1.) * sign(la - ma) * three * (ma < 0 ? sign(ma) : 1.) * (mb < 0 ? sign(mb) : 1.);
            const double *y = v.Yminus[harmonic(la, std::abs(ma))].data(), *z = v.Yplus[harmonic(lb, std::abs(mb))].data();
            for (size_t k = 0; k < points; k++)
                B[k] += c * y[k] * z[k];
        }
        return B;
    }

    /// Coefficients of f g B in the functions chi_nl Theta_lm (a list from indices(m, ...), the first number of them)
    void project(const std::vector<double>& f, const std::vector<double>& g, const std::vector<double>& B, int m, const std::vector<Index>& list, int number, double* out) const {
        const int nr = radial.x.size(), nc = angle.x.size(), degree = number ? list[number - 1].degree() : -1;
        std::array<double, 128> partial;
        std::vector<double>& rows = work();
        rows.resize((degree + 1) * nr);
        const double* harmonic_m = &theta[m * nc * stride]; // [angle][l-m]
        for (int i = 0; i < nr; i++) {
            const double *x = &f[i * nc], *y = &g[i * nc], *z = &B[i * nc];
#pragma omp simd
            for (int j = 0; j < nc; j++)
                partial[j] = x[j] * y[j] * z[j];
            for (int first = 0; first <= degree - m; first += 8) { // 8 values of l at a time
                Four a = {}, b = {};
                const bool both = first + 4 <= degree - m;
                for (int j = 0; j < nc; j++) {
                    const double* t = harmonic_m + j * stride + first;
                    a += partial[j] * *four(t);
                    if (both)
                        b += partial[j] * *four(t + 4);
                }
                for (int l = first; l < std::min(first + 8, degree - m + 1); l++)
                    rows[(l + m) * nr + i] = l < first + 4 ? a[l - first] : b[l - first - 4];
            }
        }
        for (int k = 0; k < number; k++) {
            const double *x = &rows[list[k].l * nr], *y = &chi[list[k].l][list[k].n * nr];
            double sum = 0.;
#pragma omp simd reduction(+ : sum)
            for (int i = 0; i < nr; i++)
                sum += x[i] * y[i];
            out[k] = sum;
        }
    }

private:
    static std::vector<double>& work() {
        static thread_local std::vector<double> w;
        return w;
    }
    double nu;
    int lmax, stride;
    Nodes radial, angle;
    size_t points;
    std::vector<std::vector<double>> chi; ///< chi_nl at the radial nodes with weight and the factor 2 pi of the azimuth
    std::vector<double> theta;            ///< Theta_lm at the angular nodes with weight, [m][angle][l-m]
};

/// <((la S)ja La)J| T^K(rel).U^K(cm) |((lb S)jb Lb)J>/(2K+1) for unit reduced matrix elements
double scalar_product(int K, int S, int la, int ja, int La, int lb, int jb, int Lb, int J) {
    double sum = 0.;
    for (int Lambda = std::max(std::abs(la - La), std::abs(lb - Lb)); Lambda <= std::min(la + La, lb + Lb); Lambda++) {
        const double six = gsl_sf_coupling_6j(2 * Lambda, 2 * La, 2 * la, 2 * K, 2 * lb, 2 * Lb);
        if (six != 0.)
            sum += sign(lb + La + Lambda) * six * recoupling(la, S, ja, La, Lambda, J) * recoupling(lb, S, jb, Lb, Lambda, J);
    }
    return sum / (2. * K + 1.);
}

IsoMatrixElement to_matrix_element(const double* v) {
    return IsoMatrixElement(v[0], v[1], v[2], v[3]);
}

} // namespace

WignerDensity::WignerDensity(const ProjectedLinks& links, const options::Settings& s, double nu, const std::vector<double>& p, const std::vector<double>& r, const StateSelection& selection, double refine)
    : nr(r.size()), mf(p.size() * r.size()), corr(p.size() * r.size()) {
    if (p.empty() || r.empty())
        return;
    typedef ProjectedLinks::State State;
    const std::vector<State>& states = links.states();
    const double start = omp_get_wtime();

    // --- the strengths, summed over all links with the same functions
    std::map<Function, int> known_function;
    std::vector<Function> functions;
    std::map<std::array<int, 2>, int> known_wave;
    std::vector<std::array<int, 2>> centre_waves; // N L
    std::vector<int> wave_number;                 // of every state
    std::vector<std::array<int, 4>> centres; // N L of bra and ket, all combinations
    std::vector<Entry> entries;
    struct Wave {
        int function, type;
        double factor;
    };
    for (const State& a : states)
        wave_number.push_back(position(known_wave, centre_waves, {{a.N, a.L}}));
    for (const auto& bra : centre_waves)
        for (const auto& ket : centre_waves)
            centres.push_back({{bra[0], bra[1], ket[0], ket[1]}});
    std::vector<std::vector<Wave>> waves(states.size());
    for (size_t i = 0; i < states.size(); i++) {
        const State& a = states[i];
        const auto add = [&](const Function& f, int type, double factor) {
            const auto found = known_function.insert({f, (int)functions.size()});
            if (found.second)
                functions.push_back(f);
            waves[i].push_back({found.first->second, type, factor});
        };
        add({a.n, a.l, a.l, 0}, 0, 1.);
        if (s.corr.spinisospin)
            add({a.n, a.l, a.l, 0}, 2, (4. * a.S - 3.) * (4. * a.T - 3.));
        if (s.corr.tensor) {
            for (int lp = a.l < 2 ? a.l : a.l - 2; lp <= a.l + 2; lp += 2) {
                double factor = 0.;
                if (tensor_me(lp, a.l, a.S, a.j, a.T, factor) && factor != 0.)
                    add({a.n, a.l, lp, 1}, 1, factor);
            }
        }
    }
    int degree = 0, relative_degree = 0, centre_degree = 0, lmax = 0; // largest ones
    const auto all_links = links.links();
    // every thread has entries of its own; merge_functions() adds the ones with the same functions
#pragma omp parallel reduction(max : degree, relative_degree, centre_degree, lmax)
    {
        std::vector<Entry> own;
        // classes of a pair of functions: both plain, tensor on one side, on both sides
        static const std::vector<int> classes[2][2] = {{{0, 2, 6, 8}, {1, 7}}, {{3, 5}, {4}}};
        FlatKeyMap<int> known_entry, known_strength; // number of the entry of two functions and a rank; position of a c.m. pair in an entry
        FlatKeyMap<double> known_product;
        struct Projected { // strength for l' of bra and ket and a rank
            int la, lb, K;
            std::array<double, CHANNELS> v;
        };
        std::vector<Projected> projected;
#pragma omp for schedule(dynamic, 2000)
        for (size_t i = 0; i < all_links.size(); i++) {
            const ProjectedLinks::Link link = all_links[i];
            const State &a = states[link.a], &b = states[link.b];
            const double order = (link.a == link.b ? 1. : 2.) * selection.weight(a, b); // (a,b) and (b,a)
            if (order == 0.)
                continue;
            const int centre = wave_number[link.a] * centre_waves.size() + wave_number[link.b];
            projected.clear();
            for (const Wave& wa : waves[link.a]) {
                for (const Wave& wb : waves[link.b]) {
                    const Function &fa = functions[wa.function], &fb = functions[wb.function];
                    const std::vector<int>& list = classes[fa.tensor][fb.tensor];
                    const int column = std::find(list.begin(), list.end(), wa.type * TYPES + wb.type) - list.begin();
                    for (int K = std::max(std::abs(fa.lp - fb.lp), std::abs(a.L - b.L)); K <= std::min({fa.lp + fb.lp, a.L + b.L, a.j + b.j}); K++) {
                        auto found = std::find_if(projected.begin(), projected.end(), [&](const Projected& q) { return q.la == fa.lp && q.lb == fb.lp && q.K == K; });
                        if (found == projected.end()) {
                            IsoMatrixElement strength;
                            for (size_t k = 0; k < link.s.size(); k++) {
                                const int J = link.Jmin + (int)k;
                                unsigned long long key = 0;
                                for (int number : {K, a.S, fa.lp, a.j, a.L, fb.lp, b.j, b.L, J})
                                    key = key * 128 + number;
                                const double* product = known_product.find(key);
                                strength += link.s[k] * (product ? *product : known_product.insert(key, scalar_product(K, a.S, fa.lp, a.j, a.L, fb.lp, b.j, b.L, J)));
                            }
                            const double parity = order * sign(a.L + b.L + K); // component -m of the c.m. tensor from component m
                            projected.push_back({fa.lp, fb.lp, K, {{parity * strength.pp_res, parity * strength.nn_res, parity * strength.np_p_res, parity * strength.np_n_res}}});
                            found = projected.end() - 1;
                        }
                        const std::array<double, CHANNELS>& v = found->v;
                        if (std::all_of(v.begin(), v.end(), [](double y) { return std::fabs(y) < 1e-14; }))
                            continue;
                        const unsigned long long pair = ((unsigned long long)wa.function * functions.size() + wb.function) * 256 + K;
                        const int* known = known_entry.find(pair);
                        const int number = known ? *known : known_entry.insert(pair, (int)own.size());
                        if (!known)
                            own.push_back({wa.function, wb.function, K, fa.degree() + fb.degree(), list, {}, {}, {}});
                        Entry& entry = own[number];
                        const size_t width = list.size() * CHANNELS;
                        const unsigned long long key = ((unsigned long long)number << 32) + centre;
                        const int* place = known_strength.find(key);
                        const int index = place ? *place : known_strength.insert(key, (int)entry.centres.size());
                        if (!place) {
                            entry.centres.push_back(centre);
                            entry.strengths.resize(entry.strengths.size() + width, 0.);
                        }
                        for (int c = 0; c < CHANNELS; c++)
                            entry.strengths[index * width + column * CHANNELS + c] += wa.factor * wb.factor * v[c];
                        relative_degree = std::max(relative_degree, fa.degree() + fb.degree());
                        const int cm = 2 * (a.N + b.N) + a.L + b.L;
                        centre_degree = std::max(centre_degree, cm);
                        degree = std::max(degree, fa.degree() + fb.degree() + cm);
                        lmax = std::max({lmax, fa.lp, fb.lp, a.L, b.L});
                    }
                }
            }
        }
#pragma omp critical
        for (Entry& e : own)
            entries.push_back(std::move(e));
    }
    if (entries.empty())
        return;
    const size_t unmerged = entries.size();
    merge_functions(functions, entries, centres, nu);
    std::stable_sort(entries.begin(), entries.end(), [](const Entry& a, const Entry& b) { return a.rank != b.rank ? a.rank < b.rank : a.degree < b.degree; }); // one rank after the other: fewer c.m. coefficients in the cache
    int mmax = 0;
    size_t strengths = 0;
    for (const Entry& e : entries) {
        mmax = std::max(mmax, e.rank);
        strengths += e.centres.size();
    }
    const double t1 = omp_get_wtime();
    logger::debug() << "[WignerDensity] " << functions.size() << " functions, " << entries.size() << " relative pairs (from " << unmerged << "), " << centre_waves.size() << " c.m. functions, " << strengths
                    << " strengths, degree " << degree << " = " << relative_degree << " + " << centre_degree << ", m <= " << mmax << ", strengths " << t1 - start << " s" << std::endl;

    /*
     * --- Coefficients Q of chi_tq(rho) Theta_qm (relative) chi_kb(R) Theta_bm (c.m.). As functions of x they are x^(0 or 1) times a polynomial in x^2
     * times exp(-nu x^2/4), so they are needed at a few nodes only. The power of x is at most degree minus the degrees of the two functions, because every
     * product of functions is a polynomial of that total degree in the coordinates and x. So the numerous coefficients of high degree need the
     * smallest number of nodes: node number i has the coefficients with a sum of the degrees <= degree-2i, and Interpolation gives all values.
     */
    const Nodes few = oscillator_rule(degree / 2 + 2, 0.5 * nu);
    const Interpolation nested(few.x, degree / 2 + 1, nu);
    const int nfew = nested.nodes.size();
    struct Table { // the coefficients with q+b even or odd for one m and one node
        std::vector<int> rows, lengths; // for every c.m. index: first coefficient, number of relative ones
        std::vector<double> values;     // [coefficient][slot][channel]
    };
    typedef std::array<Table, 2> Tables;
    std::vector<std::vector<Index>> lists(mmax + 1);                 // c.m. indices
    std::vector<std::array<std::vector<Index>, 2>> relative(mmax + 1); // relative indices with q even, odd
    std::vector<std::array<std::vector<int>, 2>> origin(mmax + 1);     // their places in the list with both
    std::vector<std::vector<Tables>> Q(mmax + 1, std::vector<Tables>(nfew));
    for (int m = 0; m <= mmax; m++) {
        lists[m] = indices(m, std::max(relative_degree, centre_degree));
        for (size_t t = 0; t < lists[m].size(); t++) {
            relative[m][lists[m][t].l & 1].push_back(lists[m][t]);
            origin[m][lists[m][t].l & 1].push_back(t);
        }
        for (int i = 0; i < nfew; i++) {
            for (int odd = 0; odd < 2; odd++) {
                Table& table = Q[m][i][odd];
                table.rows.assign(1, 0);
                for (int k = 0; k < count(m, std::min(centre_degree, degree - 2 * i - m)); k++) { // every relative index has a degree >= m
                    const Index& cm = lists[m][k];
                    table.lengths.push_back(count(m, std::min(relative_degree, degree - 2 * i - cm.degree()), (cm.l + odd) & 1));
                    table.rows.push_back(table.rows.back() + table.lengths.back());
                }
                table.values.assign((size_t)table.rows.back() * SLOTS[odd] * CHANNELS, 0.);
            }
        }
    }
    // Q at x for one c.m. index from the values at the nodes, [relative index][number]; numbers: the first ones per coefficient that are wanted
    const auto row_at = [&](int m, int odd, int k, const Interpolation::Weights& weights, int numbers, std::vector<double>& out) {
        const int width = SLOTS[odd] * CHANNELS;
        const Index& cm = lists[m][k];
        const std::vector<Index>& list = relative[m][(cm.l + odd) & 1];
        out.assign((size_t)Q[m][0][odd].lengths[k] * numbers, 0.);
        for (int i = 0; i < nfew; i++) {
            const Table& table = Q[m][i][odd];
            if (k >= (int)table.lengths.size())
                break;
            const double* in = table.values.data() + (size_t)table.rows[k] * width;
            double* to = out.data();
            for (int t = 0; t < table.lengths[k];) { // all relative ones with the same degree have the same weight
                const int power = degree - cm.degree() - list[t].degree(), same = (list[t].degree() - m) / 2 + 1;
                const double c = weights[power & 1][power / 2][i];
                if (numbers == width) {
#pragma omp simd
                    for (int e = 0; e < same * width; e++)
                        to[e] += c * in[e];
                } else
                    for (int j = 0; j < same; j++)
                        for (int e = 0; e < numbers; e++)
                            to[j * numbers + e] += c * in[j * width + e];
                t += same;
                in += same * width;
                to += same * numbers;
            }
        }
    };
    std::vector<int> centre_degrees;
    for (const auto& q : centres)
        centre_degrees.push_back(::lca::centre_degree(q));
    const Shifted grid_rel(relative_degree, lmax, nu), grid_cm(centre_degree, lmax, nu);
#pragma omp parallel for schedule(dynamic, 1)
    for (int ix = 0; ix < nfew; ix++) {
        const double xi = nested.nodes[ix] * M_SQRT1_2;
        const int highest = degree - 2 * ix; // of the coefficients of this node
        Shifted::Values vr = grid_rel.values(xi), vc = grid_cm.values(xi);
        std::vector<std::vector<double>> fminus, fplus;
        for (const Function& f : functions) {
            fminus.push_back(grid_rel.function(f, vr.minus));
            fplus.push_back(grid_rel.function(f, vr.plus));
        }
        std::map<std::array<int, 2>, std::pair<std::vector<double>, std::vector<double>>> centre_functions;
        for (const auto& c : centres) {
            for (int side = 0; side < 2; side++) {
                const Function f = {c[2 * side], c[2 * side + 1], c[2 * side + 1], 0};
                auto& values = centre_functions[{{f.n, f.l}}];
                if (values.first.empty())
                    values = {grid_cm.function(f, vc.minus), grid_cm.function(f, vc.plus)};
            }
        }
        const size_t CHUNK = 64; // relative pairs that are added together
        std::array<std::vector<double>, 2> G, coefficients; // for even and odd q+b: [c.m. index][pair][slot][channel]; for even and odd q: [relative index][pair]
        std::vector<double> both, weights;
        for (int m = 0; m <= mmax; m++) {
            const std::vector<Index>& list = lists[m];
            Tables& tables = Q[m][ix];
            const int ncm = tables[0].lengths.size();
            if (ncm == 0)
                continue;
            // c.m. pairs for every rank, calculated when they are needed
            std::vector<std::vector<double>> centre_coefficients(centres.size() * (mmax + 1));
            const auto centre = [&](int c, int K) -> const double* {
                std::vector<double>& e = centre_coefficients[c * (mmax + 1) + K];
                if (e.empty()) {
                    const auto& q = centres[c];
                    e.assign(ncm, 0.);
                    grid_cm.project(centre_functions[{{q[0], q[1]}}].first, centre_functions[{{q[2], q[3]}}].second, grid_cm.coupled(vc, q[1], q[3], K, m), m, list, std::min(ncm, count(m, centre_degrees[c])), e.data());
                }
                return e.data();
            };
            std::vector<const Entry*> chunk;
            const auto flush = [&]() {
                if (chunk.empty())
                    return;
                const int largest = std::min(chunk.back()->degree, highest - m); // the entries of a rank are sorted
                both.resize(count(m, largest));
                for (int odd = 0; odd < 2; odd++)
                    coefficients[odd].assign((size_t)count(m, largest, odd) * CHUNK, 0.);
                for (size_t j = 0; j < chunk.size(); j++) {
                    const Entry& e = *chunk[j];
                    const Function &fa = functions[e.a], &fb = functions[e.b];
                    const int limit = std::min(e.degree, highest - m);
                    grid_rel.project(fminus[e.a], fplus[e.b], grid_rel.coupled(vr, fa.lp, fb.lp, e.rank, m), m, list, count(m, limit), both.data());
                    for (int odd = 0; odd < 2; odd++)
                        for (int t = 0; t < count(m, limit, odd); t++)
                            coefficients[odd][(size_t)t * CHUNK + j] = both[origin[m][odd][t]];
                }
                for (int k = 0; k < ncm; k++) {
                    for (int part = 0; part < 2; part++) {
                        Table& table = tables[part];
                        const int odd = (list[k].l + part) & 1, number = std::min(count(m, largest, odd), table.lengths[k]);
                        if (number == 0)
                            continue;
                        const double* rows = &G[part][(size_t)k * CHUNK * SLOTS[part] * CHANNELS];
                        double* q = table.values.data() + (size_t)table.rows[k] * SLOTS[part] * CHANNELS;
                        if (part)
                            add_products<SLOTS[1], 4>(number, chunk.size(), coefficients[odd].data(), CHUNK, rows, q);
                        else
                            add_products<SLOTS[0], 2>(number, chunk.size(), coefficients[odd].data(), CHUNK, rows, q);
                    }
                }
                chunk.clear();
            };
            for (int part = 0; part < 2; part++)
                G[part].resize((size_t)ncm * CHUNK * SLOTS[part] * CHANNELS);
            for (const Entry& e : entries) {
                if (e.rank < m || (m == 0 && ((functions[e.a].lp + functions[e.b].lp + e.rank) & 1)) || std::min(e.degree, highest - m) < m)
                    continue;
                // c.m. indices for which a pair has a coefficient: fewer for the later ones
                const int nc = e.centres.size(), used = std::min(ncm, count(m, centre_degrees[e.centres[0]]));
                if (used == 0)
                    continue;
                weights.resize((size_t)used * nc);
                for (int j = 0; j < nc; j++) {
                    const int length = std::min(used, count(m, centre_degrees[e.centres[j]]));
                    if (length == 0)
                        break;
                    const double* c = centre(e.centres[j], e.rank);
                    for (int k = 0; k < length; k++)
                        weights[(size_t)k * nc + j] = c[k];
                }
                if (!chunk.empty() && chunk.back()->rank != e.rank)
                    flush();
                const int place = chunk.size();
                for (int parity = 0; parity < 2; parity++) { // the strengths of one parity stay in the cache
                    const double* strength = (parity ? e.odd : e.strengths).data();
                    int pairs = nc;
                    for (int k = 0; k < ncm; k++) {
                        if ((list[k].l & 1) != parity)
                            continue;
                        Four sum[CLASSES] = {};
                        if (k < used) {
                            while (centre_degrees[e.centres[pairs - 1]] < list[k].degree())
                                pairs--;
                            product_sum<CLASSES, 1>(pairs, &weights[(size_t)k * nc], nc, strength, sum);
                        }
                        for (int part = 0; part < 2; part++)
                            for (int slot = 0; slot < SLOTS[part]; slot++)
                                four(&G[part][((size_t)k * CHUNK + place) * SLOTS[part] * CHANNELS])[slot] = sum[FIRST_SLOT[part] + slot];
                    }
                }
                chunk.push_back(&e);
                if (chunk.size() == CHUNK)
                    flush();
            }
            flush();
        }
    }
    const double t2 = omp_get_wtime();

    /*
     * --- Mean field: the functions of the two sides are orthogonal, and w is a finite sum of oscillator functions in p and r. In this form also the
     * exponentially small tail is right.
     */
    const double factor = 2. * 4. / M_PI / M_PI; // O(1)+O(2): both nucleons of a pair contribute the same
    {
        const int number = degree / 2 + 1;
        const Nodes fy = oscillator_rule(degree / 2 + 2, 0.5 / nu);
        const int ny = fy.x.size();
        std::vector<double> R(number + 1);
        const int nx = few.x.size();
        std::vector<std::array<double, CHANNELS>> F(nx * ny), c(number * number);
        std::vector<Interpolation::Weights> weights;
        for (double at : few.x)
            weights.push_back(nested.weights(at));
        std::vector<double> plain; // Q without correlation functions at a node of the rule
        for (auto& f : F)
            f.fill(0.);
        for (auto& f : c)
            f.fill(0.);
        std::vector<std::vector<double>> chi((degree + 1) * ny, std::vector<double>(number + 1)); // [l][y][n]
        for (int l = 0; l <= degree; l++)
            for (int iy = 0; iy < ny; iy++)
                oscillator(number, l, fy.x[iy] * M_SQRT1_2, 0.5 / nu, chi[l * ny + iy].data());
        for (int m = 0; m <= mmax; m++) {
            for (size_t k = 0; k < Q[m][0][0].lengths.size(); k++) { // only q = b contributes
                const Index cm = lists[m][k];
                const std::vector<Index>& list = relative[m][cm.l & 1];
                for (int ix = 0; ix < nx; ix++) {
                    row_at(m, 0, k, weights[ix], CHANNELS, plain);
                    for (int t = 0; t < Q[m][0][0].lengths[k]; t++) {
                        if (list[t].l != cm.l)
                            continue;
                        const double factor = (m ? 2. : 1.) * 2. * M_PI * M_PI * sign(cm.l + list[t].n + cm.n);
                        for (int iy = 0; iy < ny; iy++) {
                            const std::vector<double>& c = chi[cm.l * ny + iy];
                            for (int i = 0; i < CHANNELS; i++)
                                F[ix * ny + iy][i] += factor * c[list[t].n] * c[cm.n] * plain[t * CHANNELS + i];
                        }
                    }
                }
            }
        }
        std::vector<std::vector<double>> hx, hy;
        for (double x : few.x) {
            oscillator(number - 1, 0, x, 0.5 * nu, R.data());
            hx.push_back(R);
        }
        for (double y : fy.x) {
            oscillator(number - 1, 0, y, 0.5 / nu, R.data());
            hy.push_back(R);
        }
        std::array<double, CHANNELS> largest{};
        for (int a = 0; a < number; a++)
            for (int b = 0; b < number; b++)
                for (int i = 0; i < CHANNELS; i++) {
                    double& sum = c[a * number + b][i];
                    for (int ix = 0; ix < nx; ix++)
                        for (int iy = 0; iy < ny; iy++)
                            sum += few.w[ix] * hx[ix][a] * fy.w[iy] * hy[iy][b] * F[ix * ny + iy][i];
                    sum *= factor * 0.5 * M_PI * sign(a + b);
                    largest[i] = std::max(largest[i], std::fabs(sum));
                }
        for (auto& f : c)
            for (int i = 0; i < CHANNELS; i++)
                if (std::fabs(f[i]) < 1e-13 * largest[i])
                    f[i] = 0.;
        hx.clear();
        hy.clear();
        for (double q : p) {
            oscillator(number - 1, 0, q, 2. / nu, R.data());
            hx.push_back(R);
        }
        for (double q : r) {
            oscillator(number - 1, 0, q, 2. * nu, R.data());
            hy.push_back(R);
        }
        for (size_t ip = 0; ip < p.size(); ip++)
            for (size_t ir = 0; ir < nr; ir++) {
                double sum[CHANNELS] = {};
                for (int a = 0; a < number; a++)
                    for (int b = 0; b < number; b++)
                        for (int i = 0; i < CHANNELS; i++)
                            sum[i] += hx[ip][a] * hy[ir][b] * c[a * number + b][i];
                mf[ip * nr + ir] = to_matrix_element(sum);
            }
    }
    if (!s.corr.central && !s.corr.tensor && !s.corr.spinisospin)
        return;
    const double t3 = omp_get_wtime();

    /*
     * --- Correlated terms: integral over the relative coordinate rho, with u = |rho-xi/2| <= v = |rho+xi/2| the distances in the two correlation functions
     * for cos = c > 0; c < 0 is the mirror image, u and v interchanged. For given rho the integral over c does not depend on the radial quantum number of
     * the coefficients. It is done in the variable u, 2u du = -rho xi dc, in which the odd powers of a correlation function are smooth; the result
     * has a kink at rho = xi/2 (u = 0 inside the range), where the integral over rho is split.
     */
    const double root = std::sqrt(nu), pmax = *std::max_element(p.begin(), p.end()), rmax = *std::max_element(r.begin(), r.end());
    const double xmax = refine * (12. + 0.35 * degree) / root, ymax = refine * (12. + 0.35 * degree) * root, umax = 0.5 * (11. + refine);
    const Nodes x = gauss_legendre((int)(refine * (30. + 0.6 * xmax * (pmax + 5.))), 0., xmax);
    const Nodes y = gauss_legendre((int)(refine * (20. + 0.6 * ymax * (rmax + 0.6 * xmax * M_SQRT1_2))), 0., ymax);
    const Nodes v = gauss_legendre((int)(refine * (20. + 0.7 * degree)), 0., 1.);
    const int nx = x.x.size(), ny = y.x.size(), nv = v.x.size();
    const bool hard = s.central == options::Central::HardCore;
    const auto central = [&](double q) { return !s.corr.central ? 0. : hard ? min_central_fit_Hard(q)
                                                                            : min_central_fit_VMC(q); };
    const auto tensor = [&](double q) { return s.corr.tensor && q > 0. ? tensor_fit(q) / (q * q) : 0.; };
    const auto spin = [&](double q) { return s.corr.spinisospin ? spinisospin_fit(q) : 0.; };

    /*
     * The c.m. functions after the Fourier integral over y, as functions of r and rho: int y^2 j0(ry) j_l(y rho/sqrt2) chi_nl(y/sqrt2) dy. They are smooth in rho
     * (the Gaussian of the c.m. motion), so they are tabulated once and used with a local interpolation of 12 points. rho < 0 continues them near 0.
     */
    const std::vector<Index> all = indices(0, centre_degree); // c.m. indices for all m together
    std::map<std::pair<int, int>, int> place;
    for (size_t k = 0; k < all.size(); k++)
        place[{all[k].l, all[k].n}] = k;
    const int ncm = all.size();
    const double h = 0.12 / (refine * root);
    const int nrho = (int)((umax + 0.5 * xmax * M_SQRT1_2) / h) + 2 * LOCAL; // grid point g is at (g-LOCAL/2) h
    std::vector<double> table((size_t)ncm * nrho * nr);                      // [k][rho][r]
#pragma omp parallel
    {
        std::vector<std::vector<double>> j;
        std::vector<double> R(centre_degree / 2 + 1), values(ncm * ny), j0(ny * nr);
        for (int iy = 0; iy < ny; iy++) {
            for (int l = 0; l <= centre_degree; l++) {
                oscillator((centre_degree - l) / 2, l, y.x[iy] * M_SQRT1_2, 0.5 / nu, R.data());
                for (int n = 0; 2 * n + l <= centre_degree; n++)
                    values[place[{l, n}] * ny + iy] = 4. * M_PI * sign(l + n) * std::sqrt(0.5 * M_PI) * y.w[iy] * y.x[iy] * y.x[iy] * R[n];
            }
            for (size_t ir = 0; ir < nr; ir++)
                j0[iy * nr + ir] = sph_bessel_jl(0, r[ir] * y.x[iy]);
        }
#pragma omp for schedule(static)
        for (int g = LOCAL / 2; g < nrho; g++) {
            bessel_table(centre_degree, (g - LOCAL / 2) * h * M_SQRT1_2, y.x, j);
            for (int k = 0; k < ncm; k++) {
                double* out = &table[((size_t)k * nrho + g) * nr];
                for (int iy = 0; iy < ny; iy++) {
                    const double value = values[k * ny + iy] * j[all[k].l][iy], *in = &j0[iy * nr];
#pragma omp simd
                    for (size_t ir = 0; ir < nr; ir++)
                        out[ir] += value * in[ir];
                }
            }
        }
    }
    for (int k = 0; k < ncm; k++)
        for (int g = 0; g < LOCAL / 2; g++)
            for (size_t ir = 0; ir < nr; ir++)
                table[((size_t)k * nrho + g) * nr + ir] = sign(all[k].l) * table[((size_t)k * nrho + LOCAL - g) * nr + ir];

    std::vector<std::vector<double>> H(nx, std::vector<double>(nr * COLUMNS, 0.)); // functions of x and r
#pragma omp parallel
    {
        const int top = std::max(relative_degree, centre_degree), nchi = relative_degree / 2 + 1, nq = relative_degree + 1, nb = centre_degree + 1;
        std::vector<double> q, D((size_t)ncm * nrho * COLUMNS), S(2 * SLOTS[0] * CHANNELS), A, chi, all_m;
        std::vector<double> product[2], W[2]; // for even and odd q+b: [angle][integral]; [rho][angle][integral]
        std::vector<std::vector<double>> theta(mmax + 1); // [m][rho][l-m][angle]
        std::vector<double*> theta_at(mmax + 1);
        std::vector<double> cosines(nv);
        std::vector<std::vector<int>> same_b(nb); // c.m. indices with the same angular momentum
        for (auto& w : product)
            w.resize(ANGULAR * nv);
        std::vector<int> positions;
        // the angular integrals for one m and b: A[rho][q][integral]
        const auto angular_integrals = [&](int m, int b, int np) {
            static const int TOGETHER = 4;
            A.assign((size_t)np * nq * ANGULAR, 0.);
            const int last = std::min(nq - 1, degree - b);
            for (int i = 0; i < np; i++) {
                const double *functions = &theta[m][(size_t)i * (top + 1 - m) * nv], *t = functions + (b - m) * nv;
                for (int parity = 0; parity < 2; parity++) {
                    const double* w = &W[parity][(size_t)i * nv * ANGULAR];
                    for (int j = 0; j < nv; j++)
                        for (int h = 0; h < ANGULAR / CHANNELS; h++)
                            four(&product[parity][j * ANGULAR])[h] = (m ? 2. : 1.) * t[j] * four(w + j * ANGULAR)[h];
                    const double *y[TOGETHER], *in = product[parity].data();
                    double* out[TOGETHER];
                    int waiting = 0;
                    for (int l = m + ((m + b + parity) & 1); l <= last; l += 2) {
                        y[waiting] = functions + (l - m) * nv;
                        out[waiting] = &A[((size_t)i * nq + l) * ANGULAR];
                        if (++waiting == TOGETHER) {
                            angular_sum<TOGETHER>(nv, y, in, out);
                            waiting = 0;
                        }
                    }
                    for (int j = 0; j < waiting; j++)
                        angular_sum<1>(nv, y + j, in, out + j);
                }
            }
        };
        struct Point {
            double rho;
            int first;                         // grid points of the interpolation
            std::array<double, LOCAL> weights; // and their weights
        };
#pragma omp for schedule(dynamic, 1)
        for (int ix = 0; ix < nx; ix++) {
            const double xi = x.x[ix] * M_SQRT1_2;
            const double part = std::min(0.5 * xi / umax, 1.);
            Nodes rho = gauss_legendre((int)(refine * (10 + 24 * part)), 0.5 * xi - part * umax, 0.5 * xi);
            const Nodes rest = gauss_legendre((int)(refine * 34), 0.5 * xi, 0.5 * xi + umax);
            rho.x.insert(rho.x.end(), rest.x.begin(), rest.x.end());
            rho.w.insert(rho.w.end(), rest.w.begin(), rest.w.end());
            const int np = rho.x.size();
            std::vector<Point> points;
            chi.resize(np * nq * nchi);                 // times the weight of rho
            for (auto& w : W)
                w.assign(np * nv * ANGULAR, 0.);
            for (int m = 0; m <= mmax; m++)
                theta[m].assign((size_t)np * (top + 1 - m) * nv, 0.);
            for (int i = 0; i < np; i++) {
                const double at = rho.x[i], low = std::fabs(at - 0.5 * xi), high = std::min(std::sqrt(at * at + 0.25 * xi * xi), umax);
                Point point = {at, (int)(at / h) + 1, {}};
                for (int j = 0; j < LOCAL; j++) {
                    point.weights[j] = 1.;
                    for (int k = 0; k < LOCAL; k++)
                        if (k != j)
                            point.weights[j] *= (at / h - (point.first + k - LOCAL / 2)) / (j - k);
                }
                points.push_back(point);
                double* radial = &chi[i * nq * nchi];
                for (int l = 0; l < nq; l++)
                    oscillator((relative_degree - l) / 2, l, at, 2. * nu, &radial[l * nchi]);
                for (int j = 0; j < nq * nchi; j++)
                    radial[j] *= rho.w[i] * at * at;
                if (high <= low)
                    continue;
                for (int j = 0; j < nv; j++) {
                    const double u = low + (high - low) * v.x[j], d = std::sqrt(2. * at * at + 0.5 * xi * xi - u * u);
                    const double c = std::max(0., 1. - (high - low) * v.x[j] * (u + low) / (at * xi));
                    const double weight = 2. * M_PI * v.w[j] * 2. * u * (high - low) / (at * xi);
                    const double f[3] = {central(u), tensor(u), spin(u)}, g[3] = {central(d), tensor(d), spin(d)};
                    for (int parity = 0; parity < 2; parity++) {
                        const double mirror = parity ? -weight : weight;
                        double* out = &W[parity][(i * nv + j) * ANGULAR];
                        out[0] = (weight + mirror) * (f[0] + g[0] + f[0] * g[0]);
                        out[1] = weight * f[1] + mirror * g[1];
                        out[2] = (weight + mirror) * f[1] * g[1];
                        out[3] = weight * f[2] + mirror * g[2];
                        out[4] = (weight + mirror) * f[2] * g[2];
                        out[5] = weight * f[0] * g[1] + mirror * f[1] * g[0];
                        out[6] = weight * f[0] * g[2] + mirror * f[2] * g[0];
                        out[7] = weight * f[1] * g[2] + mirror * f[2] * g[1];
                        for (int e = 0; e < ANGULAR; e++) // products with denormal numbers take a hundred times longer
                            if (std::fabs(out[e]) < NEGLIGIBLE)
                                out[e] = 0.;
                    }
                    cosines[j] = c;
                }
                for (int m = 0; m <= mmax; m++)
                    theta_at[m] = &theta[m][(size_t)i * (top + 1 - m) * nv];
                harmonics(top, cosines, theta_at);
            }
            std::fill(D.begin(), D.end(), 0.);
            all_m.assign((size_t)ncm * np * COLUMNS, 0.); // [c.m. index without m][rho]
            const Interpolation::Weights weights = nested.weights(x.x[ix]);
            for (int m = 0; m <= mmax; m++) {
                const std::vector<Index>& list = lists[m];
                positions.assign(nq * nchi, 0); // [l][n]: place in the list of the relative indices with the same parity
                for (int odd = 0; odd < 2; odd++)
                    for (int t = 0; t < count(m, relative_degree, odd); t++)
                        positions[relative[m][odd][t].l * nchi + relative[m][odd][t].n] = t;
                for (auto& k : same_b)
                    k.clear();
                for (size_t k = 0; k < Q[m][0][0].lengths.size(); k++)
                    same_b[list[k].l].push_back(k);
                for (int b = m; b < nb; b++) { // everything with one b together, so that the tables stay in the cache
                    if (same_b[b].empty())
                        continue;
                    angular_integrals(m, b, np);
                    for (int k : same_b[b]) {
                        for (int part = 0; part < 2; part++) {
                            if (Q[m][0][part].lengths[k] == 0)
                                continue;
                            const int width = SLOTS[part] * CHANNELS;
                            row_at(m, part, k, weights, width, q);
                            const int odd = (b + part) & 1, lowest = m + ((m + odd) & 1);
                            int lmaximum = std::min(relative_degree, degree - list[k].degree());
                            lmaximum -= (lmaximum + odd) & 1;
                            const double *in = q.data(), mirror = part ? -1. : 1.;
                            double* out = &all_m[(size_t)place.at({b, list[k].n}) * np * COLUMNS];
                            const auto add_columns = [&](int ip, int l, const Four* sum) {
                                const double* a = &A[((size_t)ip * nq + l) * ANGULAR];
                                Four* column = four(out + (size_t)ip * COLUMNS);
                                const Four* mixed = part ? sum : sum + 3; // types (0,1), (0,2), (1,2)
                                if (!part) {
                                    column[0] += a[0] * sum[0];
                                    column[1] += a[2] * sum[1];
                                    column[2] += a[4] * sum[2];
                                }
                                column[1] += mirror * a[1] * mixed[0];
                                column[2] += mirror * a[3] * mixed[1];
                                column[3] += a[5] * mixed[0];
                                column[4] += a[6] * mixed[1];
                                column[5] += a[7] * mixed[2];
                            };
                            const size_t stride = nq * nchi;
                            Four* sum = four(S.data());
                            for (int l = lowest; l <= lmaximum; l += 2) {
                                const int number = (lmaximum - l) / 2 + 1; // values of n
                                const int* where = &positions[l * nchi];
                                const double* value = &chi[l * nchi];
                                int ip = 0;
                                if (part) {
                                    for (; ip + 4 <= np; ip += 4) {
                                        radial_sum<SLOTS[1], 4>(number, value + ip * stride, stride, in, where, sum);
                                        for (int i = 0; i < 4; i++)
                                            add_columns(ip + i, l, sum + i * SLOTS[1]);
                                    }
                                    for (; ip < np; ip++) {
                                        radial_sum<SLOTS[1], 1>(number, value + ip * stride, stride, in, where, sum);
                                        add_columns(ip, l, sum);
                                    }
                                } else {
                                    for (; ip + 2 <= np; ip += 2) {
                                        radial_sum<SLOTS[0], 2>(number, value + ip * stride, stride, in, where, sum);
                                        add_columns(ip, l, sum);
                                        add_columns(ip + 1, l, sum + SLOTS[0]);
                                    }
                                    for (; ip < np; ip++) {
                                        radial_sum<SLOTS[0], 1>(number, value + ip * stride, stride, in, where, sum);
                                        add_columns(ip, l, sum);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            for (int k = 0; k < ncm; k++)
                for (int ip = 0; ip < np; ip++) {
                    const double* in = &all_m[((size_t)k * np + ip) * COLUMNS];
                    double* grid = &D[((size_t)k * nrho + points[ip].first) * COLUMNS];
                    for (int i = 0; i < LOCAL; i++, grid += COLUMNS)
#pragma omp simd
                        for (int e = 0; e < COLUMNS; e++)
                            grid[e] += points[ip].weights[i] * in[e];
                }
            for (int k = 0; k < ncm; k++)
                for (int g = 0; g < nrho; g++) {
                    const double *in = &D[((size_t)k * nrho + g) * COLUMNS], *t = &table[((size_t)k * nrho + g) * nr];
                    if (std::all_of(in, in + COLUMNS, [](double value) { return value == 0.; }))
                        continue;
                    for (size_t ir = 0; ir < nr; ir++)
#pragma omp simd
                        for (int e = 0; e < COLUMNS; e++)
                            H[ix][ir * COLUMNS + e] += t[ir] * in[e];
                }
        }
    }
    const double t4 = omp_get_wtime();

    // --- Fourier integral over x
#pragma omp parallel for schedule(static)
    for (size_t ip = 0; ip < p.size(); ip++) {
        std::vector<double> sum(nr * COLUMNS, 0.);
        for (int ix = 0; ix < nx; ix++) {
            const double w = factor * x.w[ix] * x.x[ix] * x.x[ix] * sph_bessel_jl(0, p[ip] * x.x[ix]);
            for (size_t e = 0; e < sum.size(); e++)
                sum[e] += w * H[ix][e];
        }
        for (size_t ir = 0; ir < nr; ir++)
            for (int term = 0; term < TERMS; term++)
                corr[ip * nr + ir][term] = to_matrix_element(&sum[(ir * TERMS + term) * CHANNELS]);
    }
    logger::debug() << "[WignerDensity] nodes " << nfew << " / " << nx << " (x) " << ny << " (y) " << (int)(refine * 44) * nv << " (rho), coefficients " << t2 - t1 << " s, mean field " << t3 - t2
                    << " s, correlated terms " << t4 - t3 << " s, transforms " << omp_get_wtime() - t4 << " s" << std::endl;
}

} // namespace lca
