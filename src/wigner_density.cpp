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
#include <omp.h>

namespace lca {

namespace {

const int CHANNELS = 4;               // pp, nn, np_p, np_n
const int TYPES = 3;                  // operator on one side: 1 or central (the same strengths), tensor, spin-isospin
const int CLASSES = TYPES * TYPES;    // types of bra and ket
const int WIDTH = CLASSES * CHANNELS; // numbers per coefficient
const int TERMS = WignerDensity::TERMS;
const int COLUMNS = TERMS * CHANNELS;
const int LOCAL = 12;  // points of the interpolation in rho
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
    std::vector<int> classes;     ///< types of bra and ket with a strength
    std::vector<int> centres;     ///< c.m. pairs
    std::vector<double> strengths; ///< [c.m. pair][class][channel]
};

/**
 * The entries in terms of the oscillator functions with the angular momentum l' after the operator. The function r^2 R_nl(r) of a tensor operator is r^l'
 * times a polynomial in r^2 times the same Gaussian, i.e. a finite sum of functions R_n'l'(r), so all operators and all l with the same l' share a few
 * functions and the pairs of them are much fewer than the entries.
 * @param[in,out] functions old functions, replaced by the new ones
 * @param[in,out] entries sorted out by the new pairs of functions; a type without strength is left out
 * @param centres number of c.m. pairs
 * @param nu oscillator parameter
 */
void merge_functions(std::vector<Function>& functions, std::vector<Entry>& entries, size_t centres, double nu) {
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
    // groups of entries with the same angular momenta: they do not share new entries
    std::map<std::array<int, 3>, std::vector<int>> by_waves;
    for (size_t i = 0; i < entries.size(); i++)
        by_waves[{{functions[entries[i].a].lp, functions[entries[i].b].lp, entries[i].rank}}].push_back(i);
    std::vector<std::vector<int>> groups;
    for (auto& g : by_waves)
        groups.push_back(std::move(g.second));
    std::vector<std::vector<Entry>> out(groups.size());
#pragma omp parallel
    {
        std::vector<int> where(centres, -1);
#pragma omp for schedule(dynamic, 1)
        for (size_t g = 0; g < groups.size(); g++) {
            struct Source {
                int entry;
                double factor;
            };
            std::map<std::pair<int, int>, std::vector<Source>> targets;
            for (int i : groups[g])
                for (const Part& a : parts[entries[i].a])
                    for (const Part& b : parts[entries[i].b])
                        targets[{a.function, b.function}].push_back({i, a.factor * b.factor});
            std::vector<double> sum;
            for (const auto& target : targets) {
                Entry e;
                e.a = target.first.first;
                e.b = target.first.second;
                e.rank = entries[groups[g][0]].rank;
                e.degree = merged[e.a].degree() + merged[e.b].degree();
                std::array<bool, CLASSES> present{};
                sum.clear();
                for (const Source& source : target.second) {
                    const Entry& old = entries[source.entry];
                    const size_t width = old.classes.size() * CHANNELS;
                    for (int c : old.classes)
                        present[c] = true;
                    for (size_t j = 0; j < old.centres.size(); j++) {
                        int& index = where[old.centres[j]];
                        if (index < 0) {
                            index = e.centres.size();
                            e.centres.push_back(old.centres[j]);
                            sum.resize(sum.size() + WIDTH, 0.);
                        }
                        const double* in = &old.strengths[j * width];
                        for (size_t c = 0; c < old.classes.size(); c++)
                            for (int i = 0; i < CHANNELS; i++)
                                sum[(size_t)index * WIDTH + old.classes[c] * CHANNELS + i] += source.factor * in[c * CHANNELS + i];
                    }
                }
                for (int c = 0; c < CLASSES; c++)
                    if (present[c])
                        e.classes.push_back(c);
                e.strengths.reserve(e.centres.size() * e.classes.size() * CHANNELS);
                for (size_t j = 0; j < e.centres.size(); j++) {
                    where[e.centres[j]] = -1;
                    for (int c : e.classes)
                        e.strengths.insert(e.strengths.end(), &sum[j * WIDTH + c * CHANNELS], &sum[j * WIDTH + c * CHANNELS] + CHANNELS);
                }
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

/// Contribution of one relative pair to the coefficients of one c.m. index and one class
struct Factor {
    const double *coefficients, *strength; ///< of the relative index; 4 channels
};

/// out[t][channel] += sum over the factors of coefficients[t] strength[channel]; four of them in one pass over the memory
void add_products(const std::vector<Factor>& factors, int number, double* out) {
    size_t j = 0;
    for (; j + 4 <= factors.size(); j += 4) {
        const Factor* f = &factors[j];
        const Four a = *four(f[0].strength), b = *four(f[1].strength), c = *four(f[2].strength), d = *four(f[3].strength);
        for (int t = 0; t < number; t++)
            four(out)[t] += f[0].coefficients[t] * a + f[1].coefficients[t] * b + f[2].coefficients[t] * c + f[3].coefficients[t] * d;
    }
    for (; j < factors.size(); j++) {
        const Four a = *four(factors[j].strength);
        for (int t = 0; t < number; t++)
            four(out)[t] += factors[j].coefficients[t] * a;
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
    std::map<std::array<int, 4>, int> known_centre;
    std::vector<std::array<int, 4>> centres; // N L of bra and ket
    std::vector<Entry> entries;
    struct Wave {
        int function, type;
        double factor;
    };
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
    int degree = 0, relative_degree = 0, centre_degree = 0, lmax = 0;
    {
        // classes of a pair of functions: both plain, tensor on one side, on both sides
        static const std::vector<int> classes[2][2] = {{{0, 2, 6, 8}, {1, 7}}, {{3, 5}, {4}}};
        FlatKeyMap<int> known_entry, known_strength; // number of the entry of two functions and a rank; position of a c.m. pair in an entry
        std::map<std::array<int, 9>, double> known_product;
        for (const ProjectedLinks::Link& link : links.links()) {
            const State &a = states[link.a], &b = states[link.b];
            const double order = (link.a == link.b ? 1. : 2.) * selection.weight(a, b); // (a,b) and (b,a)
            if (order == 0.)
                continue;
            const int centre = position(known_centre, centres, {{a.N, a.L, b.N, b.L}});
            std::map<std::array<int, 3>, std::array<double, CHANNELS>> projected; // la', lb', K
            for (const Wave& wa : waves[link.a]) {
                for (const Wave& wb : waves[link.b]) {
                    const Function &fa = functions[wa.function], &fb = functions[wb.function];
                    const std::vector<int>& list = classes[fa.tensor][fb.tensor];
                    const int column = std::find(list.begin(), list.end(), wa.type * TYPES + wb.type) - list.begin();
                    for (int K = std::max(std::abs(fa.lp - fb.lp), std::abs(a.L - b.L)); K <= std::min({fa.lp + fb.lp, a.L + b.L, a.j + b.j}); K++) {
                        const auto found = projected.insert({{{fa.lp, fb.lp, K}}, {}});
                        std::array<double, CHANNELS>& v = found.first->second;
                        if (found.second) {
                            IsoMatrixElement strength;
                            for (size_t k = 0; k < link.s.size(); k++) {
                                const int J = link.Jmin + (int)k;
                                const auto product = known_product.insert({{{K, a.S, fa.lp, a.j, a.L, fb.lp, b.j, b.L, J}}, 0.});
                                if (product.second)
                                    product.first->second = scalar_product(K, a.S, fa.lp, a.j, a.L, fb.lp, b.j, b.L, J);
                                strength += link.s[k] * product.first->second;
                            }
                            const double parity = order * sign(a.L + b.L + K); // component -m of the c.m. tensor from component m
                            v = {{parity * strength.pp_res, parity * strength.nn_res, parity * strength.np_p_res, parity * strength.np_n_res}};
                        }
                        if (std::all_of(v.begin(), v.end(), [](double y) { return std::fabs(y) < 1e-14; }))
                            continue;
                        const unsigned long long pair = ((unsigned long long)wa.function * functions.size() + wb.function) * 256 + K;
                        const int* known = known_entry.find(pair);
                        const int number = known ? *known : known_entry.insert(pair, (int)entries.size());
                        if (!known)
                            entries.push_back({wa.function, wb.function, K, fa.degree() + fb.degree(), list, {}, {}});
                        Entry& entry = entries[number];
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
    }
    if (entries.empty())
        return;
    const size_t unmerged = entries.size();
    merge_functions(functions, entries, centres.size(), nu);
    std::stable_sort(entries.begin(), entries.end(), [](const Entry& a, const Entry& b) { return a.degree < b.degree; }); // the same degree: the same number of coefficients
    int mmax = 0;
    size_t strengths = 0;
    for (const Entry& e : entries) {
        mmax = std::max(mmax, e.rank);
        strengths += e.centres.size();
    }
    const double t1 = omp_get_wtime();
    logger::debug() << "[WignerDensity] " << functions.size() << " functions, " << entries.size() << " relative pairs (from " << unmerged << "), " << centres.size() << " c.m. pairs, " << strengths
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
    std::vector<std::vector<Index>> lists(mmax + 1);
    std::vector<std::vector<std::vector<int>>> all_rows(mmax + 1), all_lengths(mmax + 1); // [m][node]: first coefficient of every c.m. index in Q, number of relative ones
    std::vector<std::vector<std::vector<double>>> Q(mmax + 1, std::vector<std::vector<double>>(nfew));
    for (int m = 0; m <= mmax; m++) {
        lists[m] = indices(m, std::max(relative_degree, centre_degree));
        for (int i = 0; i < nfew; i++) {
            std::vector<int> row(1, 0), length;
            for (int k = 0; k < count(m, std::min(centre_degree, degree - 2 * i)); k++) {
                length.push_back(count(m, std::min(relative_degree, degree - 2 * i - lists[m][k].degree())));
                row.push_back(row.back() + length.back());
            }
            Q[m][i].assign((size_t)row.back() * WIDTH, 0.);
            all_rows[m].push_back(row);
            all_lengths[m].push_back(length);
        }
    }
    // Q at x from the values at the nodes, out in the order of the first node; types: numbers per coefficient that are wanted
    const auto coefficients_at = [&](int m, const Interpolation::Weights& weights, int types, std::vector<double>& out) {
        const std::vector<Index>& list = lists[m];
        out.assign((size_t)all_rows[m][0].back() * types, 0.);
        for (int i = 0; i < nfew; i++) {
            const std::vector<int>&row = all_rows[m][i], &length = all_lengths[m][i];
            for (size_t k = 0; k < length.size(); k++) {
                const double* in = Q[m][i].data() + (size_t)row[k] * WIDTH;
                double* to = out.data() + (size_t)all_rows[m][0][k] * types;
                for (int t = 0; t < length[k]; t++, in += WIDTH, to += types) {
                    const int power = degree - list[k].degree() - list[t].degree();
                    const double c = weights[power & 1][power / 2][i];
#pragma omp simd
                    for (int e = 0; e < types; e++)
                        to[e] += c * in[e];
                }
            }
        }
    };
    std::vector<int> centre_degrees;
    for (const auto& q : centres)
        centre_degrees.push_back(2 * (q[0] + q[2]) + q[1] + q[3]);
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
        const int CHUNK = 64; // relative pairs that are added together
        std::vector<double> G, coefficients, sum;
        std::vector<Factor> factors;
        for (int m = 0; m <= mmax; m++) {
            const std::vector<Index>& list = lists[m];
            const std::vector<int>&rows = all_rows[m][ix], &lengths = all_lengths[m][ix];
            const int ncm = lengths.size();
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
            struct Member {
                const Entry* entry;
                size_t first; // position in G, [class][k][channel]
                int used;     // number of c.m. indices
            };
            std::vector<Member> chunk;
            const auto flush = [&]() {
                if (chunk.empty())
                    return;
                const int relative = count(m, std::min(chunk.back().entry->degree, highest)); // the largest one
                coefficients.assign(chunk.size() * relative, 0.);
                for (size_t j = 0; j < chunk.size(); j++) {
                    const Entry& e = *chunk[j].entry;
                    const Function &fa = functions[e.a], &fb = functions[e.b];
                    grid_rel.project(fminus[e.a], fplus[e.b], grid_rel.coupled(vr, fa.lp, fb.lp, e.rank, m), m, list, count(m, std::min(e.degree, highest)), coefficients.data() + j * relative);
                }
                for (int k = 0; k < ncm; k++) {
                    const int number = std::min(relative, lengths[k]);
                    if (number == 0)
                        break;
                    for (int type = 0; type < CLASSES; type++) {
                        factors.clear();
                        for (size_t j = 0; j < chunk.size(); j++) {
                            const std::vector<int>& classes = chunk[j].entry->classes;
                            if (k < chunk[j].used)
                                for (size_t c = 0; c < classes.size(); c++)
                                    if (classes[c] == type)
                                        factors.push_back({&coefficients[j * relative], &G[chunk[j].first + (c * ncm + k) * CHANNELS]});
                        }
                        if (factors.empty())
                            continue;
                        sum.assign(number * CHANNELS, 0.);
                        add_products(factors, number, sum.data());
                        double* q = Q[m][ix].data() + (size_t)rows[k] * WIDTH + type * CHANNELS;
                        for (int t = 0; t < number; t++)
                            *four(q + t * WIDTH) += four(sum.data())[t];
                    }
                }
                chunk.clear();
                G.clear();
            };
            for (const Entry& e : entries) {
                if (e.rank < m || (m == 0 && ((functions[e.a].lp + functions[e.b].lp + e.rank) & 1)) || count(m, std::min(e.degree, highest)) == 0)
                    continue;
                const int types = e.classes.size(), width = types * CHANNELS;
                const size_t first = G.size();
                int used = 0;
                for (int c : e.centres)
                    used = std::max(used, std::min(ncm, count(m, centre_degrees[c])));
                if (used == 0)
                    continue;
                G.resize(first + (size_t)ncm * width, 0.);
                for (size_t j = 0; j < e.centres.size(); j += 4) {
                    const int four_or_less = std::min<size_t>(4, e.centres.size() - j);
                    const double *c[4], *strength = &e.strengths[j * width];
                    for (int i = 0; i < 4; i++)
                        c[i] = centre(e.centres[j + (i < four_or_less ? i : 0)], e.rank);
                    for (int type = 0; type < types; type++) {
                        Four x[4] = {};
                        for (int i = 0; i < four_or_less; i++)
                            x[i] = *four(strength + i * width + type * CHANNELS);
                        Four* out = four(&G[first + type * ncm * CHANNELS]);
                        for (int k = 0; k < used; k++)
                            out[k] += c[0][k] * x[0] + c[1][k] * x[1] + c[2][k] * x[2] + c[3][k] * x[3];
                    }
                }
                chunk.push_back({&e, first, used});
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
        std::vector<std::vector<std::vector<double>>> plain(mmax + 1, std::vector<std::vector<double>>(nx)); // Q without correlation functions at the nodes of the rule
        for (int m = 0; m <= mmax; m++)
            for (int ix = 0; ix < nx; ix++)
                coefficients_at(m, nested.weights(few.x[ix]), CHANNELS, plain[m][ix]);
        for (auto& f : F)
            f.fill(0.);
        for (auto& f : c)
            f.fill(0.);
        for (int iy = 0; iy < ny; iy++) {
            std::vector<std::vector<double>> chi(degree + 1, std::vector<double>(number + 1));
            for (int l = 0; l <= degree; l++)
                oscillator(number, l, fy.x[iy] * M_SQRT1_2, 0.5 / nu, chi[l].data());
            for (int m = 0; m <= mmax; m++) {
                for (size_t k = 0; k < all_lengths[m][0].size(); k++) {
                    const Index cm = lists[m][k];
                    for (int t = 0; t < all_lengths[m][0][k]; t++) {
                        const Index rel = lists[m][t];
                        if (rel.l != cm.l)
                            continue;
                        const double weight = (m ? 2. : 1.) * 2. * M_PI * M_PI * sign(cm.l + rel.n + cm.n) * chi[rel.l][rel.n] * chi[cm.l][cm.n];
                        for (int ix = 0; ix < nx; ix++)
                            for (int i = 0; i < CHANNELS; i++)
                                F[ix * ny + iy][i] += weight * plain[m][ix][(size_t)(all_rows[m][0][k] + t) * CHANNELS + i];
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
        std::vector<double> q, Y(harmonic(top + 1, 0)), D((size_t)ncm * nrho * COLUMNS), S(nq * WIDTH), A, chi;
        std::vector<double> product[2], W[2], theta; // for even and odd q+b: [angle][integral]; [rho][angle][integral]; [rho][l m][angle]
        for (auto& w : product)
            w.resize(ANGULAR * nv);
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
            theta.assign((size_t)np * nv * harmonic(top + 1, 0), 0.);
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
                    }
                    harmonics(top, c, Y.data());
                    for (size_t k = 0; k < Y.size(); k++)
                        theta[(i * Y.size() + k) * nv + j] = Y[k];
                }
            }
            std::fill(D.begin(), D.end(), 0.);
            const Interpolation::Weights weights = nested.weights(x.x[ix]);
            for (int m = 0; m <= mmax; m++) {
                const std::vector<Index>& list = lists[m];
                const std::vector<int>&rows = all_rows[m][0], &lengths = all_lengths[m][0];
                coefficients_at(m, weights, WIDTH, q);
                // the angular integrals
                A.assign((size_t)(nb - m) * np * nq * ANGULAR, 0.); // [b-m][rho][q][integral]
                for (int i = 0; i < np; i++) {
                    const double* harmonic_at = &theta[(size_t)i * Y.size() * nv];
                    for (int l = m; l < nq; l++) {
                        const double* t = &harmonic_at[harmonic(l, m) * nv];
                        for (int parity = 0; parity < 2; parity++)
                            for (int j = 0; j < nv; j++)
#pragma omp simd
                                for (int e = 0; e < ANGULAR; e++)
                                    product[parity][j * ANGULAR + e] = (m ? 2. : 1.) * t[j] * W[parity][(i * nv + j) * ANGULAR + e];
                        for (int b = m; b < nb && b + l <= degree; b++) {
                            const double* y = &harmonic_at[harmonic(b, m) * nv];
                            const Four* in = four(product[(l + b) & 1].data());
                            Four low = {}, high = {};
                            for (int j = 0; j < nv; j++) {
                                low += y[j] * in[2 * j];
                                high += y[j] * in[2 * j + 1];
                            }
                            Four* out = four(&A[(((size_t)(b - m) * np + i) * nq + l) * ANGULAR]);
                            out[0] = low;
                            out[1] = high;
                        }
                    }
                }
                std::vector<std::vector<int>> same(nq); // relative coefficients with the same angular momentum, n = 0, 1, ...
                for (int t = 0; t < count(m, relative_degree); t++)
                    same[list[t].l].push_back(t);
                for (size_t k = 0; k < lengths.size(); k++) {
                    if (lengths[k] == 0)
                        continue;
                    const int b = list[k].l, lmaximum = std::min(relative_degree, degree - list[k].degree());
                    double* rho_grid = &D[(size_t)place.at({b, list[k].n}) * nrho * COLUMNS];
                    for (int ip = 0; ip < np; ip++) {
                        const double *in = q.data() + (size_t)rows[k] * WIDTH, *radial = &chi[ip * nq * nchi];
                        std::fill(S.begin(), S.end(), 0.);
                        for (int l = m; l <= lmaximum; l++) {
                            const std::vector<int>& t = same[l];
                            const int number = (lmaximum - l) / 2 + 1; // values of n
                            const double* value = &radial[l * nchi];
                            Four* out = four(&S[l * WIDTH]);
                            int n = 0;
                            for (; n + 4 <= number; n += 4) {
                                const Four *a = four(in + t[n] * WIDTH), *b = four(in + t[n + 1] * WIDTH), *c = four(in + t[n + 2] * WIDTH), *d = four(in + t[n + 3] * WIDTH);
                                for (int e = 0; e < CLASSES; e++)
                                    out[e] += value[n] * a[e] + value[n + 1] * b[e] + value[n + 2] * c[e] + value[n + 3] * d[e];
                            }
                            for (; n < number; n++)
                                for (int e = 0; e < CLASSES; e++)
                                    out[e] += value[n] * four(in + t[n] * WIDTH)[e];
                        }
                        double out[COLUMNS] = {};
                        for (int l = m; l <= lmaximum; l++) {
                            const double *a = &A[(((size_t)(b - m) * np + ip) * nq + l) * ANGULAR], *sum = &S[l * WIDTH], mirror = sign(l + b);
                            const auto add = [&](int term, double value, int bra, int ket) {
                                const double* strength = &sum[(bra * TYPES + ket) * CHANNELS];
                                for (int i = 0; i < CHANNELS; i++)
                                    out[term * CHANNELS + i] += value * strength[i];
                            };
                            add(0, a[0], 0, 0);
                            add(1, a[1], 1, 0);
                            add(1, mirror * a[1], 0, 1);
                            add(1, a[2], 1, 1);
                            add(2, a[3], 2, 0);
                            add(2, mirror * a[3], 0, 2);
                            add(2, a[4], 2, 2);
                            add(3, a[5], 0, 1);
                            add(3, mirror * a[5], 1, 0);
                            add(4, a[6], 0, 2);
                            add(4, mirror * a[6], 2, 0);
                            add(5, a[7], 1, 2);
                            add(5, mirror * a[7], 2, 1);
                        }
                        double* grid = rho_grid + (size_t)points[ip].first * COLUMNS;
                        for (int i = 0; i < LOCAL; i++, grid += COLUMNS)
#pragma omp simd
                            for (int e = 0; e < COLUMNS; e++)
                                grid[e] += points[ip].weights[i] * out[e];
                    }
                }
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
