#include "wigner_density.h"
#include "correlation_functions.h"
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
const int LOCAL = 12; // points of the interpolation in rho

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

/**
 * @brief Radial oscillator functions R_nl(r) for n = 0 ... nmax, positive at small r, normalised with r^2 dr.
 * @param nmax largest n
 * @param l orbital angular momentum
 * @param r radius (or momentum)
 * @param nu oscillator parameter, exp(-nu r^2/2)
 * @param[out] out the values
 */
void oscillator(int nmax, int l, double r, double nu, double* out) {
    const double t = nu * r * r, a = l + 0.5;
    out[0] = std::sqrt(2. * std::pow(nu, l + 1.5) / std::tgamma(l + 1.5)) * std::pow(r, l) * std::exp(-0.5 * t);
    if (nmax > 0)
        out[1] = (1. + a - t) / std::sqrt(1. + a) * out[0];
    for (int n = 2; n <= nmax; n++)
        out[n] = ((2. * n - 1. + a - t) * out[n - 1] - std::sqrt((n - 1.) * (n - 1. + a)) * out[n - 2]) / std::sqrt(n * (n + a));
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
 * @brief Gauss rule for integrals over r^2 dr of products of two polynomials in r^2 with exp(-nu r^2/2) each, exact up to degree 2n-1 in r^2.
 *
 * The nodes are the zeros of R_n0; the weights contain exp(nu r^2), so that the rule is used with the functions including their Gaussians.
 */
Nodes oscillator_rule(int n, double nu) {
    Nodes rule;
    std::vector<double> R(n + 1);
    const auto value = [&](double r) { oscillator(n, 0, r, nu, R.data()); return R[n] * std::exp(0.5 * nu * r * r); };
    const double limit = std::sqrt((4. * n + 6.) / nu), step = limit / (40. * n);
    double before = value(0.);
    for (double r = step; (int)rule.x.size() < n && r < 2. * limit; r += step) {
        const double here = value(r);
        if ((before < 0.) != (here < 0.)) {
            double a = r - step, b = r;
            const bool negative = before < 0.;
            for (int i = 0; i < 60; i++) {
                const double middle = 0.5 * (a + b);
                ((value(middle) < 0.) == negative ? a : b) = middle;
            }
            rule.x.push_back(0.5 * (a + b));
            oscillator(n, 0, rule.x.back(), nu, R.data());
            double sum = 0.;
            for (int k = 0; k < n; k++)
                sum += R[k] * R[k];
            rule.w.push_back(1. / sum);
        }
        before = here;
    }
    return rule;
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

/// Strengths with one c.m. pair, for the classes of the relative pair
struct Strength {
    int centre;
    std::array<double, 4 * CHANNELS> s;
};

/// All links with the same relative functions of bra and ket and the same rank
struct Entry {
    int a, b, rank;
    std::vector<int> classes;
    std::vector<Strength> strengths;
};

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
        theta.resize(harmonic(degree + 1, 0) * angle.x.size());
        std::vector<double> Y(harmonic(degree + 1, 0));
        for (size_t j = 0; j < angle.x.size(); j++) {
            harmonics(degree, angle.x[j], Y.data());
            for (size_t h = 0; h < Y.size(); h++)
                theta[h * angle.x.size() + j] = Y[h] * angle.w[j];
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
        rows.assign((degree + 1) * nr, 0.);
        for (int i = 0; i < nr; i++) {
            const double *x = &f[i * nc], *y = &g[i * nc], *z = &B[i * nc];
            for (int j = 0; j < nc; j++)
                partial[j] = x[j] * y[j] * z[j];
            for (int l = m; l <= degree; l++) {
                const double* t = &theta[harmonic(l, m) * nc];
                double sum = 0.;
#pragma omp simd reduction(+ : sum)
                for (int j = 0; j < nc; j++)
                    sum += partial[j] * t[j];
                rows[l * nr + i] = sum;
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
    int lmax;
    Nodes radial, angle;
    size_t points;
    std::vector<std::vector<double>> chi; ///< chi_nl at the radial nodes with weight and the factor 2 pi of the azimuth
    std::vector<double> theta;            ///< Theta_lm at the angular nodes with weight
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
        const std::vector<int> classes[2][2] = {{{0, 2, 6, 8}, {1, 7}}, {{3, 5}, {4}}};
        std::map<std::array<int, 3>, std::map<int, std::array<double, 4 * CHANNELS>>> sums;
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
                        auto& sum = sums[{{wa.function, wb.function, K}}].insert({centre, {}}).first->second;
                        for (int c = 0; c < CHANNELS; c++)
                            sum[column * CHANNELS + c] += wa.factor * wb.factor * v[c];
                        relative_degree = std::max(relative_degree, fa.degree() + fb.degree());
                        const int cm = 2 * (a.N + b.N) + a.L + b.L;
                        centre_degree = std::max(centre_degree, cm);
                        degree = std::max(degree, fa.degree() + fb.degree() + cm);
                        lmax = std::max({lmax, fa.lp, fb.lp, a.L, b.L});
                    }
                }
            }
        }
        for (auto& sum : sums) {
            Entry e = {sum.first[0], sum.first[1], sum.first[2], classes[functions[sum.first[0]].tensor][functions[sum.first[1]].tensor], {}};
            for (const auto& c : sum.second)
                e.strengths.push_back({c.first, c.second});
            entries.push_back(std::move(e));
        }
    }
    if (entries.empty())
        return;
    int mmax = 0;
    size_t strengths = 0;
    for (const Entry& e : entries) {
        mmax = std::max(mmax, e.rank);
        strengths += e.strengths.size();
    }
    const double t1 = omp_get_wtime();
    logger::debug() << "[WignerDensity] " << functions.size() << " functions, " << entries.size() << " relative pairs, " << centres.size() << " c.m. pairs, " << strengths
                    << " strengths, degree " << degree << " = " << relative_degree << " + " << centre_degree << ", m <= " << mmax << ", strengths " << t1 - start << " s" << std::endl;

    /*
     * --- Coefficients Q of chi_tq(rho) Theta_qm (relative) chi_kb(R) Theta_bm (c.m.). As functions of x they are x^(0 or 1) times a polynomial in x^2
     * times exp(-nu x^2/4), so they are needed at degree/2+2 nodes only.
     */
    const Nodes few = oscillator_rule(degree / 2 + 2, 0.5 * nu);
    const int nfew = few.x.size();
    std::vector<std::vector<Index>> lists(mmax + 1);
    std::vector<std::vector<int>> rows(mmax + 1);    // first coefficient of every c.m. index in Q
    std::vector<std::vector<int>> lengths(mmax + 1); // number of relative coefficients of every c.m. index
    std::vector<std::vector<std::vector<double>>> Q(mmax + 1, std::vector<std::vector<double>>(nfew));
    for (int m = 0; m <= mmax; m++) {
        lists[m] = indices(m, std::max(relative_degree, centre_degree));
        rows[m].push_back(0);
        for (int k = 0; k < count(m, centre_degree); k++) {
            lengths[m].push_back(count(m, std::min(relative_degree, degree - lists[m][k].degree())));
            rows[m].push_back(rows[m].back() + lengths[m].back());
        }
        for (auto& q : Q[m])
            q.assign((size_t)rows[m].back() * WIDTH, 0.);
    }
    const Shifted grid_rel(relative_degree, lmax, nu), grid_cm(centre_degree, lmax, nu);
#pragma omp parallel for schedule(dynamic, 1)
    for (int ix = 0; ix < nfew; ix++) {
        const double xi = few.x[ix] * M_SQRT1_2;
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
        std::vector<double> G, coefficients;
        for (int m = 0; m <= mmax; m++) {
            const std::vector<Index>& list = lists[m];
            const int ncm = lengths[m].size();
            // c.m. pairs
            std::map<std::pair<int, int>, std::vector<double>> centre_coefficients;
            const auto centre = [&](int c, int K) -> const std::vector<double>& {
                std::vector<double>& e = centre_coefficients[{c, K}];
                if (e.empty()) {
                    const auto& q = centres[c];
                    e.assign(std::max(1, count(m, 2 * (q[0] + q[2]) + q[1] + q[3])), 0.);
                    grid_cm.project(centre_functions[{{q[0], q[1]}}].first, centre_functions[{{q[2], q[3]}}].second, grid_cm.coupled(vc, q[1], q[3], K, m), m, list, count(m, 2 * (q[0] + q[2]) + q[1] + q[3]), e.data());
                }
                return e;
            };
            for (const Entry& e : entries) {
                const Function &fa = functions[e.a], &fb = functions[e.b];
                if (e.rank < m || (m == 0 && ((fa.lp + fb.lp + e.rank) & 1)))
                    continue;
                const int width = e.classes.size() * CHANNELS, relative = count(m, fa.degree() + fb.degree());
                if (relative == 0)
                    continue;
                G.assign((size_t)ncm * width, 0.);
                int used = 0;
                for (const Strength& strength : e.strengths) {
                    const auto& q = centres[strength.centre];
                    const int number = count(m, 2 * (q[0] + q[2]) + q[1] + q[3]);
                    if (number == 0)
                        continue;
                    const std::vector<double>& c = centre(strength.centre, e.rank);
                    used = std::max(used, number);
                    for (int k = 0; k < number; k++)
#pragma omp simd
                        for (int i = 0; i < width; i++)
                            G[k * width + i] += c[k] * strength.s[i];
                }
                if (used == 0)
                    continue;
                coefficients.resize(relative);
                grid_rel.project(fminus[e.a], fplus[e.b], grid_rel.coupled(vr, fa.lp, fb.lp, e.rank, m), m, list, relative, coefficients.data());
                for (int k = 0; k < used; k++) {
                    double* q = &Q[m][ix][(size_t)rows[m][k] * WIDTH];
                    const int number = std::min(relative, lengths[m][k]);
                    for (size_t c = 0; c < e.classes.size(); c++) {
                        const double* g = &G[k * width + c * CHANNELS];
                        double* out = q + e.classes[c] * CHANNELS;
                        for (int t = 0; t < number; t++)
                            for (int i = 0; i < CHANNELS; i++)
                                out[t * WIDTH + i] += coefficients[t] * g[i];
                    }
                }
            }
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
        std::vector<std::array<double, CHANNELS>> F(nfew * ny), c(number * number);
        for (auto& f : F)
            f.fill(0.);
        for (auto& f : c)
            f.fill(0.);
        for (int iy = 0; iy < ny; iy++) {
            std::vector<std::vector<double>> chi(degree + 1, std::vector<double>(number + 1));
            for (int l = 0; l <= degree; l++)
                oscillator(number, l, fy.x[iy] * M_SQRT1_2, 0.5 / nu, chi[l].data());
            for (int m = 0; m <= mmax; m++) {
                for (size_t k = 0; k < lengths[m].size(); k++) {
                    const Index cm = lists[m][k];
                    for (int t = 0; t < lengths[m][k]; t++) {
                        const Index rel = lists[m][t];
                        if (rel.l != cm.l)
                            continue;
                        const double weight = (m ? 2. : 1.) * 2. * M_PI * M_PI * sign(cm.l + rel.n + cm.n) * chi[rel.l][rel.n] * chi[cm.l][cm.n];
                        for (int ix = 0; ix < nfew; ix++)
                            for (int i = 0; i < CHANNELS; i++)
                                F[ix * ny + iy][i] += weight * Q[m][ix][(size_t)(rows[m][k] + t) * WIDTH + i];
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
                    for (int ix = 0; ix < nfew; ix++)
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
     * --- Correlated terms. Coordinates of the relative integral: u = the distance in a correlation function (|rho-xi/2|, for f on the side of the
     * ket the mirror image), v = the other distance; rho^2 d rho dcos = u v du dv/xi, |u-xi| < v < u+xi.
     */
    const double root = std::sqrt(nu), pmax = *std::max_element(p.begin(), p.end()), rmax = *std::max_element(r.begin(), r.end());
    const double xmax = refine * (12. + 0.35 * degree) / root, ymax = refine * (12. + 0.35 * degree) * root, umax = 0.5 * (11. + refine);
    const Nodes x = gauss_legendre((int)(refine * (30. + 0.6 * xmax * (pmax + 5.))), 0., xmax);
    const Nodes y = gauss_legendre((int)(refine * (20. + 0.6 * ymax * (rmax + 0.6 * xmax * M_SQRT1_2))), 0., ymax);
    const Nodes v = gauss_legendre((int)(refine * (16. + 0.3 * degree)), -1., 1.);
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

    std::vector<std::vector<double>> interpolate[2]; // Q(x) = sum over the nodes, for even and odd powers of x
    for (int odd = 0; odd < 2; odd++) {
        std::vector<double> R(nfew);
        std::vector<std::vector<double>> h;
        for (double q : few.x) {
            oscillator(nfew - 1 - odd, odd, q, 0.5 * nu, R.data());
            h.push_back(R);
        }
        for (double q : x.x) {
            oscillator(nfew - 1 - odd, odd, q, 0.5 * nu, R.data());
            std::vector<double> row(nfew, 0.);
            for (int i = 0; i < nfew; i++)
                for (int n = 0; n < nfew - odd; n++)
                    row[i] += few.w[i] * h[i][n] * R[n];
            interpolate[odd].push_back(row);
        }
    }

    std::vector<std::vector<double>> H(nx, std::vector<double>(nr * COLUMNS, 0.)); // functions of x and r
#pragma omp parallel
    {
        const int top = std::max(relative_degree, centre_degree), nchi = relative_degree / 2 + 1;
        std::vector<double> q, a, Y(harmonic(top + 1, 0)), chi((relative_degree + 1) * nchi), D((size_t)ncm * nrho * COLUMNS);
#pragma omp for schedule(dynamic, 1)
        for (int ix = 0; ix < nx; ix++) {
            const double xi = x.x[ix] * M_SQRT1_2;
            struct Point {
                double rho, f[3], g[3];
                int first;                         // grid points of the interpolation
                std::array<double, LOCAL> weights; // and their weights
                std::vector<double> Y;             // harmonics
            };
            // the integral over v has a kink at u = xi because of the odd powers of the correlation functions: a rule on either side
            const double part = std::min(xi / umax, 1.);
            Nodes u = gauss_legendre((int)(refine * (12 + 32 * part)), 0., part * umax);
            if (part < 1.) {
                const Nodes rest = gauss_legendre((int)(refine * (12 + 32 * (1. - part))), part * umax, umax);
                u.x.insert(u.x.end(), rest.x.begin(), rest.x.end());
                u.w.insert(u.w.end(), rest.w.begin(), rest.w.end());
            }
            std::vector<Point> points;
            std::vector<std::vector<double>> functions_at(mmax + 1); // weight times chi_tq(rho) Theta_qm of all points
            for (size_t iu = 0; iu < u.x.size(); iu++) {
                const double low = std::fabs(u.x[iu] - xi), high = u.x[iu] + xi, f[3] = {central(u.x[iu]), tensor(u.x[iu]), spin(u.x[iu])};
                for (int iv = 0; iv < nv; iv++) {
                    const double d = 0.5 * (low + high) + 0.5 * (high - low) * v.x[iv];
                    const double rho = std::sqrt(std::max(0.5 * (u.x[iu] * u.x[iu] + d * d) - 0.25 * xi * xi, 0.));
                    const double weight = 2. * M_PI * u.w[iu] * 0.5 * (high - low) * v.w[iv] * u.x[iu] * d / xi;
                    const double c = rho > 0. ? std::max(-1., std::min(1., (d * d - u.x[iu] * u.x[iu]) / (2. * xi * rho))) : 0.;
                    harmonics(top, c, Y.data());
                    for (int l = 0; l <= relative_degree; l++)
                        oscillator((relative_degree - l) / 2, l, rho, 2. * nu, &chi[l * nchi]);
                    for (int m = 0; m <= mmax; m++)
                        for (int t = 0; t < count(m, relative_degree); t++)
                            functions_at[m].push_back(weight * (m ? 2. : 1.) * chi[lists[m][t].l * nchi + lists[m][t].n] * Y[harmonic(lists[m][t].l, m)]);
                    Point point = {rho, {f[0], f[1], f[2]}, {central(d), tensor(d), spin(d)}, (int)(rho / h) + 1, {}, Y};
                    for (int i = 0; i < LOCAL; i++) {
                        point.weights[i] = 1.;
                        for (int k = 0; k < LOCAL; k++)
                            if (k != i)
                                point.weights[i] *= (rho / h - (point.first + k - LOCAL / 2)) / (i - k);
                    }
                    points.push_back(point);
                }
            }
            std::fill(D.begin(), D.end(), 0.);
            for (int m = 0; m <= mmax; m++) {
                const std::vector<Index>& list = lists[m];
                q.assign(Q[m][0].size(), 0.);
                for (int i = 0; i < nfew; i++)
                    for (size_t k = 0; k < lengths[m].size(); k++)
                        for (int t = 0; t < lengths[m][k]; t++) {
                            const double c = interpolate[(list[k].l + list[t].l) & 1][ix][i];
                            const double* in = &Q[m][i][(size_t)(rows[m][k] + t) * WIDTH];
                            double* out = &q[(size_t)(rows[m][k] + t) * WIDTH];
#pragma omp simd
                            for (int e = 0; e < WIDTH; e++)
                                out[e] += c * in[e];
                        }
                const int number = count(m, relative_degree);
                for (size_t k = 0; k < lengths[m].size(); k++) {
                    double* rho_grid = &D[(size_t)place.at({list[k].l, list[k].n}) * nrho * COLUMNS];
                    for (size_t ip = 0; ip < points.size(); ip++) {
                        const Point& point = points[ip];
                        double sum[2][WIDTH] = {}; // even and odd q+b
                        const double *in = &q[(size_t)rows[m][k] * WIDTH], *at = &functions_at[m][ip * number];
                        for (int t = 0; t < lengths[m][k]; t++, in += WIDTH) {
                            double* out = sum[(list[t].l + list[k].l) & 1];
#pragma omp simd
                            for (int e = 0; e < WIDTH; e++)
                                out[e] += at[t] * in[e];
                        }
                        const double Yb = point.Y[harmonic(list[k].l, m)], *f = point.f, *g = point.g;
                        double out[COLUMNS];
                        for (int i = 0; i < CHANNELS; i++) {
                            const auto direct = [&](int bra, int ket) { return sum[0][(bra * TYPES + ket) * CHANNELS + i] + sum[1][(bra * TYPES + ket) * CHANNELS + i]; };
                            const auto mirror = [&](int bra, int ket) { return sum[0][(bra * TYPES + ket) * CHANNELS + i] - sum[1][(bra * TYPES + ket) * CHANNELS + i]; };
                            out[i] = Yb * f[0] * (direct(0, 0) * (1. + g[0]) + mirror(0, 0));
                            out[CHANNELS + i] = Yb * f[1] * (direct(1, 0) + direct(1, 1) * g[1] + mirror(0, 1));
                            out[2 * CHANNELS + i] = Yb * f[2] * (direct(2, 0) + direct(2, 2) * g[2] + mirror(0, 2));
                            out[3 * CHANNELS + i] = Yb * (f[0] * g[1] * direct(0, 1) + f[1] * g[0] * direct(1, 0));
                            out[4 * CHANNELS + i] = Yb * (f[0] * g[2] * direct(0, 2) + f[2] * g[0] * direct(2, 0));
                            out[5 * CHANNELS + i] = Yb * (f[1] * g[2] * direct(1, 2) + f[2] * g[1] * direct(2, 1));
                        }
                        double* grid = rho_grid + (size_t)point.first * COLUMNS;
                        for (int i = 0; i < LOCAL; i++, grid += COLUMNS)
#pragma omp simd
                            for (int e = 0; e < COLUMNS; e++)
                                grid[e] += point.weights[i] * out[e];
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
