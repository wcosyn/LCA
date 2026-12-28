#include "wigner_density.h"
#include "flat_key_map.h"
#include "lca_error.h"
#include "log.h"
#include "pair_waves.h"
#include "shifted_products.h"
#include "sphbessel.h"
#include "wigner_at_rest.h"
#include "tensor_me.h"

#include <gsl/gsl_sf_coupling.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <omp.h>

namespace lca {

using namespace shifted;

namespace {

const int TERMS = WignerDensity::TERMS;
const int COLUMNS = TERMS * CHANNELS;
const int LOCAL = 12;  // points of the interpolation in rho
/// Position of a quantum number set in a list without repetitions
template <class Key>
int position(std::map<Key, int>& known, std::vector<Key>& list, const Key& key) {
    const auto found = known.insert({key, (int)list.size()});
    if (found.second)
        list.push_back(key);
    return found.first->second;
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
        if (f.tensor)
            c = tensor_expansion(f, nu);
        else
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

WignerDensity::WignerDensity(const ProjectedLinks& links, const options::Settings& s, double nu, const std::vector<double>& p, const std::vector<double>& r, const StateSelection& selection, double refine, int A, double reference_nu)
    : nr(r.size()), mf(p.size() * r.size()), corr(p.size() * r.size()) {
    if (A == 1 || A == 2)
        throw Error("WignerDensity: without the motion of the centre of mass at least three nucleons are needed");
    if (p.empty() || r.empty())
        return;
    /*
     * Without the motion of the centre of mass (0s state) the expectation value of exp(i(x.p1+y.r1)) is multiplied with exp(nu x^2/(4A) + y^2/(4A nu)): the
     * Gaussians of a nucleon get the factor 1-1/A in the exponent, those of the c.m. of a pair 1-2/A.
     */
    const bool bounded = A > 0 && reference_nu > 0.; // the Gaussians stay, the factor is at most exp(2) in x and in y
    const double of_nucleon = A > 0 && !bounded ? 1. - 1. / A : 1., stretch = A > 0 && !bounded ? 1. / std::sqrt(1. - 2. / A) : 1.;
    const auto remove_motion = [&](double x, double y) {
        if (bounded) return bounded_factor(reference_nu * x * x / (4. * A)) * bounded_factor(y * y / (4. * A * reference_nu));
        return A > 0 ? std::exp((nu * x * x + y * y / nu) / (4. * A)) : 1.;
    };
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
        const int more = bounded ? 12 : 0; // not a finite sum with the bounded factor
        const int number = degree / 2 + 1 + more / 2;
        const Nodes fx = oscillator_rule(degree / 2 + 2 + more, 0.5 * nu * of_nucleon);
        const Nodes fy = oscillator_rule(degree / 2 + 2 + more, 0.5 / nu * of_nucleon);
        const int ny = fy.x.size();
        std::vector<double> R(number + 1);
        const int nx = fx.x.size();
        std::vector<std::array<double, CHANNELS>> F(nx * ny), c(number * number);
        std::vector<Interpolation::Weights> weights;
        for (double at : fx.x)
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
        for (double x : fx.x) {
            oscillator(number - 1, 0, x, 0.5 * nu * of_nucleon, R.data());
            hx.push_back(R);
        }
        for (double y : fy.x) {
            oscillator(number - 1, 0, y, 0.5 / nu * of_nucleon, R.data());
            hy.push_back(R);
        }
        for (int ix = 0; ix < nx; ix++)
            for (int iy = 0; iy < ny; iy++)
                for (double& f : F[ix * ny + iy])
                    f *= remove_motion(fx.x[ix], fy.x[iy]);
        std::array<double, CHANNELS> largest{};
        for (int a = 0; a < number; a++)
            for (int b = 0; b < number; b++)
                for (int i = 0; i < CHANNELS; i++) {
                    double& sum = c[a * number + b][i];
                    for (int ix = 0; ix < nx; ix++)
                        for (int iy = 0; iy < ny; iy++)
                            sum += fx.w[ix] * hx[ix][a] * fy.w[iy] * hy[iy][b] * F[ix * ny + iy][i];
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
            oscillator(number - 1, 0, q, 2. / (nu * of_nucleon), R.data());
            hx.push_back(R);
        }
        for (double q : r) {
            oscillator(number - 1, 0, q, 2. * nu / of_nucleon, R.data());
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
     * --- Correlated terms: integral over the relative coordinate rho, see CorrelationProducts
     */
    const double root = std::sqrt(nu), pmax = *std::max_element(p.begin(), p.end()), rmax = *std::max_element(r.begin(), r.end());
    const double xmax = refine * stretch * (12. + 0.35 * degree) / root, ymax = refine * stretch * (12. + 0.35 * degree) * root;
    const Nodes x = gauss_legendre((int)(refine * (30. + 0.6 * xmax * (pmax + 5.))), 0., xmax);
    const Nodes y = gauss_legendre((int)(refine * (20. + 0.6 * ymax * (rmax + 0.6 * xmax * M_SQRT1_2))), 0., ymax);
    const CorrelationProducts correlations(s, degree, refine);
    const int nx = x.x.size(), ny = y.x.size(), nv = correlations.angles();
    const double umax = correlations.range();

    /*
     * The c.m. functions after the Fourier integral over y, as functions of r and rho: int y^2 j0(ry) j_l(y rho/sqrt2) chi_nl(y/sqrt2) dy. They are smooth in rho
     * (the Gaussian of the c.m. motion), so they are tabulated once and used with a local interpolation of 12 points. rho < 0 continues them near 0.
     */
    const std::vector<Index> all = indices(0, centre_degree); // c.m. indices for all m together
    std::map<std::pair<int, int>, int> place;
    for (size_t k = 0; k < all.size(); k++)
        place[{all[k].l, all[k].n}] = k;
    const int ncm = all.size();
    const double h = 0.12 / (refine * stretch * root); // narrower without the motion of the nucleus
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
                    values[place[{l, n}] * ny + iy] = 4. * M_PI * sign(l + n) * std::sqrt(0.5 * M_PI) * y.w[iy] * y.x[iy] * y.x[iy] * R[n] * remove_motion(0., y.x[iy]);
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
        std::vector<double> product[2]; // for even and odd q+b: [angle][integral]
        CorrelationProducts::Values values;
        std::vector<std::vector<double>> theta(mmax + 1); // [m][rho][l-m][angle]
        std::vector<double*> theta_at(mmax + 1);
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
                    const double* w = &values.W[parity][(size_t)i * nv * ANGULAR];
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
            correlations.at(xi, values);
            const int np = values.rho.size();
            std::vector<Point> points;
            chi.resize(np * nq * nchi);                 // times the weight of rho
            for (int m = 0; m <= mmax; m++)
                theta[m].assign((size_t)np * (top + 1 - m) * nv, 0.);
            for (int i = 0; i < np; i++) {
                const double at = values.rho[i];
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
                    radial[j] *= values.weight[i] * at * at;
                for (int m = 0; m <= mmax; m++)
                    theta_at[m] = &theta[m][(size_t)i * (top + 1 - m) * nv];
                harmonics(top, nv, &values.cosines[i * nv], theta_at);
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
                            const double* in = q.data();
                            double* out = &all_m[(size_t)place.at({b, list[k].n}) * np * COLUMNS];
                            const auto add = [&](int ip, int l, const Four* sum) {
                                add_columns(part, &A[((size_t)ip * nq + l) * ANGULAR], sum, four(out + (size_t)ip * COLUMNS));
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
                                            add(ip + i, l, sum + i * SLOTS[1]);
                                    }
                                    for (; ip < np; ip++) {
                                        radial_sum<SLOTS[1], 1>(number, value + ip * stride, stride, in, where, sum);
                                        add(ip, l, sum);
                                    }
                                } else {
                                    for (; ip + 2 <= np; ip += 2) {
                                        radial_sum<SLOTS[0], 2>(number, value + ip * stride, stride, in, where, sum);
                                        add(ip, l, sum);
                                        add(ip + 1, l, sum + SLOTS[0]);
                                    }
                                    for (; ip < np; ip++) {
                                        radial_sum<SLOTS[0], 1>(number, value + ip * stride, stride, in, where, sum);
                                        add(ip, l, sum);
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
            const double w = factor * remove_motion(x.x[ix], 0.) * x.w[ix] * x.x[ix] * x.x[ix] * sph_bessel_jl(0, p[ip] * x.x[ix]);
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
