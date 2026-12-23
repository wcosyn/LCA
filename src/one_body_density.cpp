#include "one_body_density.h"
#include "correlation_functions.h"
#include "log.h"
#include "pair_waves.h"
#include "sphbessel.h"
#include "wavefunctionp.h"

#include <algorithm>
#include <cmath>
#include <map>

namespace lca {

namespace {

const int CHANNELS = 4;                     // pp, nn, np_p, np_n
const int PARTS = 1 + OneBodyDensity::TERMS; // mean field and the correlated terms

typedef std::array<double, CHANNELS> Strength;

/// Position of a quantum number set in a list without repetitions
template <class Key>
int position(std::map<Key, int>& known, std::vector<Key>& list, const Key& key) {
    const auto found = known.insert({key, (int)list.size()});
    if (found.second) list.push_back(key);
    return found.first->second;
}

/// All links with the same relative waves and multipole u: their c.m. pairs with the strengths
struct Entry {
    const RelativeWave *a, *b;
    int u;
    std::vector<std::pair<int, Strength>> centre; ///< index of the c.m. pair, coefficient of D^u E^u
};

/// sum_i a_i b_i c_i, 0 if a or b is empty
double dot3(const std::vector<double>& a, const std::vector<double>& b, const std::vector<double>& c) {
    if (a.empty() || b.empty()) return 0.;
    double sum = 0.;
    const double *x = a.data(), *y = b.data(), *z = c.data();
    const int n = c.size();
#pragma omp simd reduction(+ : sum)
    for (int i = 0; i < n; i++) sum += x[i] * y[i] * z[i];
    return sum;
}

/// The integrals D^u of the mean field and of the six correlated terms
std::array<double, PARTS> relative_integrals(const RelativeWave& a, const RelativeWave& b, const std::vector<double>& j) {
    const auto &c = a.correlated, &d = b.correlated;
    if (!a.bare.empty() && !b.bare.empty() && !c[0].empty() && !d[0].empty() && !c[2].empty() && !d[2].empty() && !c[1].empty() && !d[1].empty()) {
        // all functions: one loop instead of 16
        double s0 = 0., s1 = 0., s2 = 0., s3 = 0., s4 = 0., s5 = 0., s6 = 0.;
        const double *a0 = a.bare.data(), *b0 = b.bare.data(), *z = j.data();
        const double *a1 = c[0].data(), *a2 = c[1].data(), *a3 = c[2].data(), *b1 = d[0].data(), *b2 = d[1].data(), *b3 = d[2].data();
        const int n = j.size();
#pragma omp simd reduction(+ : s0, s1, s2, s3, s4, s5, s6)
        for (int i = 0; i < n; i++) {
            const double A0 = a0[i] * z[i], A1 = a1[i] * z[i], A2 = a2[i] * z[i], A3 = a3[i] * z[i];
            s0 += A0 * b0[i];
            s1 += A1 * (b0[i] + b1[i]) + A0 * b1[i];
            s2 += A2 * (b0[i] + b2[i]) + A0 * b2[i];
            s3 += A3 * (b0[i] + b3[i]) + A0 * b3[i];
            s4 += A1 * b2[i] + A2 * b1[i];
            s5 += A1 * b3[i] + A3 * b1[i];
            s6 += A2 * b3[i] + A3 * b2[i];
        }
        return {{s0, s1, s2, s3, s4, s5, s6}};
    }
    const auto linear = [&](int f) { return dot3(c[f], b.bare, j) + dot3(a.bare, d[f], j) + dot3(c[f], d[f], j); };
    const auto cross = [&](int f, int g) { return dot3(c[f], d[g], j) + dot3(c[g], d[f], j); };
    return {{dot3(a.bare, b.bare, j), linear(0), linear(1), linear(2), cross(0, 1), cross(0, 2), cross(1, 2)}};
}

IsoMatrixElement to_matrix_element(const double* v) { return IsoMatrixElement(v[0], v[1], v[2], v[3]); }

} // namespace

OneBodyDensity::OneBodyDensity(const ProjectedLinks& links, const options::Settings& s, double nu, const std::vector<double>& p, const StateSelection& selection, double refine)
    : mf(p.size()), corr(p.size()) {
    if (p.empty()) return;
    typedef ProjectedLinks::State State;
    const std::vector<State>& states = links.states();

    // the states are products of few relative and few c.m. states
    std::map<std::array<int, 5>, int> known_relative;
    std::map<std::array<int, 2>, int> known_centre, known_pair;
    std::vector<std::array<int, 5>> relative;
    std::vector<std::array<int, 2>> centre, centre_pairs;
    std::vector<int> relative_of, centre_of;
    int quanta = 0; // largest number of oscillator quanta of a pair
    for (const State& a : states) {
        relative_of.push_back(position(known_relative, relative, {{a.n, a.l, a.S, a.j, a.T}}));
        centre_of.push_back(position(known_centre, centre, {{a.N, a.L}}));
        quanta = std::max(quanta, 2 * a.n + a.l + 2 * a.N + a.L);
    }

    /*
     * Rules. The c.m. functions limit K, and with sqrt(2) p1 = K+kappa also kappa. E(x) is a polynomial times exp(-nu x^2/8), which limits x. The
     * number of nodes follows from the largest frequency of the integrand.
     */
    const double root = std::sqrt(nu), pmax = *std::max_element(p.begin(), p.end()), size = std::sqrt(2. * quanta + 3.);
    const double xmax = refine * (16. + 0.5 * quanta) / root;
    const double kappamax = M_SQRT2 * pmax + refine * root * (size + 6.) + 2., Kmax = refine * root * (size + 7.);
    const auto count = [&](double phase, int least) { return (int)(refine * (0.6 * phase + least)); };
    const Nodes x = gauss_legendre(count(xmax * (pmax + (kappamax + Kmax) * M_SQRT1_2), 40), 0., xmax);
    const Nodes kappa = gauss_legendre(count(kappamax * xmax * M_SQRT1_2, 60), 0., kappamax);
    const Nodes K = gauss_legendre(count(Kmax * xmax * M_SQRT1_2, 40), 0., Kmax);
    const int nx = x.x.size();

    const WavefunctionP wf(s.central, nu);
    std::vector<double> ks;
    for (double q : kappa.x) ks.push_back(q * M_SQRT1_2);
    std::vector<std::vector<RelativeWave>> waves(relative.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < relative.size(); i++) {
        const std::array<int, 5>& q = relative[i];
        waves[i] = partial_waves(State{q[0], q[1], q[2], q[3], q[4], 0, 0}, wf, s.corr, ks);
    }
    std::vector<std::vector<double>> centre_waves(centre.size());
    for (size_t c = 0; c < centre.size(); c++)
        for (double q : K.x) centre_waves[c].push_back(wf.bare.get(centre[c][0], centre[c][1], centre[c][1], q));

    // the strengths, summed over all links with the same radial integrals
    std::vector<Entry> entries;
    {
        std::map<std::array<int, 5>, std::map<int, Strength>> sums; // relative states and waves of a and b, u -> c.m. pair
        std::map<std::array<int, 9>, double> known_angular;
        for (const ProjectedLinks::Link& link : links.links()) {
            const State &a = states[link.a], &b = states[link.b];
            const double order = (link.a == link.b ? 1. : 2.) * selection.weight(a, b); // (a,b) and (b,a)
            if (order == 0.) continue;
            const int ra = relative_of[link.a], rb = relative_of[link.b], ca = centre_of[link.a], cb = centre_of[link.b];
            const int pair = position(known_pair, centre_pairs, {{std::min(ca, cb), std::max(ca, cb)}});
            for (size_t i = 0; i < waves[ra].size(); i++) {
                for (size_t j = 0; j < waves[rb].size(); j++) {
                    const int la = waves[ra][i].lp, lb = waves[rb][j].lp;
                    // u has the parity of la+lb and of L_a+L_b; it is odd for T_a != T_b, where proton and neutron have opposite signs.
                    // exp(ix.K/sqrt2) exp(ix.kappa/sqrt2) averaged over the directions of x: sum_u (-1)^u (2u+1) j_u j_u P_u
                    for (int u = std::max(std::abs(la - lb), std::abs(a.L - b.L)); u <= std::min({la + lb, a.L + b.L, a.j + b.j}); u += 2) {
                        IsoMatrixElement strength;
                        for (size_t k = 0; k < link.s.size(); k++) {
                            const int J = link.Jmin + (int)k;
                            const auto found = known_angular.insert({{{u, a.S, la, a.j, a.L, lb, b.j, b.L, J}}, 0.});
                            if (found.second) found.first->second = angular(u, a.S, la, a.j, a.L, lb, b.j, b.L, J);
                            strength += link.s[k] * found.first->second;
                        }
                        const double v[CHANNELS] = {strength.pp_res, strength.nn_res, strength.np_p_res, strength.np_n_res};
                        if (std::all_of(v, v + CHANNELS, [](double y) { return std::fabs(y) < 1e-14; })) continue;
                        Strength& sum = sums[{{ra, (int)i, rb, (int)j, u}}].insert({pair, Strength{}}).first->second;
                        for (int c = 0; c < CHANNELS; c++) sum[c] += (u & 1 ? -order : order) * v[c];
                        umax = std::max(umax, u);
                    }
                }
            }
        }
        for (const auto& sum : sums) {
            const std::array<int, 5>& q = sum.first;
            entries.push_back({&waves[q[0]][q[1]], &waves[q[2]][q[3]], q[4], {sum.second.begin(), sum.second.end()}});
        }
    }
    logger::debug() << "[OneBodyDensity] " << entries.size() << " relative and " << centre_pairs.size() << " c.m. pairs, u <= " << umax << ", nodes " << nx << " (x) " << kappa.x.size()
                    << " (kappa) " << K.x.size() << " (K)" << std::endl;

    // F(x) for every channel and part
    std::vector<std::array<std::array<double, CHANNELS>, PARTS>> F(nx);
#pragma omp parallel
    {
        std::vector<std::vector<double>> jrel, jcm;
        std::vector<double> E;
#pragma omp for schedule(dynamic, 1)
        for (int ix = 0; ix < nx; ix++) {
            const double q = x.x[ix] * M_SQRT1_2;
            bessel_table(umax, q, kappa.x, jrel);
            bessel_table(umax, q, K.x, jcm);
            const size_t pairs = centre_pairs.size();
            E.assign((umax + 1) * pairs, 0.);
            for (int u = 0; u <= umax; u++) {
                for (size_t i = 0; i < kappa.x.size(); i++) jrel[u][i] *= kappa.w[i] * kappa.x[i] * kappa.x[i];
                for (size_t i = 0; i < K.x.size(); i++) jcm[u][i] *= K.w[i] * K.x[i] * K.x[i];
                for (size_t c = 0; c < pairs; c++) {
                    const int La = centre[centre_pairs[c][0]][1], Lb = centre[centre_pairs[c][1]][1];
                    if (u >= std::abs(La - Lb) && u <= La + Lb && ((u + La + Lb) & 1) == 0) E[u * pairs + c] = dot3(centre_waves[centre_pairs[c][0]], centre_waves[centre_pairs[c][1]], jcm[u]);
                }
            }
            for (auto& part : F[ix]) part.fill(0.);
            for (const Entry& entry : entries) {
                double e[CHANNELS] = {0., 0., 0., 0.};
                for (const auto& c : entry.centre)
                    for (int i = 0; i < CHANNELS; i++) e[i] += c.second[i] * E[entry.u * pairs + c.first];
                const std::array<double, PARTS> D = relative_integrals(*entry.a, *entry.b, jrel[entry.u]);
                for (int part = 0; part < PARTS; part++)
                    for (int i = 0; i < CHANNELS; i++) F[ix][part][i] += D[part] * e[i];
            }
        }
    }

    /*
     * Mean field: F(x) is a polynomial in x^2 of degree <= quanta times exp(-nu x^2/4), i.e. a finite sum of oscillator functions with l = 0 and the
     * parameter nu/2. Their Fourier transforms are oscillator functions again. In this form also the exponentially small tail is right, which would be
     * lost in the rounding errors of the integral over x.
     */
    std::vector<std::array<double, CHANNELS>> c(quanta + 1);
    for (int m = 0; m <= quanta; m++) {
        c[m].fill(0.);
        for (int ix = 0; ix < nx; ix++) {
            const double weight = x.w[ix] * x.x[ix] * x.x[ix] * uncorrelatedradialwf(m, 0, x.x[ix], 0.5 * nu);
            for (int i = 0; i < CHANNELS; i++) c[m][i] += weight * F[ix][0][i];
        }
    }
    // coefficients that vanish (without a selection those above the largest single-nucleon energy) are not zero because of rounding
    for (int i = 0; i < CHANNELS; i++) {
        double largest = 0.;
        for (const auto& cm : c) largest = std::max(largest, std::fabs(cm[i]));
        for (auto& cm : c)
            if (std::fabs(cm[i]) < 1e-12 * largest) cm[i] = 0.;
    }
    const MapWavefunctionP oscillator(no_correlation, 0.5 * nu);
#pragma omp parallel for schedule(static)
    for (size_t ip = 0; ip < p.size(); ip++) {
        double sum[PARTS][CHANNELS] = {};
        for (int m = 0; m <= quanta; m++) {
            const double value = std::sqrt(2. / M_PI) * oscillator.calculate(m, 0, 0, p[ip]);
            for (int i = 0; i < CHANNELS; i++) sum[0][i] += value * c[m][i];
        }
        for (int ix = 0; ix < nx; ix++) {
            const double weight = 2. / M_PI * x.w[ix] * x.x[ix] * x.x[ix] * sph_bessel_jl(0, p[ip] * x.x[ix]);
            for (int part = 1; part < PARTS; part++)
                for (int i = 0; i < CHANNELS; i++) sum[part][i] += weight * F[ix][part][i];
        }
        // O(1)+O(2): both nucleons of a pair contribute the same
        for (int part = 0; part < PARTS; part++)
            for (double& v : sum[part]) v *= 2.;
        mf[ip] = to_matrix_element(sum[0]);
        for (int part = 0; part < TERMS; part++) corr[ip][part] = to_matrix_element(sum[part + 1]);
    }
}

} // namespace lca
