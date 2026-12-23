#include "one_body_density.h"
#include "correlation_functions.h"
#include "log.h"
#include "pair_waves.h"
#include "sphbessel.h"
#include "tensor_me.h"
#include "wavefunctionp.h"

#include <algorithm>
#include <cmath>
#include <map>

namespace lca {

namespace {

const int CHANNELS = 4;                      // pp, nn, np_p, np_n
const int PARTS = 1 + OneBodyDensity::TERMS; // mean field and the correlated terms

/**
 * @brief The radial functions of a relative state (n, l) in the partial wave lp. They do not depend on S, j and T: these are only in the matrix element of the tensor
 * operator and in the factor g = (4S-3)(4T-3) of the spin-isospin operator, which go into the strengths.
 */
struct Function {
    std::array<int, 4> q;                 ///< tensor (0 or 1), n, l, lp
    std::array<std::vector<double>, 3> f; ///< without, with the central, with the spin-isospin function (lp = l); or only the tensor function [0]
    bool tensor() const { return q[0]; }
};

/// The factors of the strengths: 1, g of the ket, g of the bra, both
enum Factor { ONE,
              G_KET,
              G_BRA,
              G_BOTH,
              FACTORS };
typedef std::array<double, FACTORS * CHANNELS> Strength;

/// Position of a quantum number set in a list without repetitions
template <class Key>
int position(std::map<Key, int>& known, std::vector<Key>& list, const Key& key) {
    const auto found = known.insert({key, (int)list.size()});
    if (found.second)
        list.push_back(key);
    return found.first->second;
}

/// All links with the same radial functions and multipole u: their c.m. pairs with the strengths. A tensor function comes last.
struct Entry {
    const Function *a, *b;
    int u;
    std::vector<std::pair<int, Strength>> centre; ///< index of the c.m. pair, coefficient of D^u E^u
};

/// sum_i a_i b_i c_i
double dot3(const std::vector<double>& a, const std::vector<double>& b, const std::vector<double>& c) {
    double sum = 0.;
    const double *x = a.data(), *y = b.data(), *z = c.data();
    const int n = c.size();
#pragma omp simd reduction(+ : sum)
    for (int i = 0; i < n; i++)
        sum += x[i] * y[i] * z[i];
    return sum;
}

/**
 * @brief Adds sum_c D^u e_c for the mean field and the six correlated terms (OneBodyDensity::TERMS).
 * @param entry the functions
 * @param j Bessel function j_u at the nodes, with weight
 * @param e the strengths times the c.m. integrals, summed
 * @param[in,out] F [part][channel]
 */
void add_integrals(const Entry& entry, const std::vector<double>& j, const Strength& e, std::array<std::array<double, CHANNELS>, PARTS>& F) {
    const auto add = [&](int part, double D, Factor factor) {
        for (int i = 0; i < CHANNELS; i++)
            F[part][i] += D * e[factor * CHANNELS + i];
    };
    const auto &a = entry.a->f, &b = entry.b->f;
    const double *a0 = a[0].data(), *a1 = a[1].data(), *a2 = a[2].data(), *b0 = b[0].data(), *b1 = b[1].data(), *b2 = b[2].data(), *z = j.data();
    const int n = j.size();
    if (entry.a->tensor()) {
        add(2, dot3(a[0], b[0], j), ONE);
    } else if (entry.b->tensor()) {
        double s0 = 0., s1 = 0., s2 = 0.;
#pragma omp simd reduction(+ : s0, s1, s2)
        for (int i = 0; i < n; i++) {
            const double t = b0[i] * z[i];
            s0 += a0[i] * t;
            s1 += a1[i] * t;
            s2 += a2[i] * t;
        }
        add(2, s0, ONE);
        add(4, s1, ONE);
        add(6, s2, G_BRA);
    } else {
        double s0 = 0., s1 = 0., s2 = 0., s3 = 0., s4 = 0., s5 = 0., s6 = 0.;
#pragma omp simd reduction(+ : s0, s1, s2, s3, s4, s5, s6)
        for (int i = 0; i < n; i++) {
            const double A0 = a0[i] * z[i], A1 = a1[i] * z[i], A2 = a2[i] * z[i];
            s0 += A0 * b0[i];
            s1 += A1 * (b0[i] + b1[i]) + A0 * b1[i];
            s2 += A0 * b2[i];
            s3 += A2 * b0[i];
            s4 += A2 * b2[i];
            s5 += A1 * b2[i];
            s6 += A2 * b1[i];
        }
        add(0, s0, ONE);
        add(1, s1, ONE);
        add(3, s2, G_KET);
        add(3, s3, G_BRA);
        add(3, s4, G_BOTH);
        add(5, s5, G_KET);
        add(5, s6, G_BRA);
    }
}

IsoMatrixElement to_matrix_element(const double* v) {
    return IsoMatrixElement(v[0], v[1], v[2], v[3]);
}

} // namespace

OneBodyDensity::OneBodyDensity(const ProjectedLinks& links, const options::Settings& s, double nu, const std::vector<double>& p, const StateSelection& selection, double refine)
    : mf(p.size()), corr(p.size()) {
    if (p.empty())
        return;
    typedef ProjectedLinks::State State;
    const std::vector<State>& states = links.states();

    // the states are products of few relative functions and few c.m. states
    struct Wave {
        int function;
        double factor; ///< matrix element of the tensor operator, 1 without it
    };
    std::map<std::array<int, 4>, int> known_function;
    std::map<std::array<int, 2>, int> known_centre, known_pair;
    std::vector<std::array<int, 4>> labels;
    std::vector<std::array<int, 2>> centre, centre_pairs;
    std::vector<std::vector<Wave>> waves(states.size());
    std::vector<int> centre_of;
    int quanta = 0; // largest number of oscillator quanta of a pair
    for (size_t i = 0; i < states.size(); i++) {
        const State& a = states[i];
        waves[i].push_back({position(known_function, labels, {{0, a.n, a.l, a.l}}), 1.});
        for (int lp = a.l < 2 ? a.l : a.l - 2; lp <= a.l + 2 && s.corr.tensor; lp += 2) {
            double tensor = 0.;
            if (tensor_me(lp, a.l, a.S, a.j, a.T, tensor) && tensor != 0.)
                waves[i].push_back({position(known_function, labels, {{1, a.n, a.l, lp}}), tensor});
        }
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
    std::vector<Function> functions(labels.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < labels.size(); i++) {
        const std::array<int, 4>& q = labels[i];
        const MapWavefunctionP* const plain[3] = {&wf.bare, &wf.central, &wf.spinisospin};
        const bool on[3] = {true, s.corr.central, s.corr.spinisospin};
        functions[i].q = q;
        for (int f = 0; f < (q[0] ? 1 : 3); f++)
            for (double k : kappa.x)
                functions[i].f[f].push_back(q[0] ? wf.tensor.get(q[1], q[2], q[3], k) : on[f] ? plain[f]->get(q[1], q[2], q[3], k)
                                                                                              : 0.);
    }
    std::vector<std::vector<double>> centre_waves(centre.size());
    for (size_t c = 0; c < centre.size(); c++)
        for (double q : K.x)
            centre_waves[c].push_back(wf.bare.get(centre[c][0], centre[c][1], centre[c][1], q));

    // the strengths, summed over all links with the same radial integrals
    std::vector<Entry> entries;
    {
        const std::vector<ProjectedLinks::Link>& list = links.links();
        std::vector<int> pair_of; // c.m. pair of every link
        for (const ProjectedLinks::Link& link : list) {
            const int ca = centre_of[link.a], cb = centre_of[link.b];
            pair_of.push_back(position(known_pair, centre_pairs, {{std::min(ca, cb), std::max(ca, cb)}}));
        }
        typedef std::map<std::array<int, 3>, std::map<int, Strength>> Sums; // functions of a and b, u -> c.m. pair
        Sums total;
#pragma omp parallel
        {
            Sums sums;
            std::map<std::array<int, 8>, std::vector<double>> known_angular; // for all J of the link, which the key determines
            int largest = 0;
#pragma omp for schedule(static)
            for (size_t i = 0; i < list.size(); i++) {
                const ProjectedLinks::Link& link = list[i];
                const State &a = states[link.a], &b = states[link.b];
                const double order = (link.a == link.b ? 1. : 2.) * selection.weight(a, b); // (a,b) and (b,a)
                if (order == 0.)
                    continue;
                const double ga = (4. * a.S - 3.) * (4. * a.T - 3.), gb = (4. * b.S - 3.) * (4. * b.T - 3.);
                for (const Wave& wa : waves[link.a]) {
                    for (const Wave& wb : waves[link.b]) {
                        const int la = labels[wa.function][3], lb = labels[wb.function][3];
                        const bool swapped = labels[wa.function] > labels[wb.function]; // the integrals are symmetric, so are the strengths
                        const double g[FACTORS] = {1., swapped ? ga : gb, swapped ? gb : ga, ga * gb};
                        // u has the parity of la+lb and of L_a+L_b; it is odd for T_a != T_b, where proton and neutron have opposite signs.
                        // exp(ix.K/sqrt2) exp(ix.kappa/sqrt2) averaged over the directions of x: sum_u (-1)^u (2u+1) j_u j_u P_u
                        for (int u = std::max(std::abs(la - lb), std::abs(a.L - b.L)); u <= std::min({la + lb, a.L + b.L, a.j + b.j}); u += 2) {
                            std::vector<double>& factors = known_angular[{{u, a.S, la, a.j, a.L, lb, b.j, b.L}}];
                            while (factors.size() < link.s.size())
                                factors.push_back(angular(u, a.S, la, a.j, a.L, lb, b.j, b.L, link.Jmin + (int)factors.size()));
                            IsoMatrixElement strength;
                            for (size_t k = 0; k < link.s.size(); k++)
                                strength += link.s[k] * factors[k];
                            const double v[CHANNELS] = {strength.pp_res, strength.nn_res, strength.np_p_res, strength.np_n_res};
                            if (std::all_of(v, v + CHANNELS, [](double y) { return std::fabs(y) < 1e-14; }))
                                continue;
                            Strength& sum = sums[{{swapped ? wb.function : wa.function, swapped ? wa.function : wb.function, u}}].insert({pair_of[i], Strength{}}).first->second;
                            const double weight = (u & 1 ? -order : order) * wa.factor * wb.factor;
                            for (int f = 0; f < FACTORS; f++)
                                for (int c = 0; c < CHANNELS; c++)
                                    sum[f * CHANNELS + c] += weight * g[f] * v[c];
                            largest = std::max(largest, u);
                        }
                    }
                }
            }
#pragma omp critical(one_body_density)
            {
                umax = std::max(umax, largest);
                for (const auto& sum : sums) {
                    std::map<int, Strength>& target = total[sum.first];
                    for (const auto& c : sum.second) {
                        Strength& value = target.insert({c.first, Strength{}}).first->second;
                        for (size_t f = 0; f < value.size(); f++)
                            value[f] += c.second[f];
                    }
                }
            }
        }
        for (const auto& sum : total) {
            entries.push_back({&functions[sum.first[0]], &functions[sum.first[1]], sum.first[2], {sum.second.begin(), sum.second.end()}});
        }
    }
    logger::debug() << "[OneBodyDensity] " << entries.size() << " relative integrals and " << centre_pairs.size() << " c.m. pairs, u <= " << umax << ", nodes " << nx << " (x) " << kappa.x.size()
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
                for (size_t i = 0; i < kappa.x.size(); i++)
                    jrel[u][i] *= kappa.w[i] * kappa.x[i] * kappa.x[i];
                for (size_t i = 0; i < K.x.size(); i++)
                    jcm[u][i] *= K.w[i] * K.x[i] * K.x[i];
                for (size_t c = 0; c < pairs; c++) {
                    const int La = centre[centre_pairs[c][0]][1], Lb = centre[centre_pairs[c][1]][1];
                    if (u >= std::abs(La - Lb) && u <= La + Lb && ((u + La + Lb) & 1) == 0)
                        E[u * pairs + c] = dot3(centre_waves[centre_pairs[c][0]], centre_waves[centre_pairs[c][1]], jcm[u]);
                }
            }
            for (auto& part : F[ix])
                part.fill(0.);
            for (const Entry& entry : entries) {
                Strength e{};
                for (const auto& c : entry.centre) {
                    const double integral = E[entry.u * pairs + c.first];
#pragma omp simd
                    for (int i = 0; i < FACTORS * CHANNELS; i++)
                        e[i] += c.second[i] * integral;
                }
                add_integrals(entry, jrel[entry.u], e, F[ix]);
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
            for (int i = 0; i < CHANNELS; i++)
                c[m][i] += weight * F[ix][0][i];
        }
    }
    // coefficients that vanish (without a selection those above the largest single-nucleon energy) are not zero because of rounding
    for (int i = 0; i < CHANNELS; i++) {
        double largest = 0.;
        for (const auto& cm : c)
            largest = std::max(largest, std::fabs(cm[i]));
        for (auto& cm : c)
            if (std::fabs(cm[i]) < 1e-12 * largest)
                cm[i] = 0.;
    }
    const MapWavefunctionP oscillator(no_correlation, 0.5 * nu);
#pragma omp parallel for schedule(static)
    for (size_t ip = 0; ip < p.size(); ip++) {
        double sum[PARTS][CHANNELS] = {};
        for (int m = 0; m <= quanta; m++) {
            const double value = std::sqrt(2. / M_PI) * oscillator.calculate(m, 0, 0, p[ip]);
            for (int i = 0; i < CHANNELS; i++)
                sum[0][i] += value * c[m][i];
        }
        for (int ix = 0; ix < nx; ix++) {
            const double weight = 2. / M_PI * x.w[ix] * x.x[ix] * x.x[ix] * sph_bessel_jl(0, p[ip] * x.x[ix]);
            for (int part = 1; part < PARTS; part++)
                for (int i = 0; i < CHANNELS; i++)
                    sum[part][i] += weight * F[ix][part][i];
        }
        // O(1)+O(2): both nucleons of a pair contribute the same
        for (int part = 0; part < PARTS; part++)
            for (double& v : sum[part])
                v *= 2.;
        mf[ip] = to_matrix_element(sum[0]);
        for (int part = 0; part < TERMS; part++)
            corr[ip][part] = to_matrix_element(sum[part + 1]);
    }
}

} // namespace lca
