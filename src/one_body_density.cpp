#include "one_body_density.h"
#include "correlation_functions.h"
#include "flat_key_map.h"
#include "log.h"
#include "pair_waves.h"
#include "pairs_at_rest.h"
#include "shell.h"
#include "shifted_products.h"
#include "sphbessel.h"
#include "tensor_me.h"
#include "wavefunctionp.h"

#include <gsl/gsl_sf_coupling.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <omp.h>

namespace lca {

namespace {

using shifted::CHANNELS;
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
/// Strengths [S][pp, nn, np_p]. For given functions and u, S fixes T of both states and with it the factors g, and np_n = (-1)^u np_p
typedef std::array<double, 2 * 3> Strength;

/// Isospin of the two states of a link: T = 1, T = 0, T = 0 with T = 1
enum Isospin { TRIPLET,
               SINGLET,
               INTERFERENCE,
               ISOSPINS };

/// Quantities of two functions that depend on S: isospin and the factor g = (4S-3)(4T-3) of the spin-isospin operator
struct SpinFactors {
    std::array<int, 2> isospin;
    std::array<std::array<double, FACTORS>, 2> g;
    /// @param la, lb orbital angular momenta of the states (before the correlation operator)
    SpinFactors(int la, int lb) {
        for (int S = 0; S <= 1; S++) {
            const int Ta = (la + S + 1) % 2, Tb = (lb + S + 1) % 2; // l+S+T odd
            const double ga = (4. * S - 3.) * (4. * Ta - 3.), gb = (4. * S - 3.) * (4. * Tb - 3.);
            isospin[S] = Ta != Tb ? INTERFERENCE : Ta == 1 ? TRIPLET
                                                           : SINGLET;
            g[S] = {{1., gb, ga, ga * gb}};
        }
    }
};

/// Position of a quantum number set in a list without repetitions
template <class Key>
int position(std::map<Key, int>& known, std::vector<Key>& list, const Key& key) {
    const auto found = known.insert({key, (int)list.size()});
    if (found.second)
        list.push_back(key);
    return found.first->second;
}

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
 * @brief The relative integrals D^u of two functions for the mean field and the six correlated terms (OneBodyDensity::TERMS).
 * @param fa function of the bra
 * @param fb function of the ket (the tensor function, if only one of them is)
 * @param j Bessel function j_u at the nodes, with weight
 * @param add called with (part, D, factor of the strength) for every contribution
 */
template <class Add>
void relative_integrals(const Function& fa, const Function& fb, const std::vector<double>& j, Add add) {
    const auto &a = fa.f, &b = fb.f;
    const double *a0 = a[0].data(), *a1 = a[1].data(), *a2 = a[2].data(), *b0 = b[0].data(), *b1 = b[1].data(), *b2 = b[2].data(), *z = j.data();
    const int n = j.size();
    if (fa.tensor()) {
        add(2, dot3(a[0], b[0], j), ONE);
    } else if (fb.tensor()) {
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

/**
 * Rules of the integrals. The c.m. functions limit K, and with sqrt(2) p1 = K+kappa also kappa. E(x) is a polynomial times exp(-nu x^2/8), which limits x. The
 * number of nodes follows from the largest frequency of the integrand.
 */
struct Rules {
    Nodes x, kappa, K; ///< Fourier variable, relative and c.m. momentum (or positions)
    /// @param nu oscillator parameter in the space of kappa, K @param quanta of a pair @param p momenta (positions) @param refine as in OneBodyDensity
    /// @param stretch factor for the range of x
    Rules(double nu, int quanta, const std::vector<double>& p, double refine, double stretch = 1.) {
        const double root = std::sqrt(nu), pmax = *std::max_element(p.begin(), p.end()), size = std::sqrt(2. * quanta + 3.);
        const double xmax = stretch * refine * (16. + 0.5 * quanta) / root;
        const double kappamax = M_SQRT2 * pmax + refine * root * (size + 6.) + 2., Kmax = refine * root * (size + 7.);
        const auto count = [&](double phase, int least) { return (int)(refine * (0.6 * phase + least)); };
        x = gauss_legendre(count(xmax * (pmax + (kappamax + Kmax) * M_SQRT1_2), 40), 0., xmax);
        kappa = gauss_legendre(count(kappamax * xmax * M_SQRT1_2, 60), 0., kappamax);
        K = gauss_legendre(count(Kmax * xmax * M_SQRT1_2, 40), 0., Kmax);
    }
};

/// A pair state after the correlation operator
struct Wave {
    int function;  ///< index of the radial function
    double factor; ///< matrix element of the tensor operator, 1 without it
};

/// The relative functions and the c.m. states of a list of pair states, with the integration rules and the integrals that do not depend on the strengths
class Basis {
public:
    /// Arguments as OneBodyDensity. For the density kappa, K are the positions, and everything that depends on nu alone has 1/nu. With A > 0 (momentum space only) the
    /// c.m. functions are those relative to the A-2 other nucleons, for the states of PairsAtRest
    Basis(const std::vector<ProjectedLinks::State>& states, const options::Settings& s, double nu, const std::vector<double>& p, double refine, Space space = Space::Momentum, int A = 0);

    /// @brief Number of a c.m. pair in centre_pairs(), which is made if it is new. @param a, b indices of the pair states @return the number
    int centre_pair(int a, int b) {
        const int ca = centre_of[a], cb = centre_of[b];
        return position(known_pair, pairs, {{std::min(ca, cb), std::max(ca, cb)}});
    }
    /// @return the pairs of c.m. states
    const std::vector<std::array<int, 2>>& centre_pairs() const { return pairs; }

    /**
     * @brief The integrals over the c.m. momentum and the weighted Bessel functions of the relative momentum at one node.
     * @param ix index of the node x
     * @param umax largest multipole
     * @param[out] jrel [u] j_u at the nodes kappa, with weight
     * @param[out] E [u*number of c.m. pairs + c.m. pair]
     */
    void centre_integrals(int ix, int umax, std::vector<std::vector<double>>& jrel, std::vector<double>& E) const;
    /**
     * @brief The Bessel functions at one node x, with the weights of the integrals.
     * @param ix index of the node x
     * @param umax largest multipole
     * @param[out] jrel [u] j_u at the nodes kappa
     * @param[out] jcm [u] j_u at the nodes K
     */
    void bessel(int ix, int umax, std::vector<std::vector<double>>& jrel, std::vector<std::vector<double>>& jcm) const;
    /**
     * @brief The integrals over the c.m. momentum for one multipole.
     * @param u the multipole
     * @param jcm j_u from bessel()
     * @param[out] E [c.m. pair], 0 if u is not possible for the pair
     */
    void centre_integrals(int u, const std::vector<double>& jcm, double* E) const;

    /**
     * @brief n(p) = 2 (2/pi) int x^2 j0(px) F(x) dx for M independent functions F of every part; the 2 is for O(1)+O(2).
     * @param p [fm^-1] momenta
     * @param F [(ix*PARTS + part)*M + i]
     * @param M number of functions
     * @param store called with (ip, values [part*M + i]), in parallel for different ip
     */
    template <class Store>
    void transform(const std::vector<double>& p, const std::vector<double>& F, size_t M, Store store) const;

    std::vector<std::array<int, 4>> labels; ///< tensor, n, l, lp of every radial function
    std::vector<Function> functions;        ///< the radial functions at the nodes kappa
    std::vector<std::vector<Wave>> waves;   ///< of every pair state
    Nodes x, kappa, K;                      ///< rules: Fourier variable, relative and c.m. momentum
    const options::Settings& settings;      ///< correlation functions
    double nu;                              ///< oscillator parameter of the momentum space functions, 1/nu for the density

private:
    std::vector<int> centre_of;
    std::vector<std::array<int, 2>> centre, pairs;
    std::map<std::array<int, 2>, int> known_pair;
    std::vector<std::vector<double>> centre_waves;
    int quanta = 0; // largest number of oscillator quanta of a pair
    double nu_nucleon; // oscillator parameter of the functions of one nucleon
};

Basis::Basis(const std::vector<ProjectedLinks::State>& states, const options::Settings& s, double nu, const std::vector<double>& p, double refine, Space space, int A)
    : waves(states.size()), settings(s), nu(space == Space::Momentum ? nu : 1. / nu), nu_nucleon(A > 0 ? this->nu * (1. - 1. / A) : this->nu) {
    std::map<std::array<int, 4>, int> known_function;
    std::map<std::array<int, 2>, int> known_centre;
    for (size_t i = 0; i < states.size(); i++) {
        const ProjectedLinks::State& a = states[i];
        waves[i].push_back({position(known_function, labels, {{0, a.n, a.l, a.l}}), 1.});
        for (int lp = a.l < 2 ? a.l : a.l - 2; lp <= a.l + 2 && s.corr.tensor; lp += 2) {
            double tensor = 0.;
            if (tensor_me(lp, a.l, a.S, a.j, a.T, tensor) && tensor != 0.)
                waves[i].push_back({position(known_function, labels, {{1, a.n, a.l, lp}}), tensor});
        }
        centre_of.push_back(position(known_centre, centre, {{a.N, a.L}}));
        quanta = std::max(quanta, 2 * a.n + a.l + 2 * a.N + a.L);
    }

    Rules rules(this->nu, quanta, p, refine, A > 0 ? 1. / std::sqrt(1. - 2. / A) : 1.);
    x = std::move(rules.x);
    kappa = std::move(rules.kappa);
    K = std::move(rules.K);

    functions.resize(labels.size());
    centre_waves.resize(centre.size());
    if (space == Space::Coordinate) {
        const auto central = s.central == options::Central::HardCore ? min_central_fit_Hard : min_central_fit_VMC; // -g_c
        for (size_t i = 0; i < labels.size(); i++) {
            const std::array<int, 4>& q = labels[i];
            functions[i].q = q;
            for (double r : kappa.x) {
                const double R = uncorrelatedradialwf(q[1], q[2], r, nu);
                if (q[0]) {
                    functions[i].f[0].push_back(tensor_fit(r) * R);
                } else {
                    functions[i].f[0].push_back(R);
                    functions[i].f[1].push_back(s.corr.central ? central(r) * R : 0.);
                    functions[i].f[2].push_back(s.corr.spinisospin ? spinisospin_fit(r) * R : 0.);
                }
            }
        }
        for (size_t c = 0; c < centre.size(); c++)
            for (double r : K.x)
                centre_waves[c].push_back(uncorrelatedradialwf(centre[c][0], centre[c][1], r, nu));
        return;
    }
    const WavefunctionP wf(s.central, nu);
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
    const WavefunctionP at_rest(s.central, A > 0 ? nu * (1. - 2. / A) : nu);
    for (size_t c = 0; c < centre.size(); c++)
        for (double q : K.x)
            centre_waves[c].push_back(at_rest.bare.get(centre[c][0], centre[c][1], centre[c][1], q));
}

void Basis::bessel(int ix, int umax, std::vector<std::vector<double>>& jrel, std::vector<std::vector<double>>& jcm) const {
    const double q = x.x[ix] * M_SQRT1_2;
    bessel_table(umax, q, kappa.x, jrel);
    bessel_table(umax, q, K.x, jcm);
    for (int u = 0; u <= umax; u++) {
        for (size_t i = 0; i < kappa.x.size(); i++)
            jrel[u][i] *= kappa.w[i] * kappa.x[i] * kappa.x[i];
        for (size_t i = 0; i < K.x.size(); i++)
            jcm[u][i] *= K.w[i] * K.x[i] * K.x[i];
    }
}

void Basis::centre_integrals(int u, const std::vector<double>& jcm, double* E) const {
    for (size_t c = 0; c < pairs.size(); c++) {
        const int La = centre[pairs[c][0]][1], Lb = centre[pairs[c][1]][1];
        const bool possible = u >= std::abs(La - Lb) && u <= La + Lb && ((u + La + Lb) & 1) == 0;
        E[c] = possible ? dot3(centre_waves[pairs[c][0]], centre_waves[pairs[c][1]], jcm) : 0.;
    }
}

void Basis::centre_integrals(int ix, int umax, std::vector<std::vector<double>>& jrel, std::vector<double>& E) const {
    std::vector<std::vector<double>> jcm;
    bessel(ix, umax, jrel, jcm);
    E.resize((umax + 1) * pairs.size());
    for (int u = 0; u <= umax; u++)
        centre_integrals(u, jcm[u], &E[u * pairs.size()]);
}

/// Basis::transform() for given nodes x, largest number of quanta of a pair and oscillator parameter nu of the mean field: its F(x) is a polynomial times exp(-nu x^2/4)
template <class Store>
void fourier_transform(const Nodes& x, double nu, int quanta, const std::vector<double>& p, const std::vector<double>& F, size_t M, Store store) {
    const int nx = x.x.size();
    /*
     * Mean field: F(x) is a polynomial in x^2 of degree <= quanta times exp(-nu x^2/4), i.e. a finite sum of oscillator functions with l = 0 and the
     * parameter nu/2. Their Fourier transforms are oscillator functions again. In this form also the exponentially small tail is right, which would be
     * lost in the rounding errors of the integral over x.
     */
    std::vector<std::vector<double>> c(quanta + 1, std::vector<double>(M, 0.));
    for (int m = 0; m <= quanta; m++) {
        for (int ix = 0; ix < nx; ix++) {
            const double weight = x.w[ix] * x.x[ix] * x.x[ix] * uncorrelatedradialwf(m, 0, x.x[ix], 0.5 * nu);
            for (size_t i = 0; i < M; i++)
                c[m][i] += weight * F[ix * PARTS * M + i];
        }
    }
    // coefficients that vanish (without a selection those above the largest single-nucleon energy) are not zero because of rounding
    for (size_t i = 0; i < M; i++) {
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
        std::vector<double> sum(PARTS * M, 0.);
        for (int m = 0; m <= quanta; m++) {
            const double value = std::sqrt(2. / M_PI) * oscillator.calculate(m, 0, 0, p[ip]);
            for (size_t i = 0; i < M; i++)
                sum[i] += value * c[m][i];
        }
        for (int ix = 0; ix < nx; ix++) {
            const double weight = 2. / M_PI * x.w[ix] * x.x[ix] * x.x[ix] * sph_bessel_jl(0, p[ip] * x.x[ix]);
            const double* f = &F[ix * PARTS * M];
            for (size_t i = M; i < PARTS * M; i++)
                sum[i] += weight * f[i];
        }
        for (double& v : sum) // O(1)+O(2): both nucleons of a pair contribute the same
            v *= 2.;
        store(ip, sum);
    }
}

template <class Store>
void Basis::transform(const std::vector<double>& p, const std::vector<double>& F, size_t M, Store store) const {
    fourier_transform(x, nu_nucleon, quanta, p, F, M, store);
}

/// The strengths of all links with the same relative functions (after the correlation operators) and multipole u, times the c.m. integrals E^u at the nodes
struct RelativeTerm {
    int a, b, u;           ///< functions, multipole
    std::vector<double> v; ///< [type of bra and ket][node][channel], after merge_terms() [node][slot][channel]
};

/// Types of bra and ket for functions without and with the factor of the tensor operator
const std::vector<int>& types(bool a, bool b) {
    static const std::vector<int> list[2][2] = {{{0, 2, 6, 8}, {1, 7}}, {{3, 5}, {4}}};
    return list[a][b];
}

/**
 * The terms of one u with the oscillator functions R_n'l' of shifted::tensor_expansion(), one for every pair of functions, see shifted::SLOTS.
 * @param functions of the terms
 * @param expansion [function] number of the oscillator function and coefficient
 * @param terms the terms, also several ones with the same functions (deleted)
 * @param nodes number of nodes
 * @param result the new terms are added
 */
void merge_terms(const std::vector<shifted::Function>& functions, const std::vector<std::vector<std::pair<int, double>>>& expansion, std::vector<RelativeTerm>& terms, int nodes,
                 std::vector<RelativeTerm>& result) {
    using namespace shifted;
    std::map<std::array<int, 2>, std::vector<int>> by_waves; // different groups do not share new terms
    for (size_t i = 0; i < terms.size(); i++) {
        const int la = functions[terms[i].a].lp, lb = functions[terms[i].b].lp;
        by_waves[{{std::min(la, lb), std::max(la, lb)}}].push_back(i);
    }
    std::vector<std::vector<int>> groups;
    for (auto& g : by_waves)
        groups.push_back(std::move(g.second));
    std::vector<std::vector<RelativeTerm>> out(groups.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t g = 0; g < groups.size(); g++) {
        std::map<std::array<int, 2>, int> known;
        for (int i : groups[g]) {
            RelativeTerm& term = terms[i];
            const std::vector<int>& list = types(functions[term.a].tensor, functions[term.b].tensor);
            for (const auto& a : expansion[term.a])
                for (const auto& b : expansion[term.b]) {
                    const bool swap = b.first < a.first;
                    const std::array<int, 2> key = {{std::min(a.first, b.first), std::max(a.first, b.first)}};
                    const auto found = known.insert({key, (int)out[g].size()});
                    if (found.second)
                        out[g].push_back({key[0], key[1], term.u, std::vector<double>(nodes * WIDTH, 0.)});
                    std::vector<double>& v = out[g][found.first->second].v;
                    const double factor = a.second * b.second;
                    for (size_t c = 0; c < list.size(); c++) {
                        const int bra = list[c] / TYPES, ket = list[c] % TYPES, slot = bra == ket ? bra : bra + ket + 2;
                        const double odd = (bra < ket) != swap ? factor : -factor;
                        for (int node = 0; node < nodes; node++) {
                            const Four* in = four(&term.v[(c * nodes + node) * CHANNELS]);
                            Four* to = four(&v[node * WIDTH]);
                            to[slot] += factor * *in;
                            if (bra != ket)
                                to[slot + 3] += odd * *in;
                        }
                    }
                }
            std::vector<double>().swap(term.v);
        }
    }
    for (auto& g : out)
        for (RelativeTerm& t : g)
            result.push_back(std::move(t));
}

/**
 * F(x) of the momentum distribution. The relative integral D^u(x) of two functions is the matrix element of exp(i xi.kappa), xi = x/sqrt2 along z, which shifts them
 * against each other. Without correlation functions the integrand is a finite sum of chi_tq Theta_q0 (shifted::Shifted, m = 0), and all terms
 * are added in these coefficients at a few nodes. What is left for every x is one integral over rho for every q, t.
 * @param s correlation functions
 * @param nu oscillator parameter
 * @param functions of the terms
 * @param terms from merge_terms()
 * @param nested nodes
 * @param x all nodes of the Fourier variable
 * @param degree, relative_degree largest numbers of quanta of bra and ket together
 * @param lmax largest angular momentum of a function
 * @param refine as in OneBodyDensity
 * @param[in,out] F [(ix*PARTS + part)*CHANNELS + channel]
 */
void momentum_integrals(const options::Settings& s, double nu, const std::vector<shifted::Function>& functions, const std::vector<RelativeTerm>& terms, const Interpolation& nested, const Nodes& x,
                        int degree, int relative_degree, int lmax, double refine, std::vector<double>& F) {
    using namespace shifted;
    const int nfew = nested.nodes.size(), nx = x.x.size(), nq = relative_degree + 1;
    const std::vector<Index> list = indices(0, relative_degree);
    std::array<std::vector<Index>, 2> relative;  // with even and odd q
    std::array<std::vector<int>, 2> origin;      // and their places in the list
    std::vector<std::vector<int>> positions(nq); // [q][t] place in relative
    for (size_t t = 0; t < list.size(); t++) {
        const int odd = list[t].l & 1;
        positions[list[t].l].push_back(relative[odd].size()); // t = 0, 1, ... in this order
        relative[odd].push_back(list[t]);
        origin[odd].push_back(t);
    }
    // the matrix element with the reduced matrix elements of C_u, which angular() contains, taken out
    std::map<std::array<int, 3>, double> norms;
    for (const RelativeTerm& term : terms) {
        const int la = functions[term.a].lp, lb = functions[term.b].lp, u = term.u;
        double& c = norms[{{la, lb, u}}];
        if (c == 0.) {
            const double reduced = sign(la) * std::sqrt((2. * la + 1.) * (2. * lb + 1.)) * gsl_sf_coupling_3j(2 * la, 2 * u, 2 * lb, 0, 0, 0);
            c = sign((la - lb + u) / 2) / ((2. * u + 1.) * reduced);
        }
    }
    std::vector<std::array<std::vector<double>, 2>> Q(nfew); // [node][odd q][(q,t)][slot][channel]
    const Shifted grid(relative_degree, lmax, nu);
#pragma omp parallel for schedule(dynamic, 1)
    for (int ix = 0; ix < nfew; ix++) {
        const size_t CHUNK = 64;
        const int highest = std::min(relative_degree, degree - 2 * ix);
        if (highest < 0)
            continue;
        const double xi = nested.nodes[ix] * M_SQRT1_2;
        Shifted::Values values = grid.values(xi);
        std::vector<std::vector<double>> minus, plus;
        for (const shifted::Function& f : functions) {
            minus.push_back(grid.function(f, values.minus));
            plus.push_back(grid.function(f, values.plus));
        }
        std::vector<double> both, weights[2], rows[2];
        for (int odd = 0; odd < 2; odd++) {
            Q[ix][odd].assign((size_t)count(0, highest, odd) * SLOTS[odd] * CHANNELS, 0.);
            weights[odd].assign((size_t)count(0, highest, odd) * CHUNK, 0.);
            rows[odd].resize(CHUNK * SLOTS[odd] * CHANNELS);
        }
        both.resize(count(0, highest));
        int u = -1;
        for (size_t first = 0; first < terms.size(); first += CHUNK) {
            const size_t number = std::min(CHUNK, terms.size() - first);
            int limit = 0;
            for (size_t j = 0; j < number; j++) {
                const RelativeTerm& term = terms[first + j];
                const shifted::Function &fa = functions[term.a], &fb = functions[term.b];
                if (term.u != u) {
                    values.B.clear(); // not needed any more
                    u = term.u;
                }
                const int here = std::min(highest, fa.degree() + fb.degree());
                limit = std::max(limit, here);
                grid.project(minus[term.a], plus[term.b], grid.coupled(values, fa.lp, fb.lp, u, 0), 0, list, count(0, here), both.data());
                const double norm = norms.at({{fa.lp, fb.lp, u}});
                for (int odd = 0; odd < 2; odd++) {
                    const int used = count(0, here, odd), all = count(0, highest, odd);
                    for (int t = 0; t < all; t++)
                        weights[odd][t * CHUNK + j] = t < used ? norm * both[origin[odd][t]] : 0.;
                    for (int slot = 0; slot < SLOTS[odd]; slot++)
                        four(&rows[odd][(j * SLOTS[odd]) * CHANNELS])[slot] = four(&term.v[ix * WIDTH])[FIRST_SLOT[odd] + slot];
                }
            }
            add_products<SLOTS[0], 2>(count(0, limit, 0), number, weights[0].data(), CHUNK, rows[0].data(), Q[ix][0].data());
            add_products<SLOTS[1], 4>(count(0, limit, 1), number, weights[1].data(), CHUNK, rows[1].data(), Q[ix][1].data());
        }
    }

    const CorrelationProducts correlations(s, degree, 2. * refine); // finer than in WignerDensity: n(p) at 20 fm^-1 is 1e-13 of the maximum
    const int nv = correlations.angles(), nchi = relative_degree / 2 + 1;
    std::vector<double> plain(nchi, 0.); // integral of chi_t0 Theta_00 over the whole space
    {
        const double range = (std::sqrt(4. * nchi + 6.) + 9.) / std::sqrt(2. * nu);
        const Nodes rho = gauss_legendre(60 + 4 * nchi, 0., range);
        std::vector<double> R(nchi);
        for (size_t i = 0; i < rho.x.size(); i++) {
            oscillator(nchi - 1, 0, rho.x[i], 2. * nu, R.data());
            for (int t = 0; t < nchi; t++)
                plain[t] += std::sqrt(4. * M_PI) * rho.w[i] * rho.x[i] * rho.x[i] * R[t];
        }
    }
#pragma omp parallel
    {
        CorrelationProducts::Values values;
        std::vector<double> q[2], theta(nq * nv), chi(nchi), one(1);
        std::vector<double*> theta_at(1, theta.data());
#pragma omp for schedule(dynamic, 4)
        for (int ix = 0; ix < nx; ix++) {
            const Interpolation::Weights weights = nested.weights(x.x[ix]);
            for (int odd = 0; odd < 2; odd++) {
                const int width = SLOTS[odd] * CHANNELS;
                q[odd].assign(relative[odd].size() * width, 0.);
                for (int i = 0; i < nfew; i++)
                    for (size_t t = 0; t * width < Q[i][odd].size(); t++) {
                        const int power = degree - relative[odd][t].degree();
                        const double c = weights[power & 1][power / 2][i];
                        for (int e = 0; e < width; e++)
                            q[odd][t * width + e] += c * Q[i][odd][t * width + e];
                    }
            }
            double* f = &F[(size_t)ix * PARTS * CHANNELS];
            for (int t = 0; t < (int)positions[0].size(); t++)
                *four(f) += plain[t] * *four(&q[0][(size_t)positions[0][t] * SLOTS[0] * CHANNELS]);
            correlations.at(x.x[ix] * M_SQRT1_2, values);
            for (size_t i = 0; i < values.rho.size(); i++) {
                const double at = values.rho[i];
                harmonics(relative_degree, nv, &values.cosines[i * nv], theta_at);
                for (int l = 0; l < nq; l++) {
                    const int odd = l & 1, number = positions[l].size();
                    Four a[ANGULAR / CHANNELS], sum[SLOTS[0]];
                    product_sum<ANGULAR / CHANNELS, 1>(nv, &theta[l * nv], nv, &values.W[odd][i * nv * ANGULAR], a);
                    oscillator(number - 1, l, at, 2. * nu, chi.data());
                    for (int t = 0; t < number; t++)
                        chi[t] *= values.weight[i] * at * at;
                    if (odd)
                        radial_sum<SLOTS[1], 1>(number, chi.data(), nchi, q[1].data(), positions[l].data(), sum);
                    else
                        radial_sum<SLOTS[0], 1>(number, chi.data(), nchi, q[0].data(), positions[l].data(), sum);
                    add_columns(odd, reinterpret_cast<const double*>(a), sum, four(f + CHANNELS));
                }
            }
        }
    }
}

/**
 * F(y) of the density. The operator exp(i y.r1) is local, so both functions of the relative integral have the same argument, and their product is a finite sum of
 * oscillator functions chi_tu with the parameter 2 nu. Few integrals of chi_tu, the correlation functions and j_u are left for every y.
 * The arguments are those of momentum_integrals().
 */
void density_integrals(const options::Settings& s, double nu, const std::vector<shifted::Function>& functions, const std::vector<RelativeTerm>& terms, const Interpolation& nested, const Rules& rules,
                       int relative_degree, double refine, std::vector<double>& F) {
    using namespace shifted;
    const int nfew = nested.nodes.size(), nx = rules.x.x.size(), nchi = relative_degree / 2 + 1, nrho = rules.kappa.x.size(), width = SLOTS[0] * CHANNELS;
    int umax = 0;
    for (const RelativeTerm& term : terms)
        umax = std::max(umax, term.u);
    // the products of two functions
    const Nodes rule = oscillator_rule(relative_degree / 2 + 2, 2. * nu);
    const int nr = rule.x.size();
    std::vector<std::vector<double>> R;
    for (const shifted::Function& f : functions) {
        R.push_back({});
        std::vector<double> all(f.n + 1);
        for (double r : rule.x) {
            oscillator(f.n, f.l, r, nu, all.data());
            R.back().push_back(all[f.n]);
        }
    }
    std::vector<std::vector<double>> P(umax + 1, std::vector<double>((size_t)nchi * nfew * width, 0.)); // [u][t][node][slot][channel]
    {
        std::vector<double> chi((umax + 1) * nr * nchi);
        for (int u = 0; u <= umax; u++)
            for (int i = 0; i < nr; i++)
                oscillator(nchi - 1, u, rule.x[i], 2. * nu, &chi[(u * nr + i) * nchi]);
        for (const RelativeTerm& term : terms) {
            const shifted::Function &fa = functions[term.a], &fb = functions[term.b];
            for (int t = 0; 2 * t + term.u <= fa.degree() + fb.degree(); t++) {
                double c = 0.;
                for (int i = 0; i < nr; i++)
                    c += rule.w[i] * chi[(term.u * nr + i) * nchi + t] * R[term.a][i] * R[term.b][i];
                for (int node = 0; node < nfew; node++) {
                    double* out = &P[term.u][((size_t)t * nfew + node) * width];
                    const double* in = &term.v[node * WIDTH];
                    for (int e = 0; e < width; e++)
                        out[e] += c * in[e];
                }
            }
        }
    }
    const CorrelationProducts correlations(s, relative_degree, refine);
    const int COMBINATIONS = ANGULAR + CHANNELS; // the last four: 1, 0, 0, 0
    std::vector<double> products(nrho * COMBINATIONS, 0.), chi((size_t)(umax + 1) * nrho * nchi);
    for (int i = 0; i < nrho; i++) {
        const double r = rules.kappa.x[i];
        const std::array<double, 3> f = correlations.functions(r);
        CorrelationProducts::products(f, f, 0.5, 0.5, &products[i * COMBINATIONS]);
        products[i * COMBINATIONS + ANGULAR] = 1.;
        for (int u = 0; u <= umax; u++) {
            double* c = &chi[((size_t)u * nrho + i) * nchi];
            oscillator(nchi - 1, u, r, 2. * nu, c);
            for (int t = 0; t < nchi; t++)
                c[t] = std::fabs(c[t]) < NEGLIGIBLE ? 0. : c[t] * rules.kappa.w[i] * r * r;
        }
    }
#pragma omp parallel
    {
        std::vector<std::vector<double>> j;
        std::vector<double> weights(nchi * nrho), p(width);
#pragma omp for schedule(dynamic, 4)
        for (int ix = 0; ix < nx; ix++) {
            const Interpolation::Weights at = nested.weights(rules.x.x[ix]);
            bessel_table(umax, rules.x.x[ix] * M_SQRT1_2, rules.kappa.x, j);
            double* f = &F[(size_t)ix * PARTS * CHANNELS];
            for (int u = 0; u <= umax; u++) {
                const int number = (relative_degree - u) / 2 + 1; // values of t
                if (relative_degree < u)
                    break;
                for (int i = 0; i < nrho; i++)
                    for (int t = 0; t < number; t++)
                        weights[t * nrho + i] = chi[((size_t)u * nrho + i) * nchi + t] * j[u][i];
                for (int t = 0; t < number; t++) {
                    std::fill(p.begin(), p.end(), 0.);
                    for (int node = 0; node < nfew; node++) {
                        const double c = at[u & 1][nfew - 1][node], *in = &P[u][((size_t)t * nfew + node) * width];
                        for (int e = 0; e < width; e++)
                            p[e] += c * in[e];
                    }
                    Four sum[3];
                    product_sum<3, 1>(nrho, &weights[t * nrho], nrho, products.data(), sum);
                    *four(f) += sum[2][0] * *four(p.data());
                    add_columns(0, reinterpret_cast<const double*>(sum), four(p.data()), four(f + CHANNELS));
                }
            }
        }
    }
}

} // namespace

OneBodyDensity::OneBodyDensity(const ProjectedLinks& links, const options::Settings& s, double nu, const std::vector<double>& p, const StateSelection& selection, double refine, Space space, int A)
    : mf(p.size()), corr(p.size()) {
    if (p.empty())
        return;
    using namespace shifted;
    typedef ProjectedLinks::State State;
    const bool momentum = space == Space::Momentum;
    const std::vector<State>& states = links.states();
    const ProjectedLinks::Links list = links.links();
    const double start = omp_get_wtime();

    // --- the states as products of few relative functions and few c.m. states
    struct Part {
        int function, type;
        double factor;
    };
    std::map<shifted::Function, int> known_function;
    std::vector<shifted::Function> functions;
    std::map<std::array<int, 2>, int> known_centre;
    std::vector<std::array<int, 2>> centres; // N L
    std::vector<int> centre_of;
    std::vector<std::vector<Part>> waves(states.size());
    int quanta = 0;
    for (size_t i = 0; i < states.size(); i++) {
        const State& a = states[i];
        const int plain = position(known_function, functions, shifted::Function{a.n, a.l, a.l, 0});
        waves[i].push_back({plain, 0, 1.});
        if (s.corr.spinisospin)
            waves[i].push_back({plain, 2, (4. * a.S - 3.) * (4. * a.T - 3.)});
        for (int lp = a.l < 2 ? a.l : a.l - 2; lp <= a.l + 2 && s.corr.tensor; lp += 2) {
            double factor = 0.;
            if (tensor_me(lp, a.l, a.S, a.j, a.T, factor) && factor != 0.)
                waves[i].push_back({position(known_function, functions, shifted::Function{a.n, a.l, lp, 1}), 1, factor});
        }
        centre_of.push_back(position(known_centre, centres, {{a.N, a.L}}));
        quanta = std::max(quanta, 2 * a.n + a.l + 2 * a.N + a.L);
    }
    std::map<shifted::Function, int> known_new;
    std::vector<shifted::Function> oscillators; // R_n'l'
    std::vector<std::vector<std::pair<int, double>>> expansion;
    for (const shifted::Function& f : functions) {
        expansion.push_back({});
        const std::vector<double> c = f.tensor ? tensor_expansion(f, nu) : std::vector<double>(1, 1.);
        for (size_t n = 0; n < c.size(); n++)
            if (std::fabs(c[n]) * (f.tensor ? nu : 1.) > 1e-13)
                expansion.back().push_back({position(known_new, oscillators, shifted::Function{f.tensor ? (int)n : f.n, f.lp, f.lp, 0}), c[n]});
    }
    int degree = 0, relative_degree = 0, centre_degree = 0, lmax = 0, largest = 0; // quanta of bra and ket together
#pragma omp parallel for schedule(static) reduction(max : degree, relative_degree, centre_degree, lmax, largest)
    for (size_t i = 0; i < list.size(); i++) {
        const ProjectedLinks::Link link = list[i];
        const State &a = states[link.a], &b = states[link.b];
        if (selection.weight(a, b) == 0.)
            continue;
        const int cm = 2 * (a.N + b.N) + a.L + b.L, rel = 2 * (a.n + b.n) + a.l + b.l + (s.corr.tensor ? 4 : 0);
        degree = std::max(degree, cm + rel);
        relative_degree = std::max(relative_degree, rel);
        centre_degree = std::max(centre_degree, cm);
        lmax = std::max({lmax, a.l + (s.corr.tensor ? 2 : 0), b.l + (s.corr.tensor ? 2 : 0)});
        largest = std::max(largest, std::min(a.L + b.L, a.j + b.j));
    }

    /*
     * --- F(x) = sum over the links and u of strength * E^u(x) D^u(x), with the c.m. and the relative integral of j_u. Everything except the correlation functions
     * is a polynomial times a Gaussian in x and needed at a few nodes: E^u for the density (exp(-nu x^2/8), nu in the space of the variable); for the
     * momentum distribution also the products of the relative functions, with the same nested nodes as in WignerDensity.
     */
    const double variable_nu = momentum ? nu : 1. / nu; // oscillator parameter of the functions of p or r
    const double gauss = momentum ? nu : 0.5 * variable_nu;
    const int nfew = (momentum ? degree : centre_degree) / 2 + 1;
    const Interpolation nested(oscillator_rule(nfew + 1, 0.5 * gauss).x, nfew, gauss);
    // without the motion of the nucleus exp(-nu x^2/8 (1-2/A)) limits x; for A = 2 only the relative wave function does
    const double stretch = A > 0 ? std::min(4., 1. / std::sqrt(std::max(1. - 2. / A, 1e-3))) : 1.;
    const Rules rules(variable_nu, quanta, p, refine, stretch);
    const size_t nc = centres.size(), nK = rules.K.x.size();
    std::vector<std::vector<double>> centre_waves(nc);
    {
        const WavefunctionP wf(s.central, nu);
        for (size_t c = 0; c < nc; c++)
            for (double q : rules.K.x)
                centre_waves[c].push_back(momentum ? wf.bare.get(centres[c][0], centres[c][1], centres[c][1], q) : uncorrelatedradialwf(centres[c][0], centres[c][1], q, nu));
    }
    std::vector<std::vector<std::vector<double>>> jcm(nfew); // [node][u][K]
    for (int i = 0; i < nfew; i++) {
        bessel_table(largest, nested.nodes[i] * M_SQRT1_2, rules.K.x, jcm[i]);
        for (auto& j : jcm[i])
            for (size_t k = 0; k < nK; k++)
                j[k] *= rules.K.w[k] * rules.K.x[k] * rules.K.x[k];
    }
    std::vector<RelativeTerm> terms;
    size_t unmerged = 0;
    for (int u = 0; u <= largest; u++) { // the strengths of one u at a time
        std::vector<double> E(nc * nc * nfew, 0.); // [c.m. states][node]
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t a = 0; a < nc; a++)
            for (size_t b = 0; b < nc; b++) {
                const int La = centres[a][1], Lb = centres[b][1];
                if (u >= std::abs(La - Lb) && u <= La + Lb && !((u + La + Lb) & 1))
                    for (int i = 0; i < nfew; i++)
                        E[(a * nc + b) * nfew + i] = dot3(centre_waves[a], centre_waves[b], jcm[i][u]);
            }
        std::vector<RelativeTerm> found;
#pragma omp parallel
        {
            std::vector<RelativeTerm> own;
            FlatKeyMap<int> known;
            FlatKeyMap<int> known_angular; // place in the next list of the values for all J of the link, which the key determines
            std::vector<double> angular_values;
            struct Projected { // sum over J for l' of bra and ket
                int la, lb;
                IsoMatrixElement strength;
            };
            std::vector<Projected> projected;
#pragma omp for schedule(static)
            for (size_t i = 0; i < list.size(); i++) {
                const ProjectedLinks::Link link = list[i];
                const State &a = states[link.a], &b = states[link.b];
                // u has the parity of la+lb and of L_a+L_b; it is odd for T_a != T_b, where proton and neutron have opposite signs
                if (((u + a.L + b.L) & 1) || u < std::abs(a.L - b.L) || u > std::min(a.L + b.L, a.j + b.j))
                    continue;
                const double order = (link.a == link.b ? 1. : 2.) * selection.weight(a, b); // (a,b) and (b,a)
                if (order == 0.)
                    continue;
                projected.clear();
                const double* centre = &E[(centre_of[link.a] * nc + centre_of[link.b]) * nfew];
                for (const Part& wa : waves[link.a]) {
                    for (const Part& wb : waves[link.b]) {
                        const shifted::Function &fa = functions[wa.function], &fb = functions[wb.function];
                        const int la = fa.lp, lb = fb.lp;
                        if (u < std::abs(la - lb) || u > la + lb)
                            continue;
                        auto same = std::find_if(projected.begin(), projected.end(), [&](const Projected& q) { return q.la == la && q.lb == lb; });
                        if (same == projected.end()) {
                            // exp(ix.K/sqrt2) exp(ix.kappa/sqrt2) averaged over the directions of x: sum_u (-1)^u (2u+1) j_u j_u P_u
                            unsigned long long key = 0;
                            for (int number : {a.S, la, a.j, a.L, lb, b.j, b.L})
                                key = key * 256 + number;
                            const int* place = known_angular.find(key);
                            const int first = place ? *place : known_angular.insert(key, (int)angular_values.size());
                            if (!place)
                                for (size_t k = 0; k < link.s.size(); k++)
                                    angular_values.push_back(angular(u, a.S, la, a.j, a.L, lb, b.j, b.L, link.Jmin + (int)k));
                            projected.push_back({la, lb, {}});
                            same = projected.end() - 1;
                            for (size_t k = 0; k < link.s.size(); k++)
                                same->strength += link.s[k] * angular_values[first + k];
                        }
                        const IsoMatrixElement& strength = same->strength;
                        if (std::fabs(strength.pp_res) < 1e-14 && std::fabs(strength.nn_res) < 1e-14 && std::fabs(strength.np_p_res) < 1e-14)
                            continue;
                        double weight = (u & 1 ? -order : order) * wa.factor * wb.factor;
                        if (!momentum && ((la + a.L - lb - b.L) / 2) & 1)
                            weight = -weight; // angular() has the phases i^(la+La-lb-Lb) of the momentum space functions
                        const double v[CHANNELS] = {weight * strength.pp_res, weight * strength.nn_res, weight * strength.np_p_res, (u & 1 ? -weight : weight) * strength.np_p_res};
                        const unsigned long long key = (unsigned long long)wa.function * functions.size() + wb.function;
                        const std::vector<int>& columns = types(fa.tensor, fb.tensor);
                        const int* place = known.find(key);
                        const int number = place ? *place : known.insert(key, (int)own.size());
                        if (!place)
                            own.push_back({wa.function, wb.function, u, std::vector<double>(columns.size() * nfew * CHANNELS, 0.)});
                        const int column = std::find(columns.begin(), columns.end(), wa.type * TYPES + wb.type) - columns.begin();
                        Four* out = four(&own[number].v[(size_t)column * nfew * CHANNELS]);
                        const Four value = *four(v);
                        for (int node = 0; node < nfew; node++)
                            out[node] += centre[node] * value;
                    }
                }
            }
#pragma omp critical(one_body_density)
            for (RelativeTerm& t : own)
                found.push_back(std::move(t));
        }
        if (found.empty())
            continue;
        umax = u;
        unmerged += found.size();
        merge_terms(functions, expansion, found, nfew, terms);
    }
    const double t1 = omp_get_wtime();
    const int nx = rules.x.x.size();
    std::vector<double> F(nx * PARTS * CHANNELS, 0.);
    if (momentum)
        momentum_integrals(s, nu, oscillators, terms, nested, rules.x, degree, relative_degree, lmax, refine, F);
    else
        density_integrals(s, nu, oscillators, terms, nested, rules, relative_degree, refine, F);
    logger::debug() << "[OneBodyDensity] " << terms.size() << " relative pairs (from " << unmerged << "), " << nc << " c.m. functions, u <= " << umax << ", nodes " << nfew << " / " << nx
                    << " (x), strengths " << t1 - start << " s, integrals " << omp_get_wtime() - t1 << " s" << std::endl;

    if (A > 0)
        for (int ix = 0; ix < nx; ix++) {
            const double factor = std::exp(variable_nu * rules.x.x[ix] * rules.x.x[ix] / (4. * A));
            for (int i = 0; i < PARTS * CHANNELS; i++)
                F[ix * PARTS * CHANNELS + i] *= factor;
        }
    fourier_transform(rules.x, A > 0 ? variable_nu * (1. - 1. / A) : variable_nu, quanta, p, F, CHANNELS, [&](size_t ip, const std::vector<double>& sum) {
        mf[ip] = to_matrix_element(&sum[0]);
        for (int part = 0; part < TERMS; part++)
            corr[ip][part] = to_matrix_element(&sum[(part + 1) * CHANNELS]);
    });
}

double ShellPart::Terms::corr() const {
    double sum = 0.;
    for (double t : terms)
        sum += t;
    return sum;
}

void ShellPart::Terms::scale(double mean_field, double correlated) {
    mf *= mean_field;
    for (double& t : terms)
        t *= correlated;
}

namespace {

/// All links with the same radial functions and multipole, with strengths for every pair of shells
struct ShellEntry {
    /// The pairs of shells with the same oscillator energy: only their states are linked
    struct Block {
        int first;                                               ///< index of the first pair of shells
        std::vector<std::pair<int, std::vector<double>>> centre; ///< c.m. pair, strengths [S*number of pairs in the block + pair]
    };
    std::array<int, 3> key; ///< functions of a and b, u
    std::vector<Block> blocks;
};

} // namespace

ShellPairDensity::ShellPairDensity(const std::vector<ShellPair>& pairs, const std::string& mosh_path, const options::Settings& s, double nu, const std::vector<double>& p, double cut,
                                   const StateSelection& selection, double refine, int A) {
    if (pairs.empty())
        return;
    typedef ProjectedLinks::State State;
    /*
     * The states of the pairs, those with the same energy next to each other. With the motion of the nucleus pp, nn and np pairs in the same shells have the same state, and
     * the order of the shells is only a sign: one state for i <= j. Without it the states depend on the kind of nucleons and contain the weights.
     */
    std::unique_ptr<PairsAtRest> rest;
    if (A > 0)
        rest = std::make_unique<PairsAtRest>(pairs, A, mosh_path);
    struct Item {
        int i1, i2;
        const std::vector<double>* overlaps; ///< if they are known already
    };
    std::map<int, std::vector<Item>> by_energy;
    std::map<std::array<int, 3>, std::pair<int, int>> item_of; // [channel, i1, i2] energy and position there
    {
        std::map<std::array<int, 2>, std::pair<int, int>> seen;
        for (size_t i = 0; i < pairs.size(); i++) {
            const ShellPair& pair = pairs[i];
            const Shell &a = Shell::shells[pair.i1], &b = Shell::shells[pair.i2];
            const int E = 2 * a.getN() + a.getL() + 2 * b.getN() + b.getL();
            std::vector<Item>& items = by_energy[E];
            if (!rest) {
                const std::array<int, 2> key = {{std::min(pair.i1, pair.i2), std::max(pair.i1, pair.i2)}};
                const auto found = seen.insert({key, {E, (int)items.size()}});
                if (found.second)
                    items.push_back({key[0], key[1], nullptr});
                for (int channel = 0; channel < CHANNELS; channel++)
                    item_of[{{channel, pair.i1, pair.i2}}] = found.first->second;
                continue;
            }
            const std::vector<double>*known[3] = {&rest->overlaps(PairsAtRest::PP, i), &rest->overlaps(PairsAtRest::NN, i), &rest->overlaps(PairsAtRest::NP, i)};
            for (int type = 0; type < 3; type++) {
                if (known[type]->empty())
                    continue;
                if (type == 1 && *known[0] == *known[1]) { // N = Z
                    item_of[{{1, pair.i1, pair.i2}}] = item_of.at({{0, pair.i1, pair.i2}});
                    continue;
                }
                for (int channel = type; channel < (type == 2 ? CHANNELS : type + 1); channel++)
                    item_of[{{channel, pair.i1, pair.i2}}] = {E, (int)items.size()};
                items.push_back({pair.i1, pair.i2, known[type]});
            }
        }
    }
    std::vector<EnergyShell> energies;
    std::vector<State> states;
    for (const auto& entry : by_energy) {
        energies.push_back(EnergyShell(entry.first));
        states.insert(states.end(), energies.back().states.begin(), energies.back().states.end());
    }
    std::vector<double> momenta = p;
    momenta.push_back(cut);
    Basis basis(states, s, nu, momenta, refine, Space::Momentum, A);

    // strengths, as in OneBodyDensity but for every pair of shells and S
    std::map<int, int> first_of; // number of the first pair of shells with this energy
    int npair = 0;
    std::map<std::array<int, 3>, std::vector<ShellEntry::Block>> total;
    int umax = 0, offset = 0;
    size_t ie = 0;
    for (const auto& by : by_energy) {
        const EnergyShell& energy = energies[ie++];
        const std::vector<Item>& shells = by.second;
        const int first = npair, count = shells.size(), n = energy.states.size();
        std::vector<std::vector<double>> R(count);
        first_of[by.first] = first;
        npair += count;
#pragma omp parallel for schedule(dynamic, 1)
        for (int k = 0; k < count; k++)
            R[k] = shells[k].overlaps ? *shells[k].overlaps : pair_overlaps(energy, Shell::shells[shells[k].i1], Shell::shells[shells[k].i2], mosh_path);

        struct Pair {
            int a, b, centre;
        };
        std::vector<Pair> links;
        for (int a = 0; a < n; a++)
            for (int b = a; b < n; b++) {
                const State &sa = energy.states[a], &sb = energy.states[b];
                if (sa.S == sb.S && std::max(std::abs(sa.j - sa.L), std::abs(sb.j - sb.L)) <= std::min(sa.j + sa.L, sb.j + sb.L) && selection.weight(sa, sb) != 0.)
                    links.push_back({a, b, basis.centre_pair(offset + a, offset + b)});
            }
        typedef std::map<std::array<int, 4>, std::vector<double>> Sums; // functions of a and b, u, c.m. pair
        Sums sums;
#pragma omp parallel
        {
            Sums own;
            std::map<std::array<int, 8>, std::vector<double>> known_angular;
            std::vector<double> products, v(count);
            int largest = 0;
#pragma omp for schedule(static)
            for (size_t i = 0; i < links.size(); i++) {
                const State &a = energy.states[links[i].a], &b = energy.states[links[i].b];
                const int Ja = std::abs(a.j - a.L), Jb = std::abs(b.j - b.L), Jmin = std::max(Ja, Jb), nJ = std::min(a.j + a.L, b.j + b.L) - Jmin + 1;
                products.assign(nJ * count, 0.);
                double size = 0.;
                for (int J = 0; J < nJ; J++)
                    for (int k = 0; k < count; k++) {
                        products[J * count + k] = (2. * (J + Jmin) + 1.) * R[k][energy.offset[links[i].a] + J + Jmin - Ja] * R[k][energy.offset[links[i].b] + J + Jmin - Jb];
                        size = std::max(size, std::fabs(products[J * count + k]));
                    }
                if (size < 1e-15)
                    continue;
                const double order = (links[i].a == links[i].b ? 1. : 2.) * selection.weight(a, b); // (a,b) and (b,a)
                for (const Wave& wa : basis.waves[offset + links[i].a])
                    for (const Wave& wb : basis.waves[offset + links[i].b]) {
                        const int la = basis.labels[wa.function][3], lb = basis.labels[wb.function][3];
                        const bool swapped = basis.labels[wa.function] > basis.labels[wb.function];
                        for (int u = std::max(std::abs(la - lb), std::abs(a.L - b.L)); u <= std::min({la + lb, a.L + b.L, a.j + b.j}); u += 2) {
                            std::vector<double>& factors = known_angular[{{u, a.S, la, a.j, a.L, lb, b.j, b.L}}];
                            while ((int)factors.size() < nJ)
                                factors.push_back(angular(u, a.S, la, a.j, a.L, lb, b.j, b.L, Jmin + (int)factors.size()));
                            std::fill(v.begin(), v.end(), 0.);
                            for (int J = 0; J < nJ; J++)
                                for (int k = 0; k < count; k++)
                                    v[k] += products[J * count + k] * factors[J];
                            if (std::all_of(v.begin(), v.end(), [](double y) { return std::fabs(y) < 1e-15; }))
                                continue;
                            std::vector<double>& sum = own[{{swapped ? wb.function : wa.function, swapped ? wa.function : wb.function, u, links[i].centre}}];
                            sum.resize(2 * count, 0.);
                            const double weight = (u & 1 ? -order : order) * wa.factor * wb.factor;
                            for (int k = 0; k < count; k++)
                                sum[a.S * count + k] += weight * v[k];
                            largest = std::max(largest, u);
                        }
                    }
            }
#pragma omp critical(shell_pair_density)
            {
                umax = std::max(umax, largest);
                for (auto& sum : own) {
                    std::vector<double>& target = sums[sum.first];
                    if (target.empty())
                        target.swap(sum.second);
                    else
                        for (size_t k = 0; k < target.size(); k++)
                            target[k] += sum.second[k];
                }
            }
        }
        for (auto& sum : sums) {
            std::vector<ShellEntry::Block>& blocks = total[{{sum.first[0], sum.first[1], sum.first[2]}}];
            if (blocks.empty() || blocks.back().first != first)
                blocks.push_back({first, {}});
            blocks.back().centre.push_back({sum.first[3], std::move(sum.second)});
        }
        offset += n;
    }
    std::vector<ShellEntry> entries;
    for (auto& entry : total)
        entries.push_back({entry.first, std::move(entry.second)});
    total.clear();

    const size_t M = ISOSPINS * npair, centres = basis.centre_pairs().size();
    const int nx = basis.x.x.size();
    logger::debug() << "[ShellPairDensity] " << npair << " pairs of shells, " << entries.size() << " relative integrals and " << centres << " c.m. pairs, u <= " << umax << std::endl;

    // adds one entry to F [part*M + isospin*npair + pair], with the c.m. integrals E of all c.m. pairs
    const auto accumulate = [&](const ShellEntry& entry, const Function& fa, const Function& fb, const std::vector<double>& weights, const double* E, double* F) {
        const SpinFactors spin(fa.q[2], fb.q[2]);
        double D[PARTS][2] = {};
        relative_integrals(fa, fb, weights, [&](int part, double value, Factor factor) {
            for (int S = 0; S <= 1; S++)
                D[part][S] += value * spin.g[S][factor];
        });
        std::vector<double> e;
        for (const ShellEntry::Block& block : entry.blocks) {
            e.assign(block.centre[0].second.size(), 0.);
            for (const auto& c : block.centre) {
                const double integral = E[c.first];
                for (size_t k = 0; k < e.size(); k++)
                    e[k] += c.second[k] * integral;
            }
            const size_t count = e.size() / 2;
            for (int part = 0; part < PARTS; part++)
                for (int S = 0; S <= 1; S++) {
                    if (D[part][S] == 0.)
                        continue;
                    double* target = F + part * M + spin.isospin[S] * npair + block.first;
                    for (size_t k = 0; k < count; k++)
                        target[k] += D[part][S] * e[S * count + k];
                }
        }
    };

    std::vector<double> F(nx * PARTS * M, 0.);
#pragma omp parallel
    {
        std::vector<std::vector<double>> jrel;
        std::vector<double> E;
#pragma omp for schedule(dynamic, 1)
        for (int ix = 0; ix < nx; ix++) {
            basis.centre_integrals(ix, umax, jrel, E);
            for (const ShellEntry& entry : entries)
                accumulate(entry, basis.functions[entry.key[0]], basis.functions[entry.key[1]], jrel[entry.key[2]], &E[entry.key[2] * centres], &F[ix * PARTS * M]);
        }
    }

    /*
     * The norm is F(0). There j_u(0) = 0 except for u = 0, the c.m. integral is 1 or 0, and the relative one is done over r instead of the momentum:
     * the rule in kappa ends at the largest momentum of n(p), which would cut off the tail.
     */
    std::vector<double> F0(PARTS * M, 0.);
    {
        const Nodes r = gauss_legendre((int)(120 * refine), 0., refine * (std::sqrt(2. * by_energy.rbegin()->first + 3.) + 7.) / std::sqrt(nu));
        double (*const central)(double) = s.hard() ? min_central_fit_Hard : min_central_fit_VMC;
        std::vector<Function> functions(basis.labels.size());
        for (size_t i = 0; i < functions.size(); i++) {
            const std::array<int, 4>& q = functions[i].q = basis.labels[i];
            for (double x : r.x) {
                const double wave = uncorrelatedradialwf(q[1], q[2], x, nu);
                if (q[0]) {
                    functions[i].f[0].push_back(wave * tensor_fit(x));
                } else {
                    functions[i].f[0].push_back(wave);
                    functions[i].f[1].push_back(s.corr.central ? wave * central(x) : 0.); // includes the minus sign of -g_c
                    functions[i].f[2].push_back(s.corr.spinisospin ? wave * spinisospin_fit(x) : 0.);
                }
            }
        }
        std::vector<double> weights, E;
        for (size_t i = 0; i < r.x.size(); i++)
            weights.push_back(r.w[i] * r.x[i] * r.x[i]);
        for (const auto& c : basis.centre_pairs())
            E.push_back(c[0] == c[1] ? 1. : 0.);
        for (const ShellEntry& entry : entries)
            if (entry.key[2] == 0)
                accumulate(entry, functions[entry.key[0]], functions[entry.key[1]], weights, E.data(), F0.data());
    }
    // the integral up to the cut follows from that of p^2 j0(px), which is cut^2 j1(cut x)/x; factors as in Basis::transform()
    std::vector<double> above(PARTS * M);
    for (size_t i = 0; i < above.size(); i++)
        above[i] = F0[i] *= 2.;
    for (int ix = 0; ix < nx; ix++) {
        const double weight = 4. / M_PI * basis.x.w[ix] * basis.x.x[ix] * cut * cut * sph_bessel_jl(1, cut * basis.x.x[ix]);
        for (size_t i = 0; i < above.size(); i++)
            above[i] -= weight * F[ix * PARTS * M + i];
    }

    // the channels: occupation times the isospin factors <1/2 t1 1/2 t2|T MT> <1/2 t1 1/2 t2|T' MT> (np: projected on the proton or on the neutron)
    std::vector<std::array<double, ISOSPINS>> factors; // of every part
    const auto combine = [&](size_t i, const std::vector<double>& values) {
        const std::pair<int, int>& item = item_of.at({{list[i].channel, list[i].i1, list[i].i2}});
        const size_t k = first_of.at(item.first) + item.second;
        std::array<double, PARTS> sum{};
        for (int part = 0; part < PARTS; part++)
            for (int t = 0; t < ISOSPINS; t++)
                sum[part] += factors[i][t] * values[part * M + t * npair + k];
        ShellPart::Terms result;
        result.mf = sum[0];
        std::copy(sum.begin() + 1, sum.end(), result.terms.begin());
        return result;
    };
    for (int channel = 0; channel < CHANNELS; channel++)
        for (size_t ipair = 0; ipair < pairs.size(); ipair++) {
            const ShellPair& pair = pairs[ipair];
            const double w = channel == 0 ? pair.pp : channel == 1 ? pair.nn
                                                                   : pair.np;
            if (!(w > 0.))
                continue;
            const double q1 = Shell::shells[pair.i1].getTwo_j() + 1., q2 = Shell::shells[pair.i2].getTwo_j() + 1.;
            const bool like = channel < 2;
            const double sign = (channel == 2) == (rest || pair.i1 <= pair.i2) ? -1. : 1.; // proton or neutron, and which of them is in the first shell
            const double occupied = rest ? 1. : w;
            if (like)
                factors.push_back({{occupied, 0., 0.}});
            else
                factors.push_back({{0.25 * occupied, 0.25 * occupied, 0.25 * occupied * sign}});
            ShellPart part{};
            part.channel = channel;
            part.i1 = pair.i1;
            part.i2 = pair.i2;
            part.pairs = rest ? rest->number(PairsAtRest::Type(std::min(channel, 2)), ipair) : w * q1 * (like && pair.i1 == pair.i2 ? q2 - 1. : q2);
            part.n.resize(p.size());
            list.push_back(part);
            list.back().norm = combine(list.size() - 1, F0);
            list.back().high = combine(list.size() - 1, above);
        }
    basis.transform(p, F, M, [&](size_t ip, const std::vector<double>& values) {
        for (size_t i = 0; i < list.size(); i++)
            list[i].n[ip] = combine(i, values);
    });
}

} // namespace lca
