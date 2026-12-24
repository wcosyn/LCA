#include "one_body_density.h"
#include "correlation_functions.h"
#include "log.h"
#include "pair_waves.h"
#include "shell.h"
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

/// All links with the same radial functions, for one multipole u: their c.m. pairs with the strengths. A tensor function comes last.
struct Entry {
    const Function *a, *b;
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

/// A pair state after the correlation operator
struct Wave {
    int function;  ///< index of the radial function
    double factor; ///< matrix element of the tensor operator, 1 without it
};

/// The relative functions and the c.m. states of a list of pair states, with the integration rules and the integrals that do not depend on the strengths
class Basis {
public:
    /// Arguments as OneBodyDensity. For the density kappa, K are the positions, and everything that depends on nu alone has 1/nu
    Basis(const std::vector<ProjectedLinks::State>& states, const options::Settings& s, double nu, const std::vector<double>& p, double refine, Space space = Space::Momentum);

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
    /// @return the largest multipole of the c.m. pairs
    int largest_multipole() const;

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
};

Basis::Basis(const std::vector<ProjectedLinks::State>& states, const options::Settings& s, double nu, const std::vector<double>& p, double refine, Space space)
    : waves(states.size()), settings(s), nu(space == Space::Momentum ? nu : 1. / nu) {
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

    /*
     * Rules. The c.m. functions limit K, and with sqrt(2) p1 = K+kappa also kappa. E(x) is a polynomial times exp(-nu x^2/8), which limits x. The
     * number of nodes follows from the largest frequency of the integrand.
     */
    const double root = std::sqrt(this->nu), pmax = *std::max_element(p.begin(), p.end()), size = std::sqrt(2. * quanta + 3.);
    const double xmax = refine * (16. + 0.5 * quanta) / root;
    const double kappamax = M_SQRT2 * pmax + refine * root * (size + 6.) + 2., Kmax = refine * root * (size + 7.);
    const auto count = [&](double phase, int least) { return (int)(refine * (0.6 * phase + least)); };
    x = gauss_legendre(count(xmax * (pmax + (kappamax + Kmax) * M_SQRT1_2), 40), 0., xmax);
    kappa = gauss_legendre(count(kappamax * xmax * M_SQRT1_2, 60), 0., kappamax);
    K = gauss_legendre(count(Kmax * xmax * M_SQRT1_2, 40), 0., Kmax);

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
    for (size_t c = 0; c < centre.size(); c++)
        for (double q : K.x)
            centre_waves[c].push_back(wf.bare.get(centre[c][0], centre[c][1], centre[c][1], q));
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

int Basis::largest_multipole() const {
    int largest = 0;
    for (const auto& c : pairs)
        largest = std::max(largest, centre[c[0]][1] + centre[c[1]][1]);
    return largest;
}

template <class Store>
void Basis::transform(const std::vector<double>& p, const std::vector<double>& F, size_t M, Store store) const {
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

} // namespace

OneBodyDensity::OneBodyDensity(const ProjectedLinks& links, const options::Settings& s, double nu, const std::vector<double>& p, const StateSelection& selection, double refine, Space space)
    : mf(p.size()), corr(p.size()) {
    if (p.empty())
        return;
    typedef ProjectedLinks::State State;
    const std::vector<State>& states = links.states();
    Basis basis(states, s, nu, p, refine, space); // the states are products of few relative functions and few c.m. states
    const std::vector<std::vector<Wave>>& waves = basis.waves;
    const std::vector<std::array<int, 4>>& labels = basis.labels;

    const ProjectedLinks::Links list = links.links();
    std::vector<int> pair_of(list.size()); // c.m. pair of every link
    int largest_j = 0;
    for (size_t i = 0; i < list.size(); i++) {
        const ProjectedLinks::Link link = list[i];
        pair_of[i] = basis.centre_pair(link.a, link.b);
        largest_j = std::max(largest_j, states[link.a].j + states[link.b].j);
    }
    const size_t pairs = basis.centre_pairs().size();
    const int nx = basis.x.x.size(), largest = std::min(basis.largest_multipole(), largest_j);
    std::vector<std::vector<std::vector<double>>> jrel(nx), jcm(nx); // [ix][u][node]
#pragma omp parallel for schedule(dynamic, 1)
    for (int ix = 0; ix < nx; ix++)
        basis.bessel(ix, largest, jrel[ix], jcm[ix]);

    // F(x) for every channel and part: a sum of independent terms in u. Only the strengths of one u are in memory (Woods-Saxon functions have millions of them).
    std::vector<double> F(nx * PARTS * CHANNELS, 0.);
    size_t integrals = 0;
    for (int u = 0; u <= largest; u++) {
        // the strengths, summed over all links with the same radial integrals
        typedef std::map<std::array<int, 2>, std::map<int, Strength>> Sums; // functions of a and b -> c.m. pair
        Sums total;
#pragma omp parallel
        {
            Sums sums;
            std::map<std::array<int, 7>, std::vector<double>> known_angular; // for all J of the link, which the key determines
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
                for (const Wave& wa : waves[link.a]) {
                    for (const Wave& wb : waves[link.b]) {
                        const int la = labels[wa.function][3], lb = labels[wb.function][3];
                        if (u < std::abs(la - lb) || u > la + lb)
                            continue;
                        const bool swapped = labels[wa.function] > labels[wb.function]; // the integrals are symmetric, so are the strengths
                        // exp(ix.K/sqrt2) exp(ix.kappa/sqrt2) averaged over the directions of x: sum_u (-1)^u (2u+1) j_u j_u P_u
                        std::vector<double>& factors = known_angular[{{a.S, la, a.j, a.L, lb, b.j, b.L}}];
                        while (factors.size() < link.s.size())
                            factors.push_back(angular(u, a.S, la, a.j, a.L, lb, b.j, b.L, link.Jmin + (int)factors.size()));
                        IsoMatrixElement strength;
                        for (size_t k = 0; k < link.s.size(); k++)
                            strength += link.s[k] * factors[k];
                        const double v[3] = {strength.pp_res, strength.nn_res, strength.np_p_res};
                        if (std::all_of(v, v + 3, [](double y) { return std::fabs(y) < 1e-14; }))
                            continue;
                        Strength& sum = sums[{{swapped ? wb.function : wa.function, swapped ? wa.function : wb.function}}].insert({pair_of[i], Strength{}}).first->second;
                        double weight = (u & 1 ? -order : order) * wa.factor * wb.factor;
                        if (space == Space::Coordinate && ((la + a.L - lb - b.L) / 2) & 1)
                            weight = -weight; // angular() has the phases i^(la+La-lb-Lb) of the momentum space functions
                        for (int c = 0; c < 3; c++)
                            sum[a.S * 3 + c] += weight * v[c];
                    }
                }
            }
#pragma omp critical(one_body_density)
            for (auto& sum : sums) {
                std::map<int, Strength>& target = total[sum.first];
                if (target.empty()) {
                    target.swap(sum.second);
                    continue;
                }
                for (const auto& c : sum.second) {
                    Strength& value = target.insert({c.first, Strength{}}).first->second;
                    for (size_t f = 0; f < value.size(); f++)
                        value[f] += c.second[f];
                }
                sum.second.clear();
            }
        }
        if (total.empty())
            continue;
        umax = u;
        std::vector<Entry> entries;
        for (auto& sum : total) {
            entries.push_back({&basis.functions[sum.first[0]], &basis.functions[sum.first[1]], {sum.second.begin(), sum.second.end()}});
            sum.second.clear();
        }
        integrals += entries.size();

        const double neutron = u & 1 ? -1. : 1.; // np_n = neutron*np_p
#pragma omp parallel
        {
            std::vector<double> E(pairs);
#pragma omp for schedule(dynamic, 1)
            for (int ix = 0; ix < nx; ix++) {
                basis.centre_integrals(u, jcm[ix][u], E.data());
                for (const Entry& entry : entries) {
                    Strength e{};
                    for (const auto& c : entry.centre) {
                        const double integral = E[c.first];
#pragma omp simd
                        for (int i = 0; i < 6; i++)
                            e[i] += c.second[i] * integral;
                    }
                    const SpinFactors spin(entry.a->q[2], entry.b->q[2]);
                    relative_integrals(*entry.a, *entry.b, jrel[ix][u], [&](int part, double D, Factor factor) {
                        double* f = &F[(ix * PARTS + part) * CHANNELS];
                        for (int S = 0; S <= 1; S++) {
                            const double weight = D * spin.g[S][factor], *value = &e[S * 3];
                            f[0] += weight * value[0];
                            f[1] += weight * value[1];
                            f[2] += weight * value[2];
                            f[3] += weight * neutron * value[2];
                        }
                    });
                }
            }
        }
    }
    logger::debug() << "[OneBodyDensity] " << integrals << " relative integrals and " << pairs << " c.m. pairs, u <= " << umax << ", nodes " << nx << " (x) " << basis.kappa.x.size()
                    << " (kappa) " << basis.K.x.size() << " (K)" << std::endl;

    basis.transform(p, F, CHANNELS, [&](size_t ip, const std::vector<double>& sum) {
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
                                   const StateSelection& selection, double refine) {
    if (pairs.empty())
        return;
    typedef ProjectedLinks::State State;
    // different pairs of shells i <= j, those with the same energy next to each other
    std::map<int, std::vector<std::array<int, 2>>> by_energy;
    {
        std::map<std::array<int, 2>, bool> seen;
        for (const ShellPair& pair : pairs) {
            const std::array<int, 2> key = {{std::min(pair.i1, pair.i2), std::max(pair.i1, pair.i2)}};
            if (!seen.insert({key, true}).second)
                continue;
            const Shell &a = Shell::shells[key[0]], &b = Shell::shells[key[1]];
            by_energy[2 * a.getN() + a.getL() + 2 * b.getN() + b.getL()].push_back(key);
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
    Basis basis(states, s, nu, momenta, refine);

    // strengths, as in OneBodyDensity but for every pair of shells and S
    std::map<std::array<int, 2>, int> number; // of a pair of shells
    std::map<std::array<int, 3>, std::vector<ShellEntry::Block>> total;
    int umax = 0, offset = 0;
    size_t ie = 0;
    for (const auto& by : by_energy) {
        const EnergyShell& energy = energies[ie++];
        const std::vector<std::array<int, 2>>& shells = by.second;
        const int first = number.size(), count = shells.size(), n = energy.states.size();
        std::vector<std::vector<double>> R(count);
        for (const auto& key : shells)
            number.insert({key, (int)number.size()});
#pragma omp parallel for schedule(dynamic, 1)
        for (int k = 0; k < count; k++)
            R[k] = pair_overlaps(energy, Shell::shells[shells[k][0]], Shell::shells[shells[k][1]], mosh_path);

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

    const size_t npair = number.size(), M = ISOSPINS * npair, centres = basis.centre_pairs().size();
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
        const size_t k = number.at({{std::min(list[i].i1, list[i].i2), std::max(list[i].i1, list[i].i2)}});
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
        for (const ShellPair& pair : pairs) {
            const double w = channel == 0 ? pair.pp : channel == 1 ? pair.nn
                                                                   : pair.np;
            if (!(w > 0.))
                continue;
            const double q1 = Shell::shells[pair.i1].getTwo_j() + 1., q2 = Shell::shells[pair.i2].getTwo_j() + 1.;
            const bool like = channel < 2;
            const double sign = (channel == 2) == (pair.i1 <= pair.i2) ? -1. : 1.; // proton or neutron, and which of them is in the first shell
            if (like)
                factors.push_back({{w, 0., 0.}});
            else
                factors.push_back({{0.25 * w, 0.25 * w, 0.25 * w * sign}});
            ShellPart part;
            part.channel = channel;
            part.i1 = pair.i1;
            part.i2 = pair.i2;
            part.pairs = w * q1 * (like && pair.i1 == pair.i2 ? q2 - 1. : q2);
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
