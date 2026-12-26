#include "two_hole_density.h"

#include "correlation_functions.h"
#include "lca_error.h"
#include "mean_field.h"
#include "pair_waves.h"
#include "pairs_at_rest.h"
#include "shell.h"
#include "sphbessel.h"
#include "tensor_me.h"
#include "threej.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <tuple>

namespace lca {

namespace {

typedef std::vector<double> Values; ///< one number per point

int quanta_of(const Shell& s) { return 2 * s.getN() + s.getL(); }

/// Clebsch-Gordan coefficient <j1 m1 j2 m2|J M>, all arguments doubled (lca::clebsch is for integers)
double coupling(int j1, int m1, int j2, int m2, int J, int M) {
    const double value = std::sqrt(J + 1.) * threej::local().get(j1, j2, J, m1, m2, -M);
    return ((j1 - j2 + M) / 2) & 1 ? -value : value;
}

MeanField::Expansion oscillator_state(int n) {
    MeanField::Expansion one(n + 1, 0.);
    one[n] = 1.;
    return one;
}

/// Spherical harmonics Y_lm at phi = 0 with m >= 0, for points with cos(theta) = c and a sin(theta) = s that may be negative (phi = pi)
class Harmonics {
public:
    Harmonics(int lmax, const Values& c, const Values& s) : table((lmax + 1) * (lmax + 1), Values(c.size())) {
        for (size_t i = 0; i < c.size(); i++) {
            double diagonal = std::sqrt(1. / (4. * M_PI));
            for (int m = 0; m <= lmax; m++) {
                if (m > 0)
                    diagonal *= -std::sqrt((2. * m + 1.) / (2. * m)) * s[i];
                double before = 0., now = diagonal;
                at(m, m)[i] = now;
                for (int l = m + 1; l <= lmax; l++) {
                    const double a = std::sqrt((4. * l * l - 1.) / (l * l - m * m)), b = std::sqrt(((l - 1.) * (l - 1.) - m * m) / (4. * (l - 1.) * (l - 1.) - 1.));
                    const double next = a * (c[i] * now - b * before);
                    before = now;
                    now = next;
                    at(l, m)[i] = now;
                }
            }
        }
    }
    /// @return Y_lm at all points, for m < 0 without the factor (-1)^m
    const Values& get(int l, int m) const { return table[l * l + std::abs(m)]; }
    static double sign(int m) { return m < 0 && (m & 1) ? -1. : 1.; }

private:
    Values& at(int l, int m) { return table[l * l + m]; }
    std::vector<Values> table;
};

/// Smooth function of the relative momentum: values at equal steps and Lagrange interpolation with 8 points
class Table {
public:
    static constexpr double STEP = 0.04; ///< [fm^-1] the functions end at about 10 fm, the error is about 1e-10 of the largest value
    static size_t size(double kmax) { return size_t(kmax / STEP) + 10; }
    explicit Table(Values values) : values(std::move(values)) {}
    /// Position and weights of a point, the same for all functions
    struct Position {
        size_t first;
        std::array<double, 8> w;
        explicit Position(double k) {
            const double x = k / STEP;
            first = size_t(std::max(0., std::floor(x) - 3.));
            for (int i = 0; i < 8; i++) {
                w[i] = 1.;
                for (int j = 0; j < 8; j++)
                    if (j != i)
                        w[i] *= (x - double(first) - j) / (i - j);
            }
        }
    };
    double operator()(const Position& p) const {
        double sum = 0.;
        for (int i = 0; i < 8; i++)
            sum += p.w[i] * values[p.first + i];
        return sum;
    }

private:
    Values values;
};

/// A relative wave after the correlation operator: from the state n l S j to the orbital momentum lp
typedef std::tuple<int, int, int, int, int, bool> Wave; // n, l, S, j, lp, without the correlation operator

/// One term of a pair state: coefficient times relative function times c.m. function
struct PairTerm {
    int wave;           ///< index of the relative function
    int centre;         ///< index of the c.m. function
    int S, j, lp, L, T; ///< quantum numbers
    bool free;          ///< without the correlation operator
    int Jmin;           ///< |j-L|
    Values R;           ///< overlap with the pair of shells for J = Jmin, ... with the phase i^-(lp+L) up to a common factor
};

/// The state of the pairs of two shells that is calculated for some of the channels
struct PairState {
    size_t ipair;                 ///< index of the pair of shells
    std::array<double, 4> weight; ///< of every channel, 0: not this state
    std::vector<PairTerm> terms;
};

/// A state of the second nucleon relative to the A-2 others, with the values of its function (times the weights of the integral) at the points of the integral
struct Partner {
    int n, l, two_j;
    std::vector<std::array<Values, 2>> values; ///< [(m+j)/2][spin]
};

/// The points of a momentum p: first the wanted q, then those of the integral over the shells
struct Points {
    size_t wanted;          ///< number of the first ones
    Values h, c, s, weight; ///< momentum of the second nucleon in the functions of the shells (h, or q without the motion of the nucleus), its angle with p, weight in the integral over q or h
    Values k, ck, sk, P, cP, sP;
};

Points make_points(double p, double shift, const std::vector<double>& q, const Nodes& angle, const Nodes& radius, const Nodes& shell_angle, bool relative) {
    Points x;
    const auto add = [&](double hz, double hx, double weight, bool recoil) {
        const auto polar = [](double z, double r, Values& size, Values& c, Values& s) {
            const double length = std::hypot(z, r);
            size.push_back(length);
            c.push_back(length > 0. ? z / length : 1.);
            s.push_back(length > 0. ? r / length : 0.);
        };
        if (relative)
            polar(hz, hx, x.h, x.c, x.s);
        if (recoil)
            hz -= shift * p;
        if (!relative)
            polar(hz, hx, x.h, x.c, x.s);
        polar((p - hz) * M_SQRT1_2, -hx * M_SQRT1_2, x.k, x.ck, x.sk);
        polar((p + hz) * M_SQRT1_2, hx * M_SQRT1_2, x.P, x.cP, x.sP);
        x.weight.push_back(weight);
    };
    for (double qi : q)
        for (size_t j = 0; j < angle.x.size(); j++)
            add(qi * angle.x[j], qi * std::sqrt(1. - angle.x[j] * angle.x[j]), angle.w[j], true);
    x.wanted = x.h.size();
    for (size_t i = 0; i < radius.x.size(); i++)
        for (size_t j = 0; j < shell_angle.x.size(); j++)
            add(radius.x[i] * shell_angle.x[j], radius.x[i] * std::sqrt(1. - shell_angle.x[j] * shell_angle.x[j]), radius.w[i] * radius.x[i] * radius.x[i] * shell_angle.w[j], relative);
    return x;
}

} // namespace

TwoHoleDensity::TwoHoleDensity(const std::vector<ShellPair>& pairs, const std::string& mosh_path, const options::Settings& s, double nu, int A, const std::vector<double>& p,
                               const std::vector<double>& q, State state, int angles, const MeanField& field, double cut) {
    if (A == 1 || A == 2 || A < 0)
        throw Error("TwoHoleDensity: no A-2 system for A = " + std::to_string(A));
    if (s.cm && A == 0)
        throw Error("TwoHoleDensity: the motion of the centre of mass needs the mass number");
    if (s.cm && !field.oscillator())
        throw Error("TwoHoleDensity: the motion of the centre of mass can be removed for the oscillator only");
    const double shift = A == 0 ? 0. : 1. / (A - 1.);
    // without the motion of the nucleus the functions of the c.m. of a pair and those of the second nucleon belong to the motion relative to the A-2 others
    const double nu_centre = s.cm ? nu * (A - 2.) / A : nu, nu_shell = s.cm ? nu * (A - 2.) / (A - 1.) : nu;

    // the functions of the shells, and what the functions of a pair contain at most
    const auto expansion = [&](Species t, int i) { return field.oscillator() ? oscillator_state(Shell::shells[i].getN()) : field.expansion(t, i); };
    std::map<std::pair<int, int>, MeanField::Expansion> functions; // [species, shell]
    int highest = 0, lshell = 0;
    for (const ShellPair& pair : pairs)
        for (int type = 0; type < 3; type++) {
            if (!((type == 0 ? pair.pp : type == 1 ? pair.nn : pair.np) > 0.))
                continue;
            int quanta = 0;
            for (int k = 0; k < 2; k++) {
                const int i = k == 0 ? pair.i1 : pair.i2, t = type == 0 || (type == 2 && k == 1) ? 0 : 1; // np: the first one is the neutron
                const MeanField::Expansion& c = functions.insert({{t, i}, expansion(Species(t), i)}).first->second;
                quanta += 2 * int(c.size()) - 2 + Shell::shells[i].getL();
                lshell = std::max(lshell, Shell::shells[i].getL());
            }
            highest = std::max(highest, quanta);
        }
    const int lmax = highest + 2;

    const double rmax = (std::sqrt(2. * highest + 3.) + 7.) / std::sqrt(nu);
    // a relative function with the correlation operator at the distance r
    const auto correlated = [&](const Wave& w, double r) {
        int n, l, S, j, lp;
        bool free;
        std::tie(n, l, S, j, lp, free) = w;
        const int T = (l + S) & 1 ? 0 : 1;
        double me = 0., f = 0.;
        if (free) {
            f = 1.;
        } else if (lp == l) {
            f = state == COMPLETE_PAIR ? 1. : 0.;
            if (s.corr.central)
                f += s.hard() ? min_central_fit_Hard(r) : min_central_fit_VMC(r); // -g_c
            if (s.corr.spinisospin)
                f += (4 * S - 3) * (4 * T - 3) * spinisospin_fit(r);
        }
        if (!free && s.corr.tensor && tensor_me(lp, l, S, j, T, me))
            f += me * tensor_fit(r);
        return f * radial_function(oscillator_state(n), l, nu, r);
    };
    // Other functions than those of the oscillator: a pair has very many components, most of them negligible after the correlation operator
    const Nodes coarse = gauss_legendre(60 + 4 * highest, 0., rmax);
    std::map<Wave, double> sizes; // norm of the relative functions
    const auto size_of = [&](const Wave& w) {
        const auto found = sizes.insert({w, 0.});
        if (found.second) {
            for (size_t i = 0; i < coarse.x.size(); i++)
                found.first->second += coarse.w[i] * std::pow(coarse.x[i] * correlated(w, coarse.x[i]), 2);
            found.first->second = std::sqrt(found.first->second);
        }
        return found.first->second;
    };

    // the pair states as sums over relative and c.m. functions
    std::map<Wave, int> waves;
    std::map<std::array<int, 2>, int> centres;
    std::vector<PairState> pair_states;
    const auto add_components = [&](const EnergyShell& energy, const std::vector<double>& R) { // to the last state
        for (size_t i = 0; i < energy.states.size(); i++) {
            const ProjectedLinks::State& st = energy.states[i];
            const int Jmin = std::abs(st.j - st.L), number = st.j + st.L - Jmin + 1;
            const double* first = &R[energy.offset[i]];
            if (std::all_of(first, first + number, [](double x) { return x == 0.; }))
                continue;
            const double largest = std::fabs(*std::max_element(first, first + number, [](double x, double y) { return std::fabs(x) < std::fabs(y); }));
            const auto add = [&](int lp, bool free) {
                if (!field.oscillator() && largest * size_of(Wave(st.n, st.l, st.S, st.j, lp, free)) < cut)
                    return;
                PairTerm t = {0, 0, st.S, st.j, lp, st.L, st.T, free, Jmin, Values(first, first + number)};
                t.wave = waves.insert({Wave(st.n, st.l, st.S, st.j, lp, free), int(waves.size())}).first->second;
                t.centre = centres.insert({{{st.N, st.L}}, int(centres.size())}).first->second;
                if (((lp + st.L) / 2) & 1) // the parity of lp+L is the same for all states of a pair
                    for (double& x : t.R)
                        x = -x;
                pair_states.back().terms.push_back(t);
            };
            for (int lp = st.l - 2; lp <= st.l + 2; lp += 2) {
                double me = 0.;
                if (lp >= 0 && (lp == st.l || (s.corr.tensor && tensor_me(lp, st.l, st.S, st.j, st.T, me))))
                    add(lp, false);
            }
            if (state == TWO_HOLES && s.cm)
                add(st.l, true);
        }
    };
    const auto add_state = [&](size_t ipair, const std::array<double, 4>& weight, const std::vector<double>& R) {
        pair_states.push_back({ipair, weight, {}});
        add_components(EnergyShell(quanta_of(Shell::shells[pairs[ipair].i1]) + quanta_of(Shell::shells[pairs[ipair].i2])), R);
    };
    if (s.cm) {
        const PairsAtRest rest(pairs, A, mosh_path);
        for (size_t i = 0; i < pairs.size(); i++) { // the weights are in the states
            const std::vector<double>&pp = rest.overlaps(PairsAtRest::PP, i), &nn = rest.overlaps(PairsAtRest::NN, i), &np = rest.overlaps(PairsAtRest::NP, i);
            const bool same = !pp.empty() && pp == nn; // N = Z
            if (!pp.empty())
                add_state(i, {1., same ? 1. : 0., 0., 0.}, pp);
            if (!nn.empty() && !same)
                add_state(i, {0., 1., 0., 0.}, nn);
            if (!np.empty())
                add_state(i, {0., 0., 1., 1.}, np);
        }
    } else if (!field.oscillator()) { // the functions depend on the species
        std::vector<EnergyShell> energies;
        for (int E = 0; E <= highest; E++)
            energies.emplace_back(E);
        for (size_t i = 0; i < pairs.size(); i++) {
            const Shell &a = Shell::shells[pairs[i].i1], &b = Shell::shells[pairs[i].i2];
            const double weight[3] = {pairs[i].pp, pairs[i].nn, pairs[i].np};
            for (int type = 0; type < 3; type++) {
                if (!(weight[type] > 0.))
                    continue;
                const MeanField::Expansion &c = functions.at({type == 0 ? 0 : 1, pairs[i].i1}), &d = functions.at({type == 1 ? 1 : 0, pairs[i].i2});
                pair_states.push_back({i, {type == 0 ? weight[0] : 0., type == 1 ? weight[1] : 0., type == 2 ? weight[2] : 0., type == 2 ? weight[2] : 0.}, {}});
                const int most = c.size() + d.size() - 2;
                std::vector<std::vector<double>> R(most + 1);
#pragma omp parallel for schedule(dynamic, 1)
                for (int k = 0; k <= most; k++) {
                    const EnergyShell& energy = energies[2 * k + a.getL() + b.getL()];
                    R[k].assign(energy.size, 0.);
                    for (int n = std::max(0, k + 1 - int(d.size())); n <= std::min(k, int(c.size()) - 1); n++) {
                        const double product = c[n] * d[k - n];
                        if (std::fabs(product) < 0.01 * cut)
                            continue;
                        const std::vector<double> one = pair_overlaps(energy, Shell(n, a.getL(), a.getTwo_j()), Shell(k - n, b.getL(), b.getTwo_j()), mosh_path);
                        for (size_t x = 0; x < one.size(); x++)
                            R[k][x] += product * one[x];
                    }
                }
                for (int k = 0; k <= most; k++)
                    add_components(energies[2 * k + a.getL() + b.getL()], R[k]);
                if (type < 2) { // T = 1 only
                    std::vector<PairTerm>& terms = pair_states.back().terms;
                    terms.erase(std::remove_if(terms.begin(), terms.end(), [](const PairTerm& t) { return t.T == 0; }), terms.end());
                }
            }
        }
    } else {
        for (size_t i = 0; i < pairs.size(); i++) {
            const Shell &a = Shell::shells[pairs[i].i1], &b = Shell::shells[pairs[i].i2];
            add_state(i, {pairs[i].pp, pairs[i].nn, pairs[i].np, pairs[i].np}, pair_overlaps(EnergyShell(quanta_of(a) + quanta_of(b)), a, b, mosh_path));
        }
    }

    // relative functions
    const double range = std::sqrt(nu) * (std::sqrt(2. * highest + 3.) + 5.5); // of the momentum in a shell
    const double kmax = (*std::max_element(p.begin(), p.end()) * (1. + shift) + std::max(range, *std::max_element(q.begin(), q.end()))) * M_SQRT1_2;
    const Nodes radial = gauss_legendre(80 + int(kmax * rmax), 0., rmax);
    std::vector<Wave> wave_list(waves.size());
    for (const auto& w : waves)
        wave_list[w.second] = w.first;
    std::vector<Table> relative(waves.size(), Table({}));
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t w = 0; w < wave_list.size(); w++) {
        const int lp = std::get<4>(wave_list[w]);
        Values f(radial.x.size()), values(Table::size(kmax), 0.);
        for (size_t i = 0; i < f.size(); i++)
            f[i] = std::sqrt(M_2_PI) * radial.w[i] * radial.x[i] * radial.x[i] * correlated(wave_list[w], radial.x[i]);
        for (size_t ik = 0; ik < values.size(); ik++)
            for (size_t i = 0; i < f.size(); i++)
                values[ik] += f[i] * sph_bessel_jl(lp, ik * Table::STEP * radial.x[i]);
        relative[w] = Table(std::move(values));
    }

    // the results: [pair][channel]
    std::vector<std::array<TwoHolePart, 4>> results(pairs.size());
    for (size_t ipair = 0; ipair < pairs.size(); ipair++) {
        const ShellPair& pair = pairs[ipair];
        const double weight[4] = {pair.pp, pair.nn, pair.np, pair.np};
        for (int channel = 0; channel < 4; channel++)
            if (weight[channel] > 0.)
                results[ipair][channel] = {channel, pair.i1, pair.i2, Values(p.size() * q.size(), 0.), {}};
        if (state == TWO_HOLES)
            for (int channel = 0; channel < 4; channel++) {
                TwoHolePart& part = results[ipair][channel];
                if (part.n.empty())
                    continue;
                const OneHole none = {0, 0, Values(p.size(), 0.), Values(p.size(), 0.), Values(p.size(), 0.)};
                const auto stays = [&](int partner, int hole) {
                    part.one.push_back(none);
                    part.one.back().hole = hole;
                    part.one.back().partner = partner;
                };
                if (channel != 3)
                    stays(pair.i1, pair.i2);
                if (channel == 3 || (channel < 2 && pair.i1 != pair.i2))
                    stays(pair.i2, pair.i1);
                if (s.cm) { // the removed nucleon can come from other shells, see below
                    std::set<int> holes;
                    for (const ShellPair& other : pairs) {
                        const double number = channel == 0 ? other.pp : channel == 1 ? other.nn : other.np;
                        for (int i : {other.i1, other.i2})
                            if (number > 0. && (channel < 2 || i == (channel == 2 ? other.i2 : other.i1)) && quanta_of(Shell::shells[i]) <= quanta_of(Shell::shells[pair.i1]) + quanta_of(Shell::shells[pair.i2]))
                                holes.insert(i);
                    }
                    for (int i : holes)
                        if (std::none_of(part.one.begin(), part.one.end(), [&](const OneHole& one) { return one.hole == i; }))
                            stays(-1, i);
                }
            }
    }

    const Nodes angle = gauss_legendre(angles, -1., 1.), radius = gauss_legendre(40, 0., range), shell_angle = gauss_legendre(40, -1., 1.);
    // Without the motion of the nucleus the uncorrelated pair contains products in which quanta went from the first nucleon to the second one. The number of quanta of the first one
    // tells the shell from which it was removed, so the second nucleon is projected on all states
    std::vector<Partner> partners;
    if (s.cm && state == TWO_HOLES) {
        Values c, sine, weight, h;
        for (size_t i = 0; i < radius.x.size(); i++)
            for (size_t j = 0; j < shell_angle.x.size(); j++) { // in the order of make_points
                h.push_back(radius.x[i]);
                c.push_back(shell_angle.x[j]);
                sine.push_back(std::sqrt(1. - shell_angle.x[j] * shell_angle.x[j]));
                weight.push_back(2. * M_PI * radius.w[i] * radius.x[i] * radius.x[i] * shell_angle.w[j]);
            }
        const Harmonics Y(highest, c, sine);
        for (int Q = 0; Q <= highest; Q++)
            for (int l = Q & 1; l <= Q; l += 2)
                for (int two_j = std::abs(2 * l - 1); two_j <= 2 * l + 1; two_j += 2) {
                    Partner one = {(Q - l) / 2, l, two_j, {}};
                    for (int two_m = -two_j; two_m <= two_j; two_m += 2) {
                        one.values.emplace_back();
                        for (int s2 = 0; s2 < 2; s2++) {
                            const int m = (two_m - (2 * s2 - 1)) / 2;
                            if (std::abs(m) > l)
                                continue;
                            const double cg = coupling(2 * l, 2 * m, 1, 2 * s2 - 1, two_j, two_m) * Harmonics::sign(m);
                            for (size_t i = 0; i < h.size(); i++)
                                one.values.back()[s2].push_back(cg * weight[i] * momentum_function(oscillator_state(one.n), l, nu_shell, h[i]) * Y.get(l, m)[i]);
                        }
                    }
                    partners.push_back(std::move(one));
                }
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t ip = 0; ip < p.size(); ip++) {
        const Points x = make_points(p[ip], shift, q, angle, radius, shell_angle, s.cm);
        const size_t np = x.h.size();
        const Harmonics Yk(lmax, x.ck, x.sk), YP(highest, x.cP, x.sP), Yh(lshell, x.c, x.s);
        std::vector<Table::Position> position;
        for (double k : x.k)
            position.push_back(Table::Position(k));
        std::vector<Values> f(relative.size(), Values(np)), g(centres.size(), Values(np));
        for (size_t w = 0; w < f.size(); w++)
            for (size_t i = 0; i < np; i++)
                f[w][i] = relative[w](position[i]);
        for (const auto& c : centres) {
            const MeanField::Expansion one = oscillator_state(c.first[0]);
            for (size_t i = 0; i < np; i++)
                g[c.second][i] = momentum_function(one, c.first[1], nu_centre, x.P[i]);
        }
        std::map<std::pair<int, int>, Values> shell_functions; // [species, shell]
        std::map<std::pair<int, int>, double> at_p;            // of the measured nucleon, with Y_l0
        for (const auto& c : functions) {
            const int l = Shell::shells[c.first.second].getL();
            Values& r = shell_functions[c.first];
            for (double h : x.h)
                r.push_back(momentum_function(c.second, l, nu_shell, h));
            at_p[c.first] = momentum_function(c.second, l, nu, p[ip]) * std::sqrt((2. * l + 1.) / (4. * M_PI));
        }

        // work space, used again for every pair and projection: allocating it there takes a third of the time and the threads wait for each other
        typedef std::array<std::array<std::array<Values, 4>, 2>, 2> States; // [free][T][spin state]
        std::vector<States> states;                                         // [M]
        std::array<std::array<std::array<std::array<Values, 2>, 2>, 2>, 2> psi; // [free][T][spin of the measured nucleon][spin of the second one]
        for (int free = 0; free < 2; free++)
            for (int T = 0; T < 2; T++)
                for (int i = 0; i < 4; i++)
                    psi[free][T][i / 2][i % 2].resize(np);
        std::array<Values, 2> total = {Values(np), Values(np)}, uncorrelated = {Values(np), Values(np)};
        std::array<std::array<Values, 2>, 2> bound;
        for (auto& one : bound)
            for (Values& v : one)
                v.resize(np);
        const size_t BLOCK = 256; // points at a time: the sums over the radial quantum numbers for them stay in the cache for all M
        Values pool;              // these sums, BLOCK numbers for each
        struct Term { // of an amplitude
            std::array<int, 6> key; // free, T, spin state, lp, m, L
            double c;
            size_t sum; // number of the sum over the radial quantum numbers
        };
        std::vector<std::vector<Term>> lists; // [M]

        // overlaps with the second nucleon in one of the states `partners`, projected on j of the first one: [partner][channel][j-1/2][without, with correlation operator]
        const size_t largest = highest + 1;
        Values moved(partners.size() * 4 * largest * 2);
        for (const PairState& pair_state : pair_states) {
            const size_t ipair = pair_state.ipair;
            const ShellPair& pair = pairs[ipair];
            const int quanta = quanta_of(Shell::shells[pair.i1]) + quanta_of(Shell::shells[pair.i2]);
            const Shell &a = Shell::shells[pair.i1], &b = Shell::shells[pair.i2];
            const int Jlow = std::abs(a.getTwo_j() - b.getTwo_j()) / 2, Jhigh = (a.getTwo_j() + b.getTwo_j()) / 2;
            for (int J = Jlow; J <= Jhigh; J++) {
                // sums over the radial quantum numbers: [S, lp, L, j, T, free]; without the correlation operator only the points of the integral over the shells are needed
                std::map<std::array<int, 6>, size_t> sums;
                std::vector<std::pair<const PairTerm*, size_t>> used; // the terms with the number of their sum
                for (const PairTerm& t : pair_state.terms)
                    if (J >= t.Jmin && J < t.Jmin + int(t.R.size()) && t.R[J - t.Jmin] != 0.)
                        used.push_back({&t, sums.insert({{{t.S, t.lp, t.L, t.j, t.T, t.free}}, sums.size()}).first->second});
                pool.resize(std::max(pool.size(), sums.size() * BLOCK));

                // the terms of the amplitudes, sorted by free, T, spin state (S = 1 with MS = -1, 0, 1, then S = 0), lp, m, L and then j. They are summed from the inside:
                // over j, over L with the function of the c.m. motion, over lp and m with that of the relative motion
                if (lists.size() < size_t(J) + 1)
                    lists.resize(J + 1);
                while (states.size() < size_t(J) + 1) {
                    states.emplace_back();
                    for (auto& kind : states.back())
                        for (auto& one : kind)
                            for (Values& v : one)
                                v.resize(np);
                }
                for (int M = 0; M <= J; M++) {
                    lists[M].clear();
                    for (const auto& entry : sums) {
                        const int S = entry.first[0], lp = entry.first[1], L = entry.first[2], j = entry.first[3], T = entry.first[4], free = entry.first[5];
                        for (int MS = -S; MS <= S; MS++)
                            for (int m = std::max(-lp, M - MS - L); m <= std::min(lp, M - MS + L); m++) {
                                const int mL = M - MS - m;
                                const double c = coupling(2 * lp, 2 * m, 2 * S, 2 * MS, 2 * j, 2 * (m + MS)) * coupling(2 * j, 2 * (m + MS), 2 * L, 2 * mL, 2 * J, 2 * M) * Harmonics::sign(m) * Harmonics::sign(mL);
                                if (c != 0.)
                                    lists[M].push_back({{{free, T, S == 1 ? MS + 1 : 3, lp, m, L}}, c, entry.second});
                            }
                    }
                    std::sort(lists[M].begin(), lists[M].end(), [](const Term& a, const Term& b) { return a.key < b.key; });
                    for (int free = 0; free < 2; free++)
                        for (auto& one : states[M][free])
                            for (Values& v : one)
                                std::fill(v.begin() + (free ? x.wanted : 0), v.end(), 0.);
                }
                for (size_t start = 0; start < np; start += BLOCK) {
                    const size_t end = std::min(np, start + BLOCK);
                    std::fill(pool.begin(), pool.begin() + sums.size() * BLOCK, 0.);
                    for (const auto& u : used) {
                        const PairTerm& t = *u.first;
                        const double R = t.R[J - t.Jmin];
                        const double *fw = f[t.wave].data() + start, *gc = g[t.centre].data() + start;
                        double* sum = &pool[u.second * BLOCK];
                        for (size_t i = 0; i < end - start; i++)
                            sum[i] += R * fw[i] * gc[i];
                    }
                    double over_j[BLOCK], over_L[BLOCK];
                    for (int M = 0; M <= J; M++) {
                        const std::vector<Term>& list = lists[M];
                        for (size_t i = 0; i < list.size();) {
                            const std::array<int, 6> key = list[i].key;
                            const int lp = key[3], m = key[4], MS = key[2] == 3 ? 0 : key[2] - 1;
                            const size_t low = std::max(start, key[0] ? x.wanted : 0), size = end > low ? end - low : 0;
                            if (size == 0) // only for the terms without the correlation operator, they are the last ones
                                break;
                            const auto same = [&](size_t k) { return k < list.size() && std::equal(key.begin(), key.begin() + 5, list[k].key.begin()); };
                            std::fill(over_L, over_L + size, 0.);
                            while (same(i)) {
                                const int L = list[i].key[5];
                                std::fill(over_j, over_j + size, 0.);
                                for (; same(i) && list[i].key[5] == L; i++) {
                                    const double c = list[i].c, *r = &pool[list[i].sum * BLOCK] + (low - start);
                                    for (size_t k = 0; k < size; k++)
                                        over_j[k] += c * r[k];
                                }
                                const double* y = YP.get(L, M - MS - m).data() + low;
                                for (size_t k = 0; k < size; k++)
                                    over_L[k] += over_j[k] * y[k];
                            }
                            const double* y = Yk.get(lp, m).data() + low;
                            double* out = states[M][key[0]][key[1]][key[2]].data() + low;
                            for (size_t k = 0; k < size; k++)
                                out[k] += over_L[k] * y[k];
                        }
                    }
                }
                std::fill(moved.begin(), moved.end(), 0.);
                for (int M = 0; M <= J; M++) {
                    for (int free = 0; free < (s.cm ? 2 : 1); free++)
                        for (int T = 0; T < 2; T++)
                            for (int s1 = 0; s1 < 2; s1++)
                                for (int s2 = 0; s2 < 2; s2++) {
                                    const int MS = s1 + s2 - 1;
                                    const double triplet = coupling(1, 2 * s1 - 1, 1, 2 * s2 - 1, 2, 2 * MS), singlet = MS == 0 ? coupling(1, 2 * s1 - 1, 1, 2 * s2 - 1, 0, 0) : 0.;
                                    const Values &one = states[M][free][T][MS + 1], &zero = states[M][free][T][3];
                                    Values& out = psi[free][T][s1][s2];
                                    for (size_t i = free ? x.wanted : 0; i < np; i++)
                                        out[i] = triplet * one[i] + singlet * zero[i];
                                }
                    // the wave function of the first nucleon of the pair at p and the second at h; the other way round only T = 1 changes sign
                    for (int channel = 0; channel < 4; channel++) {
                        TwoHolePart& result = results[ipair][channel];
                        if (pair_state.weight[channel] == 0.)
                            continue;
                        const bool like = channel < 2;
                        const double t0 = like ? 0. : 1., t1 = channel == 2 ? -1. : 1.;
                        // 8 pi^2: directions of p and azimuth; M and -M; like nucleons: 2 of them; np: 1/2 from the normalisation of the overlaps
                        const double factor = 8. * M_PI * M_PI * (M == 0 ? 1. : 2.) * (like ? 2. : 0.5) * pair_state.weight[channel];
                        const size_t shells = state == COMPLETE_PAIR ? 0 : like && pair.i1 != pair.i2 ? 2 : 1; // the first ones of result.one
                        for (int s1 = 0; s1 < 2; s1++) {
                            for (int s2 = 0; s2 < 2; s2++) {
                                for (size_t i = 0; i < np; i++)
                                    total[s2][i] = t0 * psi[0][0][s1][s2][i] + t1 * psi[0][1][s1][s2][i];
                                for (size_t i = x.wanted; s.cm && i < np; i++)
                                    uncorrelated[s2][i] = t0 * psi[1][0][s1][s2][i] + t1 * psi[1][1][s1][s2][i];
                            }
                            const int two_m = 2 * M - (2 * s1 - 1); // of the second nucleon in a shell: p has no orbital projection
                            for (size_t is = 0; is < partners.size(); is++) {
                                const Partner& partner = partners[is];
                                const int Q1 = quanta - 2 * partner.n - partner.l; // of the first nucleon
                                if (Q1 < 0 || std::abs(two_m) > partner.two_j)
                                    continue;
                                std::array<double, 2> overlaps = {0., 0.};
                                for (int s2 = 0; s2 < 2; s2++) {
                                    const Values& f = partner.values[(two_m + partner.two_j) / 2][s2];
                                    const double *u = &uncorrelated[s2][x.wanted], *v = &total[s2][x.wanted];
                                    double sum = 0., sum_corr = 0.;
#pragma omp simd reduction(+ : sum, sum_corr)
                                    for (size_t i = 0; i < f.size(); i++) {
                                        sum += f[i] * u[i];
                                        sum_corr += f[i] * v[i];
                                    }
                                    overlaps[0] += sum;
                                    overlaps[1] += sum_corr;
                                }
                                for (int two_j = 1; two_j <= 2 * Q1 + 1; two_j += 2) { // p is along z: no orbital projection
                                    const int l = ((two_j - 1) / 2 - Q1) & 1 ? (two_j + 1) / 2 : (two_j - 1) / 2;
                                    if (l > Q1)
                                        continue;
                                    const double c = (M == 0 ? 1. : 2.) * coupling(2 * l, 0, 1, 2 * s1 - 1, two_j, 2 * s1 - 1) * coupling(two_j, 2 * s1 - 1, partner.two_j, two_m, 2 * J, 2 * M);
                                    for (int k = 0; k < 2; k++)
                                        moved[(((is * 4 + channel) * largest) + (two_j - 1) / 2) * 2 + k] += c * overlaps[k];
                                }
                            }
                            std::array<std::array<bool, 2>, 2> has = {}; // which ones of `bound` are filled
                            for (size_t ic = 0; ic < shells; ic++) {
                                OneHole& hole = result.one[ic];
                                const Shell& c = Shell::shells[hole.partner];
                                if (std::abs(two_m) > c.getTwo_j())
                                    continue;
                                const int measured = channel & 1, second = like ? measured : 1 - measured; // species
                                const Values& r = shell_functions.at({second, hole.partner});
                                double overlap = 0.;
                                for (int s2 = 0; s2 < 2; s2++) {
                                    const int m = (two_m - (2 * s2 - 1)) / 2;
                                    if (std::abs(m) > c.getL())
                                        continue;
                                    const double cg = coupling(2 * c.getL(), 2 * m, 1, 2 * s2 - 1, c.getTwo_j(), two_m) * Harmonics::sign(m);
                                    const Values& y = Yh.get(c.getL(), m);
                                    has[ic][s2] = true;
                                    for (size_t i = 0; i < np; i++)
                                        bound[ic][s2][i] = cg * r[i] * y[i];
                                    for (size_t i = x.wanted; i < np; i++)
                                        overlap += 2. * M_PI * x.weight[i] * bound[ic][s2][i] * total[s2][i];
                                }
                                for (int s2 = 0; s2 < 2; s2++)
                                    if (has[ic][s2])
                                        for (size_t i = 0; i < x.wanted; i++)
                                            bound[ic][s2][i] *= overlap;
                                if (s.cm) {
                                    hole.bound[ip] += factor / (2. * M_PI) * overlap * overlap;
                                    continue;
                                }
                                // the uncorrelated pair with the second nucleon in the shell c is the function of the first one: (|a b> - |b a>)/sqrt(2) for like nucleons, and a(n) b(p),
                                // which is the sum or the difference of the parts T = 0 and 1. The phase is that of the pair states, i^-(l+l') up to a common factor
                                const Shell& h = Shell::shells[hole.hole];
                                const bool first = ic == 1 || channel == 3 || (like && pair.i1 == pair.i2);
                                double overlap_mf = at_p.at({measured, hole.hole}) * coupling(2 * h.getL(), 0, 1, 2 * s1 - 1, h.getTwo_j(), 2 * s1 - 1) *
                                                    coupling(h.getTwo_j(), 2 * s1 - 1, c.getTwo_j(), two_m, 2 * J, 2 * M) * (like && pair.i1 != pair.i2 ? M_SQRT1_2 : M_SQRT2);
                                if (like && pair.i1 == pair.i2 && J % 2 == 1)
                                    overlap_mf = 0.;
                                if (((h.getL() + c.getL()) / 2) & 1)
                                    overlap_mf = -overlap_mf;
                                if (!first && (((h.getTwo_j() + c.getTwo_j()) / 2 - J) & 1) != (like ? 1 : 0))
                                    overlap_mf = -overlap_mf;
                                hole.mf[ip] += factor / (2. * M_PI) * overlap_mf * overlap_mf;
                                hole.linear[ip] += factor / M_PI * overlap_mf * overlap;
                                hole.bound[ip] += factor / (2. * M_PI) * overlap * overlap;
                            }
                            for (int s2 = 0; s2 < 2; s2++) {
                                for (size_t ic = 0; ic < shells; ic++)
                                    if (has[ic][s2])
                                        for (size_t i = 0; i < x.wanted; i++)
                                            total[s2][i] -= bound[ic][s2][i];
                                const size_t na = angle.x.size();
                                for (size_t iq = 0; iq < q.size(); iq++) {
                                    const double *w = &x.weight[iq * na], *v = &total[s2][iq * na];
                                    double sum = 0.;
#pragma omp simd reduction(+ : sum)
                                    for (size_t i = 0; i < na; i++)
                                        sum += w[i] * v[i] * v[i];
                                    result.n[ip * q.size() + iq] += factor * sum;
                                }
                            }
                        }
                    }
                }
                // uncorrelated part and terms with one correlation operator, by the shell of the removed nucleon
                for (size_t is = 0; is < partners.size(); is++)
                    for (int channel = 0; channel < 4; channel++) {
                        if (pair_state.weight[channel] == 0.)
                            continue;
                        const int Q1 = quanta - 2 * partners[is].n - partners[is].l;
                        for (OneHole& hole : results[ipair][channel].one) {
                            const Shell& c = Shell::shells[hole.hole];
                            if (quanta_of(c) != Q1)
                                continue;
                            const double* o = &moved[((is * 4 + channel) * largest + (c.getTwo_j() - 1) / 2) * 2];
                            const double factor = 4. * M_PI * (channel < 2 ? 2. : 0.5) * pair_state.weight[channel] * (2. * c.getL() + 1.) / (2. * J + 1.);
                            hole.mf[ip] += factor * o[0] * o[0];
                            hole.linear[ip] += 2. * factor * o[0] * o[1];
                        }
                    }
            }
        }
    }
    for (auto& pair : results)
        for (TwoHolePart& part : pair)
            if (!part.n.empty())
                list.push_back(std::move(part));
}

} // namespace lca
