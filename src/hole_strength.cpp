#include "hole_strength.h"

#include "correlation_functions.h"
#include "mean_field.h"
#include "pair_waves.h"
#include "shell.h"
#include "tensor_me.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>

namespace lca {

namespace {

typedef ProjectedLinks::State State;

int quanta_of(const Shell& s) { return 2 * s.getN() + s.getL(); }

/// Matrix elements of the correlation operator between relative oscillator states with the same S, j, T
class CorrelationMatrix {
public:
    CorrelationMatrix(const options::Settings& s, double nu, int nmax, int lmax) : corr(s.corr), nmax(nmax), lmax(lmax) {
        const int degree = 2 * nmax + lmax;
        const Nodes rule = gauss_legendre(120 + 4 * degree, 0., (std::sqrt(2. * degree + 3.) + 7.) / std::sqrt(nu));
        const size_t nr = rule.x.size();
        for (auto& f : weights)
            f.resize(nr);
        for (size_t i = 0; i < nr; i++) {
            const double r = rule.x[i], w = rule.w[i] * r * r;
            weights[0][i] = w * (s.hard() ? min_central_fit_Hard(r) : min_central_fit_VMC(r)); // -g_c
            weights[1][i] = w * tensor_fit(r);
            weights[2][i] = w * spinisospin_fit(r);
        }
        radial.resize(nr * (nmax + 1) * (lmax + 1));
        for (int l = 0; l <= lmax; l++)
            for (int n = 0; n <= nmax; n++) {
                MeanField::Expansion one(n + 1, 0.);
                one[n] = 1.;
                for (size_t i = 0; i < nr; i++)
                    radial[index(n, l) * nr + i] = radial_function(one, l, nu, rule.x[i]);
            }
    }

    /// @return <n' l' S j T| l |n l S j T>
    double operator()(int np, int lp, const State& s) {
        double sum = 0.;
        if (lp == s.l && corr.central)
            sum += integral(0, np, lp, s.n, s.l);
        if (lp == s.l && corr.spinisospin)
            sum += (4 * s.S - 3) * (4 * s.T - 3) * integral(2, np, lp, s.n, s.l);
        double me = 0.;
        if (corr.tensor && tensor_me(lp, s.l, s.S, s.j, s.T, me))
            sum += me * integral(1, np, lp, s.n, s.l);
        return sum;
    }

private:
    size_t index(int n, int l) const { return size_t(l) * (nmax + 1) + n; }
    double integral(int f, int np, int lp, int n, int l) {
        const auto found = known.insert({{{f, np, lp, n, l}}, 0.});
        if (found.second) {
            const size_t nr = weights[f].size();
            const double *a = &radial[index(np, lp) * nr], *b = &radial[index(n, l) * nr];
            for (size_t i = 0; i < nr; i++)
                found.first->second += weights[f][i] * a[i] * b[i];
        }
        return found.first->second;
    }
    const decltype(options::Settings::corr) corr;
    const int nmax, lmax;
    std::array<std::vector<double>, 3> weights; ///< r^2 dr times the correlation functions
    std::vector<double> radial;                 ///< [index(n, l)][node]
    std::map<std::array<int, 5>, double> known;
};

} // namespace

Occupation shell_occupation(int A, int Z) {
    const auto fractions = [](int nucleons) {
        int last, capacity;
        Shell::get_shell_max(nucleons, last, capacity);
        std::vector<double> f(last + 1, 1.);
        const int places = Shell::shells[last].getTwo_j() + 1;
        f[last] = double(places - (capacity - nucleons)) / places;
        return f;
    };
    return {fractions(Z), fractions(A - Z)};
}

HoleStrength::HoleStrength(const std::vector<ShellPair>& pairs, const std::string& mosh_path, const options::Settings& s, double nu, const std::vector<double>& p, int quanta,
                           const Occupation& occupied) {
    int highest = 0;
    for (const ShellPair& pair : pairs)
        highest = std::max(highest, quanta_of(Shell::shells[pair.i1]) + quanta_of(Shell::shells[pair.i2]));
    highest += quanta;
    const CorrelationMatrix table(s, nu, highest / 2, highest);

    std::vector<EnergyShell> energies;
    for (int E = 0; E <= highest; E++)
        energies.push_back(EnergyShell(E));

    // oscillator functions of the measured nucleon [l][n][ip]
    std::vector<std::vector<std::vector<double>>> functions(highest + 1);
    for (int l = 0; l <= highest; l++)
        for (int n = 0; 2 * n + l <= highest; n++) {
            MeanField::Expansion one(n + 1, 0.);
            one[n] = 1.;
            functions[l].push_back({});
            for (double q : p)
                functions[l].back().push_back(momentum_function(one, l, nu, q));
        }

    typedef std::map<std::array<int, 3>, HolePart> Parts;
    std::vector<Parts> results(pairs.size()); // added in the order of the pairs: the same numbers for every number of threads
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t ipair = 0; ipair < pairs.size(); ipair++) {
        const ShellPair& pair = pairs[ipair];
        Parts& result = results[ipair];
        CorrelationMatrix matrix(table); // remembers the integrals
        const Shell &a = Shell::shells[pair.i1], &b = Shell::shells[pair.i2];
        const int Eab = quanta_of(a) + quanta_of(b);
        const EnergyShell& start = energies[Eab];
        const std::vector<double> R = pair_overlaps(start, a, b, mosh_path);

        // the correlated pair state in the pair states of higher energy: l|a b; J>, [E][position of (state, J)]
        std::vector<std::vector<double>> correlated(highest + 1);
        for (int E = Eab & 1; E <= std::min(highest, Eab + quanta); E += 2) {
            const EnergyShell& energy = energies[E];
            correlated[E].assign(energy.size, 0.);
            for (size_t i = 0; i < energy.states.size(); i++) {
                const State& out = energy.states[i];
                for (size_t k = 0; k < start.states.size(); k++) {
                    const State& in = start.states[k];
                    if (in.N != out.N || in.L != out.L || in.S != out.S || in.j != out.j || in.T != out.T)
                        continue;
                    const double me = matrix(out.n, out.l, in);
                    if (me != 0.)
                        for (int J = 0; J <= 2 * std::min(in.j, in.L); J++)
                            correlated[E][energy.offset[i] + J] += me * R[start.offset[k] + J];
                }
            }
        }

        // the other nucleon ends in shell `final`: its own shell `partner`, or one of the spectators
        const auto add = [&](int channel, int hole, int partner, int final, bool partner_first, double weight) {
            if (weight == 0.)
                return;
            HolePart& part = result[{{channel, hole, partner}}];
            if (part.mf.empty()) {
                part = {channel, hole, partner, std::vector<double>(p.size(), 0.), std::vector<double>(p.size(), 0.), std::vector<double>(p.size(), 0.), std::vector<double>(p.size(), 0.), {0., 0., 0., 0.}};
            }
            const Shell& c = Shell::shells[final];
            const bool own = final == partner;
            const bool like = channel < 2;
            // amplitudes [l j][J][n]: mean field and correlated
            std::map<std::array<int, 3>, std::array<std::vector<double>, 2>> amplitudes;
            for (int E = Eab & 1; E <= std::min(highest, Eab + quanta); E += 2) {
                const EnergyShell& energy = energies[E];
                for (int l = 0; l <= E - quanta_of(c); l++) {
                    if ((E - quanta_of(c) - l) & 1)
                        continue;
                    const int n = (E - quanta_of(c) - l) / 2;
                    for (int two_j = std::abs(2 * l - 1); two_j <= 2 * l + 1; two_j += 2) {
                        const int Jlow = std::max(std::abs(two_j - c.getTwo_j()), std::abs(a.getTwo_j() - b.getTwo_j())) / 2, Jhigh = std::min(two_j + c.getTwo_j(), a.getTwo_j() + b.getTwo_j()) / 2;
                        if (Jlow > Jhigh)
                            continue;
                        const Shell x(n, l, two_j);
                        const std::vector<double> O = partner_first ? pair_overlaps(energy, c, x, mosh_path) : pair_overlaps(energy, x, c, mosh_path);
                        std::vector<double> sum[2] = {std::vector<double>(Jhigh + 1, 0.), std::vector<double>(Jhigh + 1, 0.)};
                        for (size_t i = 0; i < energy.states.size(); i++) {
                            const State& st = energy.states[i];
                            if (like && st.T == 0)
                                continue;
                            const int Jmin = std::abs(st.j - st.L);
                            for (int J = std::max(Jmin, Jlow); J <= std::min(st.j + st.L, Jhigh); J++) {
                                const size_t at = energy.offset[i] + J - Jmin;
                                if (E == Eab)
                                    sum[0][J] += O[at] * R[at];
                                sum[1][J] += O[at] * correlated[E][at];
                            }
                        }
                        for (int J = Jlow; J <= Jhigh; J++) {
                            std::array<std::vector<double>, 2>& f = amplitudes[{{l, two_j, J}}];
                            for (int k = 0; k < 2; k++) {
                                f[k].resize(std::max(f[k].size(), size_t(n + 1)), 0.);
                                f[k][n] += sum[k][J];
                            }
                        }
                    }
                }
            }
            // like nucleons: 1/2 from the overlap with the product state, 2 for the two nucleons; np: 1/4, both overlaps have a factor sqrt(2)
            const double factor = weight * (like ? 1. : 0.25);
            for (const auto& entry : amplitudes) {
                const int l = entry.first[0];
                const double g = factor * (2. * entry.first[2] + 1.);
                std::vector<double> value[2] = {std::vector<double>(p.size(), 0.), std::vector<double>(p.size(), 0.)};
                for (int k = 0; k < 2; k++)
                    for (size_t n = 0; n < entry.second[k].size(); n++) {
                        const double coefficient = entry.second[k][n];
                        if (coefficient == 0.)
                            continue;
                        const std::vector<double>& f = functions[l][n];
                        for (size_t ip = 0; ip < p.size(); ip++)
                            value[k][ip] += coefficient * f[ip];
                    }
                for (size_t n = 0; n < entry.second[0].size(); n++) {
                    const double m = entry.second[0][n], x = entry.second[1][n];
                    if (!own) {
                        part.norm.blocked += g * x * x;
                        continue;
                    }
                    part.norm.mf += g * m * m;
                    part.norm.linear += 2. * g * m * x;
                    part.norm.bound += g * x * x;
                }
                for (size_t ip = 0; ip < p.size(); ip++) {
                    if (!own) {
                        part.blocked[ip] += g * value[1][ip] * value[1][ip];
                        continue;
                    }
                    part.mf[ip] += g * value[0][ip] * value[0][ip];
                    part.linear[ip] += 2. * g * value[0][ip] * value[1][ip];
                    part.bound[ip] += g * value[1][ip] * value[1][ip];
                }
            }
        };
        for (int channel = 0; channel < 2; channel++) {
            const double weight = channel == 0 ? pair.pp : pair.nn;
            add(channel, pair.i1, pair.i2, pair.i2, false, weight);
            if (pair.i1 != pair.i2)
                add(channel, pair.i2, pair.i1, pair.i1, false, weight);
            const std::vector<double>& others = channel == 0 ? occupied.protons : occupied.neutrons;
            for (int i = 0; i < (int)others.size(); i++)
                if (i != pair.i1 && i != pair.i2)
                    add(channel, pair.i1, pair.i2, i, false, weight * others[i]);
        }
        add(2, pair.i2, pair.i1, pair.i1, true, pair.np);  // the proton is measured, the neutron stays
        add(3, pair.i1, pair.i2, pair.i2, false, pair.np); // the neutron is measured, the proton stays
        for (int i = 0; i < (int)occupied.neutrons.size(); i++)
            if (i != pair.i1)
                add(2, pair.i2, pair.i1, i, true, pair.np * occupied.neutrons[i]);
        for (int i = 0; i < (int)occupied.protons.size(); i++)
            if (i != pair.i2)
                add(3, pair.i1, pair.i2, i, false, pair.np * occupied.protons[i]);
    }
    Parts total;
    for (Parts& parts : results)
        for (auto& entry : parts) {
            const auto found = total.insert({entry.first, HolePart()});
            HolePart& sum = found.first->second;
            const HolePart& part = entry.second;
            if (found.second) {
                sum = part;
                continue;
            }
            for (size_t ip = 0; ip < p.size(); ip++) {
                sum.mf[ip] += part.mf[ip];
                sum.linear[ip] += part.linear[ip];
                sum.bound[ip] += part.bound[ip];
                sum.blocked[ip] += part.blocked[ip];
            }
            sum.norm.mf += part.norm.mf;
            sum.norm.linear += part.norm.linear;
            sum.norm.bound += part.norm.bound;
            sum.norm.blocked += part.norm.blocked;
        }
    for (auto& entry : total)
        list.push_back(std::move(entry.second));
}

} // namespace lca
