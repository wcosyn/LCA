#include "pairs_at_rest.h"

#include "lca_error.h"
#include "shell.h"

#include <algorithm>
#include <cmath>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_sf_coupling.h>
#include <map>
#include <tuple>

namespace lca {

namespace {

/// Square matrix or rectangular block, row by row
struct Block {
    size_t rows = 0, columns = 0;
    std::vector<double> x;
    Block() = default;
    Block(size_t rows, size_t columns) : rows(rows), columns(columns), x(rows * columns, 0.) {}
    double* operator[](size_t i) { return &x[i * columns]; }
    const double* operator[](size_t i) const { return &x[i * columns]; }
};

typedef std::vector<Block> ByJ;

/// The pairs with the same number of quanta
struct Level {
    std::vector<size_t> pairs;           ///< index in the list of pairs
    std::vector<std::vector<double>> v;  ///< normalised states of these pairs, as pair_overlaps()
};

/// Reduced matrix element <N1 L1||b||N L> of the vector operator that lowers an oscillator state by one quantum, up to a common sign (radial functions positive at the origin)
double lowering(int N1, int L1, int N, int L) {
    if (L1 == L - 1 && N1 == N)
        return std::sqrt(L * (2. * N + 2. * L + 1.));
    if (L1 == L + 1 && N1 == N - 1)
        return std::sqrt(2. * (L + 1.) * N);
    return 0.;
}

/// Square root of a symmetric positive matrix @throws lca::Error if it is not positive
Block square_root(const Block& W) {
    const size_t n = W.rows;
    Block root(n, n);
    gsl_matrix* a = gsl_matrix_alloc(n, n);
    gsl_matrix* vectors = gsl_matrix_alloc(n, n);
    gsl_vector* values = gsl_vector_alloc(n);
    gsl_eigen_symmv_workspace* work = gsl_eigen_symmv_alloc(n);
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            gsl_matrix_set(a, i, j, 0.5 * (W[i][j] + W[j][i]));
    gsl_eigen_symmv(a, values, vectors, work);
    double lowest = 0.;
    for (size_t k = 0; k < n; k++) {
        const double value = gsl_vector_get(values, k);
        lowest = std::min(lowest, value);
        if (value <= 0.)
            continue;
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                root[i][j] += std::sqrt(value) * gsl_matrix_get(vectors, i, k) * gsl_matrix_get(vectors, j, k);
    }
    gsl_eigen_symmv_free(work);
    gsl_vector_free(values);
    gsl_matrix_free(vectors);
    gsl_matrix_free(a);
    if (lowest < -1e-8)
        throw Error("PairsAtRest: the pair density without the motion of the centre of mass is not positive");
    return root;
}

/// Matrix elements of the lowering operator between the pairs of two levels: [J1][J-J1+1], pairs of the lower level (J1) x pairs of the upper one (J), divided by sqrt(2 J1+1)
typedef std::vector<std::array<Block, 3>> Lowering;

Lowering lower(const EnergyShell& up, const Level& upper, const EnergyShell& down, const Level& lower_level, int Jmax) {
    // the states of the lower level that a state goes to
    std::map<std::tuple<int, int, int, int, int, int>, size_t> index; // n, l, S, j, N, L
    for (size_t i = 0; i < down.states.size(); i++) {
        const ProjectedLinks::State& s = down.states[i];
        index[std::make_tuple(s.n, s.l, s.S, s.j, s.N, s.L)] = i;
    }
    struct Step {
        size_t from, to; // positions in the arrays of overlaps
        int J1, J;
        double c;
    };
    std::vector<Step> steps;
    for (size_t i = 0; i < up.states.size(); i++) {
        const ProjectedLinks::State& s = up.states[i];
        for (int L1 : {s.L - 1, s.L + 1}) {
            const int N1 = L1 < s.L ? s.N : s.N - 1;
            if (L1 < 0 || N1 < 0)
                continue;
            const size_t f = index.at(std::make_tuple(s.n, s.l, s.S, s.j, N1, L1));
            const double b = lowering(N1, L1, s.N, s.L);
            for (int J = std::abs(s.j - s.L); J <= s.j + s.L; J++)
                for (int J1 = std::max(std::abs(s.j - L1), J - 1); J1 <= std::min(s.j + L1, J + 1); J1++) {
                    const double c = ((s.j + s.L + J1) & 1 ? -1. : 1.) * std::sqrt(2. * J + 1.) * gsl_sf_coupling_6j(2 * L1, 2 * J1, 2 * s.j, 2 * J, 2 * s.L, 2) * b;
                    if (c != 0.)
                        steps.push_back({up.offset[i] + J - std::abs(s.j - s.L), down.offset[f] + J1 - std::abs(s.j - L1), J1, J, c});
                }
        }
    }
    Lowering result(Jmax + 1);
    for (auto& one : result)
        for (Block& block : one)
            block = Block(lower_level.pairs.size(), upper.pairs.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t a = 0; a < upper.pairs.size(); a++)
        for (size_t f = 0; f < lower_level.pairs.size(); f++) {
            const double *x = upper.v[a].data(), *y = lower_level.v[f].data();
            for (const Step& s : steps)
                if (s.J <= Jmax && s.J1 <= Jmax)
                    result[s.J1][s.J - s.J1 + 1][f][a] += s.c * x[s.from] * y[s.to];
        }
    return result;
}

} // namespace

std::vector<double> shell_numbers_at_rest(const std::vector<double>& occupation, int A) {
    if (A < 2)
        throw Error("shell_numbers_at_rest: no A-1 system for A = " + std::to_string(A));
    const auto quanta = [](size_t i) { return 2 * Shell::shells[i].getN() + Shell::shells[i].getL(); };
    std::vector<double> term = occupation, sum = occupation;
    for (int k = 1; k <= quanta(occupation.size() - 1); k++) {
        std::vector<double> next(term.size(), 0.);
        for (size_t f = 0; f < term.size(); f++)
            for (size_t i = 0; i < term.size(); i++) {
                const Shell &to = Shell::shells[f], &from = Shell::shells[i];
                if (quanta(i) != quanta(f) + 1 || std::abs(to.getL() - from.getL()) != 1)
                    continue;
                const double b = lowering(to.getN(), to.getL(), from.getN(), from.getL());
                const double recoupling = gsl_sf_coupling_6j(2 * to.getL(), to.getTwo_j(), 1, from.getTwo_j(), 2 * from.getL(), 2);
                next[f] -= (from.getTwo_j() + 1.) * std::pow(recoupling * b, 2) * term[i] / (k * (A - 1.));
            }
        term = next;
        for (size_t f = 0; f < sum.size(); f++)
            sum[f] += term[f];
    }
    for (size_t f = 0; f < sum.size(); f++)
        sum[f] *= (Shell::shells[f].getTwo_j() + 1.) * std::pow(1. - 1. / A, -quanta(f));
    return sum;
}

PairsAtRest::PairsAtRest(const std::vector<ShellPair>& pairs, int A, const std::string& mosh_path) {
    if (A < 3)
        throw Error("PairsAtRest: no A-2 system for A = " + std::to_string(A));
    const double lambda = 2. / (A - 2.), t = (A - 2.) / A;
    const auto quanta = [](int i) { return 2 * Shell::shells[i].getN() + Shell::shells[i].getL(); };
    int Emax = 0, Jmax = 0;
    for (const ShellPair& p : pairs) {
        Emax = std::max(Emax, quanta(p.i1) + quanta(p.i2));
        Jmax = std::max(Jmax, (Shell::shells[p.i1].getTwo_j() + Shell::shells[p.i2].getTwo_j()) / 2);
    }
    std::vector<EnergyShell> energy;
    for (int E = 0; E <= Emax; E++)
        energy.emplace_back(E);
    std::vector<std::vector<double>> R(pairs.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < pairs.size(); i++)
        R[i] = pair_overlaps(energy[quanta(pairs[i].i1) + quanta(pairs[i].i2)], Shell::shells[pairs[i].i1], Shell::shells[pairs[i].i2], mosh_path);

    for (auto& one : result)
        one.resize(pairs.size());
    for (auto* list : {&weights, &numbers})
        for (auto& one : *list)
            one.assign(pairs.size(), 0.);
    for (int kind = 0; kind < 2; kind++) { // like nucleons, neutron and proton
        std::vector<Level> levels(Emax + 1);
        for (size_t i = 0; i < pairs.size(); i++) {
            const ShellPair& p = pairs[i];
            if (kind == 0 ? p.pp == 0. && p.nn == 0. : p.np == 0.)
                continue;
            const int E = quanta(p.i1) + quanta(p.i2);
            Level& level = levels[E];
            level.pairs.push_back(i);
            level.v.push_back(R[i]);
            const double factor = kind == 1 || p.i1 == p.i2 ? M_SQRT1_2 : 1.; // the overlaps have the norm 1 for each T, sqrt(2) for two nucleons in the same shell
            for (size_t s = 0; s < energy[E].states.size(); s++) {
                const ProjectedLinks::State& st = energy[E].states[s];
                for (int J = 0; J <= 2 * std::min(st.j, st.L); J++)
                    level.v.back()[energy[E].offset[s] + J] *= kind == 0 && st.T == 0 ? 0. : factor;
            }
        }
        std::vector<Lowering> operators(Emax + 1);
        for (int E = 1; E <= Emax; E++)
            operators[E] = lower(energy[E], levels[E], energy[E - 1], levels[E - 1], Jmax);

        for (int type : kind == 0 ? std::vector<int>{PP, NN} : std::vector<int>{NP}) {
            // the density of the shells, and what is added to it for every k
            std::vector<ByJ> density(Emax + 1), W;
            double number = 0.;
            for (int E = 0; E <= Emax; E++) {
                const Level& level = levels[E];
                density[E].assign(Jmax + 1, Block(level.pairs.size(), level.pairs.size()));
                for (size_t a = 0; a < level.pairs.size(); a++) {
                    const ShellPair& p = pairs[level.pairs[a]];
                    const double w = type == NP ? p.np : (type == PP ? p.pp : p.nn) * (p.i1 == p.i2 ? 2. : 1.); // probability that both states are occupied
                    const int j1 = Shell::shells[p.i1].getTwo_j(), j2 = Shell::shells[p.i2].getTwo_j();
                    for (int J = std::abs(j1 - j2) / 2; J <= (j1 + j2) / 2; J++)
                        if (type == NP || p.i1 != p.i2 || J % 2 == 0) {
                            density[E][J][a][a] = w;
                            number += (2 * J + 1) * w;
                        }
                }
            }
            if (number == 0.)
                continue;
            W = density;
            for (int k = 1; k <= Emax; k++) {
                double size = 0.;
                for (int E = 0; E <= Emax; E++) { // upwards: density[E+1] is still that of k-1
                    const size_t n = levels[E].pairs.size();
                    ByJ next(Jmax + 1, Block(n, n));
                    if (E < Emax) {
                        const size_t m = levels[E + 1].pairs.size();
#pragma omp parallel for schedule(dynamic, 1)
                        for (int J1 = 0; J1 <= Jmax; J1++)
                            for (int J = std::max(0, J1 - 1); J <= std::min(Jmax, J1 + 1); J++) {
                                const Block &b = operators[E + 1][J1][J - J1 + 1], &rho = density[E + 1][J];
                                Block product(n, m);
                                for (size_t f = 0; f < n; f++)
                                    for (size_t a = 0; a < m; a++)
                                        if (b[f][a] != 0.)
                                            for (size_t c = 0; c < m; c++)
                                                product[f][c] += b[f][a] * rho[a][c];
                                for (size_t f = 0; f < n; f++)
                                    for (size_t g = 0; g < n; g++) {
                                        double sum = 0.;
                                        for (size_t c = 0; c < m; c++)
                                            sum += product[f][c] * b[g][c];
                                        next[J1][f][g] += -lambda / k * sum;
                                    }
                            }
                    }
                    density[E] = std::move(next);
                    for (int J = 0; J <= Jmax; J++)
                        for (size_t i = 0; i < n * n; i++) {
                            W[E][J].x[i] += density[E][J].x[i];
                            size = std::max(size, std::fabs(density[E][J].x[i]));
                        }
                }
                if (size < 1e-14)
                    break;
            }
            double left = 0.;
            for (int E = 0; E <= Emax; E++) {
                const Level& level = levels[E];
                const size_t n = level.pairs.size();
                std::vector<Block> root(Jmax + 1);
                for (int J = 0; J <= Jmax; J++)
                    if (n > 0)
                        root[J] = square_root(W[E][J]);
                for (size_t a = 0; a < n; a++) {
                    std::vector<double>& out = result[type][level.pairs[a]];
                    const ShellPair& p = pairs[level.pairs[a]];
                    for (int J = 0; J <= Jmax; J++)
                        weights[type][level.pairs[a]] += (2 * J + 1) * W[E][J][a][a];
                    if ((type == PP ? p.pp : type == NN ? p.nn : p.np) == 0.)
                        continue;
                    out.assign(energy[E].size, 0.);
                    for (size_t s = 0; s < energy[E].states.size(); s++) {
                        const ProjectedLinks::State& st = energy[E].states[s];
                        const double scale = std::pow(t, -0.5 * (2 * st.N + st.L)) * (type == NP ? M_SQRT2 : 1.);
                        for (int J = std::abs(st.j - st.L); J <= std::min(st.j + st.L, Jmax); J++) {
                            const size_t i = energy[E].offset[s] + J - std::abs(st.j - st.L);
                            double sum = 0.;
                            for (size_t c = 0; c < n; c++)
                                sum += root[J][a][c] * level.v[c][i];
                            out[i] = scale * sum;
                            numbers[type][level.pairs[a]] += (type == NP ? 0.5 : 1.) * (2 * J + 1) * out[i] * out[i];
                        }
                    }
                    left += numbers[type][level.pairs[a]];
                }
            }
            if (std::fabs(left / number - 1.) > 1e-8) // the lowered states are not in the shells
                throw Error("PairsAtRest: the centre of mass of the nucleus is not in the state 0s");
        }
    }
}

} // namespace lca
