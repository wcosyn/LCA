#include "parts_at_rest.h"

#include "lca_error.h"
#include "options.h"
#include "sphbessel.h"

#include <algorithm>
#include <cmath>

namespace lca {

PartsAtRest::PartsAtRest(const NucleusIso& nucleus, const OscillatorReference& reference, const std::vector<double>& points, Space space) {
    const bool momentum = space == Space::Momentum;
    const int A = nucleus.getA();
    if (A < 3) throw Error("the distributions of the deuteron without the motion of the centre of mass are there for the oscillator mean field only"); // its relative wave function is needed
    rule = gauss_legendre(560, 0., momentum ? options::Grid::K_LIMIT : options::Grid::R_LIMIT);
    all = points;
    all.insert(all.end(), rule.x.begin(), rule.x.end());
    std::sort(all.begin(), all.end());
    for (double x : rule.x) node.push_back(position(x));
    const size_t n = all.size();
    const DensityAtRest mean_field(nucleus.mean_field(), A, nucleus.getZ(), nucleus.mean_field().nu(), space);
    for (int t = 0; t < 2; t++)
        for (double x : all) exact[t].push_back(mean_field.density(Species(t), x));
    // Change of the remainder: Fourier transform times (factor - 1), and back. A momentum distribution does not vanish at the end of the rule: smooth cut, the change is tiny there
    const Nodes q = gauss_legendre(560, 0., 40.); // the transform of a Woods-Saxon n(p) falls off as exp(-kappa x) only, a cut at 15 fm spoils n(p) above 7 fm^-1
    const size_t nq = q.x.size();
    const double nu = reference.settings.nu(A), width = 4. * A * (momentum ? 1. / nu : nu);
    bessel.resize(nq * n);
    factor.resize(nq);
    weight.resize(node.size());
    for (size_t i = 0; i < node.size(); i++) {
        const double edge = momentum ? std::max(rule.x[i] / options::Grid::K_LIMIT - 0.8, 0.) / 0.2 : 0.;
        weight[i] = rule.w[i] * rule.x[i] * rule.x[i] * std::pow(std::cos(0.5 * M_PI * edge), 2);
    }
#pragma omp parallel for
    for (size_t iq = 0; iq < nq; iq++) {
        const double l = q.x[iq] * q.x[iq] / width;
        factor[iq] = 2. / M_PI * q.w[iq] * q.x[iq] * q.x[iq] * std::expm1(l / (1. + 0.5 * l));
        for (size_t i = 0; i < n; i++) bessel[iq * n + i] = sph_bessel_jl(0, q.x[iq] * all[i]);
    }
}

size_t PartsAtRest::position(double x) const {
    return std::lower_bound(all.begin(), all.end(), x) - all.begin();
}

double PartsAtRest::integral(const std::vector<double>& values) const {
    double sum = 0.;
    for (size_t i = 0; i < node.size(); i++) sum += rule.w[i] * rule.x[i] * rule.x[i] * values[node[i]];
    return sum;
}

std::vector<double> PartsAtRest::correct(const MeanFields& mean_field, const Part& own, const Part& moving, const std::vector<double>& at_rest) const {
    const size_t n = all.size();
    std::vector<double> remainder(n), change(n, 0.), result(n);
    const double w = own.integral / mean_field.own.integral, wh = moving.integral / mean_field.moving.integral;
    for (size_t i = 0; i < n; i++) remainder[i] = own.values[i] - w * mean_field.own.values[i] - (moving.values[i] - wh * mean_field.moving.values[i]);
    for (size_t iq = 0; iq < factor.size(); iq++) {
        const double* const j = &bessel[iq * n];
        double F = 0.;
        for (size_t i = 0; i < node.size(); i++) F += weight[i] * j[node[i]] * remainder[node[i]];
        F *= factor[iq];
        for (size_t i = 0; i < n; i++) change[i] += F * j[i];
    }
    const std::vector<double>& I = exact[int(mean_field.species)];
    for (size_t i = 0; i < n; i++) result[i] = own.integral * I[i] + at_rest[i] - wh * mean_field.at_rest.values[i] + remainder[i] + change[i];
    return result;
}

std::vector<double> PartsAtRest::correct_mean_field(const MeanFields& mean_field, const Part& sum, const Part& own, const Part& moving, const Part& at_rest) const {
    const size_t n = all.size();
    const std::vector<double>& I = exact[int(mean_field.species)];
    const double w = mean_field.own.integral;
    std::vector<double> result(n);
    for (size_t i = 0; i < n; i++) {
        const double q = w * OscillatorReference::ratio(I[i], sum.values[i]), qh = OscillatorReference::ratio(mean_field.at_rest.values[i], mean_field.moving.values[i]);
        result[i] = own.values[i] * q + at_rest.values[i] - moving.values[i] * qh;
    }
    const double missing = own.integral * w / sum.integral + at_rest.integral - moving.integral - integral(result);
    for (size_t i = 0; i < n; i++) result[i] += missing * I[i];
    return result;
}

} // namespace lca
