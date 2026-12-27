#include "pair_separation.h"
#include "dot.h"
#include "lca_error.h"
#include "pair_waves.h"
#include <algorithm>
#include <cmath>

namespace lca {

namespace {
/// Values of all functions on a grid with equal steps, interpolated with polynomials through 6 points
class WaveTable {
public:
    static constexpr int POINTS = 6;
    static constexpr double STEP = 0.01;

    WaveTable(const std::vector<SeparationWave>& waves, double range) : number(waves.size()), size(int(range / STEP) + POINTS + 2), values(size_t(size) * number) {
#pragma omp parallel for schedule(static)
        for (int i = 0; i < size; i++)
            for (size_t w = 0; w < number; w++) values[i * number + w] = waves[w].f(i * STEP);
    }

    /// Values of all functions at r @param r the point, at most the range @param[out] out one value per function
    void get(double r, double* out) const {
        const double z = r / STEP;
        const int first = std::max(0, std::min(int(z) - POINTS / 2 + 1, size - POINTS));
        const double y = z - first;
        std::array<double, POINTS> weight;
        for (int i = 0; i < POINTS; i++) {
            weight[i] = 1.;
            for (int j = 0; j < POINTS; j++)
                if (j != i) weight[i] *= (y - j) / (i - j);
        }
        const double* v = values.data() + size_t(first) * number;
#pragma omp simd
        for (size_t w = 0; w < number; w++) out[w] = weight[0] * v[w] + weight[1] * v[number + w] + weight[2] * v[2 * number + w] + weight[3] * v[3 * number + w] + weight[4] * v[4 * number + w] + weight[5] * v[5 * number + w];
    }

private:
    size_t number;
    int size;
    std::vector<double> values;
};
} // namespace

std::vector<std::vector<double>> close_products(const std::vector<SeparationWave>& waves, const std::vector<std::array<int, 2>>& pairs, double limit, double range, const std::vector<double>& q, int refine) {
    if (!(limit > 0.))
        throw Error("close_products: the largest separation must be positive");
    int lmax = 0;
    for (const std::array<int, 2>& p : pairs) {
        if (waves.at(p[0]).l != waves.at(p[1]).l)
            throw Error("close_products: the two functions must have the same orbital angular momentum");
        lmax = std::max(lmax, waves[p[0]].l);
    }
    std::vector<std::vector<double>> result(pairs.size(), std::vector<double>(q.size(), 0.));
    if (pairs.empty() || q.empty())
        return result;
    limit = std::min(limit, range);
    const auto nodes = [&](double length) { return refine * (16 + int(5. * length)); };
    std::vector<Nodes> rules; // [n], on (0, 1)
    for (int n = 0; n <= nodes(1.5 * limit); n++)
        rules.push_back(n < 16 ? Nodes() : gauss_legendre(n, 0., 1.));
    const WaveTable table(waves, range);

    Nodes x; // displacement
    for (const std::array<double, 2>& part : {std::array<double, 2>{{0., 2. * limit}}, std::array<double, 2>{{2. * limit, 2. * range}}}) {
        const double length = part[1] - part[0];
        if (length <= 0.)
            continue;
        const Nodes piece = gauss_legendre(refine * (40 + int(0.55 * q.back() * length + 4. * length)), part[0], part[1]);
        x.x.insert(x.x.end(), piece.x.begin(), piece.x.end());
        x.w.insert(x.w.end(), piece.w.begin(), piece.w.end());
    }

    std::vector<std::vector<double>> inner(pairs.size(), std::vector<double>(x.x.size(), 0.)); // integrals over r and the angle
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t ix = 0; ix < x.x.size(); ix++) {
        const double d = x.x[ix], half = 0.5 * d;
        const size_t number = waves.size();
        std::vector<double> small(number), large(number), legendre(lmax + 1, 1.), sums(pairs.size(), 0.);
        const double middle = std::min(half, limit);
        for (const std::array<double, 2>& part : {std::array<double, 2>{{0., middle}}, std::array<double, 2>{{middle, limit}}}) {
            const double length = part[1] - part[0];
            if (length <= 0.)
                continue;
            const Nodes& r = rules.at(nodes(length));
            for (size_t ir = 0; ir < r.x.size(); ir++) {
                const double R = part[0] + length * r.x[ir], sum = 2. * R * R + 2. * half * half, upper = std::sqrt(0.5 * sum);
                const double lower = std::max(std::fabs(R - half), std::sqrt(std::max(0., sum - range * range))); // the larger distance is below the range
                if (lower >= upper)
                    continue;
                const Nodes& u = rules.at(nodes(upper - lower));
                for (size_t i = 0; i < u.x.size(); i++) {
                    const double near = lower + (upper - lower) * u.x[i], far = std::sqrt(sum - near * near);
                    const double c = std::max(-1., std::min(1., (R * R - half * half) / (near * far)));
                    if (lmax > 0) legendre[1] = c;
                    for (int l = 2; l <= lmax; l++) legendre[l] = ((2. * l - 1.) * c * legendre[l - 1] - (l - 1.) * legendre[l - 2]) / l;
                    table.get(near, small.data());
                    table.get(far, large.data());
                    const double weight = length * r.w[ir] * R * (upper - lower) * u.w[i] * near / d; // r^2 dr 1/2 dcos(theta), dcos(theta) = 2 u du/(r x)
                    for (size_t p = 0; p < pairs.size(); p++) {
                        const int A = pairs[p][0], B = pairs[p][1];
                        sums[p] += weight * legendre[waves[A].l] * (small[A] * large[B] + large[A] * small[B]); // both signs of cos(theta)
                    }
                }
            }
        }
        for (size_t p = 0; p < pairs.size(); p++) inner[p][ix] = sums[p];
    }

#pragma omp parallel
    {
        std::vector<double> kernel(x.x.size());
#pragma omp for schedule(static)
        for (size_t iq = 0; iq < q.size(); iq++) {
            for (size_t ix = 0; ix < x.x.size(); ix++) {
                const double z = q[iq] * x.x[ix];
                kernel[ix] = 2. / M_PI * x.w[ix] * x.x[ix] * x.x[ix] * (z < 1e-4 ? 1. - z * z / 6. : std::sin(z) / z);
            }
            for (size_t p = 0; p < pairs.size(); p++)
                result[p][iq] = dot(inner[p].data(), kernel.data(), kernel.size());
        }
    }
    return result;
}

} // namespace lca
