#include "shifted_products.h"
#include "correlation_functions.h"

#include <gsl/gsl_sf_coupling.h>
#include <algorithm>
#include <cmath>

namespace lca {
namespace shifted {

void harmonics(int lmax, double c, double* out) {
    const double s = std::sqrt(std::max(0., 1. - c * c));
    double diagonal = 1. / std::sqrt(4. * M_PI);
    for (int m = 0; m <= lmax; m++) {
        if (m)
            diagonal *= -s * std::sqrt((2. * m + 1.) / (2. * m));
        out[harmonic(m, m)] = diagonal;
        for (int l = m + 1; l <= lmax; l++) {
            const double f = std::sqrt((4. * l * l - 1.) / (l * l - m * m));
            double value = c * out[harmonic(l - 1, m)];
            if (l > m + 1)
                value -= std::sqrt(((l - 1.) * (l - 1.) - m * m) / (4. * (l - 1.) * (l - 1.) - 1.)) * out[harmonic(l - 2, m)];
            out[harmonic(l, m)] = f * value;
        }
    }
}

void harmonics(int lmax, int number, const double* c, const std::vector<double*>& out) {
    std::vector<double> diagonal(number, 1. / std::sqrt(4. * M_PI));
    for (int m = 0; m < (int)out.size(); m++) {
        double* first = out[m];
        for (int j = 0; j < number; j++) {
            if (m)
                diagonal[j] *= -std::sqrt(std::max(0., 1. - c[j] * c[j])) * std::sqrt((2. * m + 1.) / (2. * m));
            first[j] = std::fabs(diagonal[j]) < NEGLIGIBLE ? 0. : diagonal[j];
        }
        for (int l = m + 1; l <= lmax; l++) {
            const double f = std::sqrt((4. * l * l - 1.) / (l * l - m * m)), g = l > m + 1 ? std::sqrt(((l - 1.) * (l - 1.) - m * m) / (4. * (l - 1.) * (l - 1.) - 1.)) : 0.;
            double* here = first + (l - m) * number;
            const double *before = here - number, *second = l > m + 1 ? before - number : before;
#pragma omp simd
            for (int j = 0; j < number; j++)
                here[j] = f * (c[j] * before[j] - g * second[j]);
            for (int j = 0; j < number; j++)
                if (std::fabs(here[j]) < NEGLIGIBLE)
                    here[j] = 0.;
        }
    }
}

std::vector<Index> indices(int m, int degree) {
    std::vector<Index> list;
    for (int d = m; d <= degree; d++)
        for (int l = d; l >= m; l -= 2)
            list.push_back({l, (d - l) / 2});
    return list;
}

int count(int m, int degree) {
    int sum = 0;
    for (int d = m; d <= degree; d++)
        sum += (d - m) / 2 + 1;
    return sum;
}

int count(int m, int degree, int odd) {
    int sum = 0;
    for (int d = m + ((m + odd) & 1); d <= degree; d += 2)
        sum += (d - m) / 2 + 1;
    return sum;
}

std::vector<double> tensor_expansion(const Function& f, double nu) {
    const int nmax = (f.degree() - f.lp) / 2;
    std::vector<double> c(nmax + 1, 0.), R(f.n + 1), Rp(nmax + 1);
    const Nodes rule = oscillator_rule(f.degree() + 2, nu);
    for (size_t i = 0; i < rule.x.size(); i++) {
        oscillator(f.n, f.l, rule.x[i], nu, R.data());
        oscillator(nmax, f.lp, rule.x[i], nu, Rp.data());
        for (int n = 0; n <= nmax; n++)
            c[n] += rule.w[i] * rule.x[i] * rule.x[i] * R[f.n] * Rp[n];
    }
    return c;
}

Shifted::Shifted(int degree, int lmax, double nu)
    : nu(nu), lmax(lmax), radial(oscillator_rule(degree / 2 + 2, 2. * nu)), angle(gauss_legendre(degree + 2, -1., 1.)), points(radial.x.size() * angle.x.size()) {
    const int nmax = degree / 2;
    chi.resize(degree + 1);
    std::vector<double> R(nmax + 1);
    for (int l = 0; l <= degree; l++) {
        chi[l].resize((nmax + 1) * radial.x.size());
        for (size_t i = 0; i < radial.x.size(); i++) {
            oscillator(nmax, l, radial.x[i], 2. * nu, R.data());
            for (int n = 0; n <= nmax; n++)
                chi[l][n * radial.x.size() + i] = 2. * M_PI * R[n] * radial.w[i];
        }
    }
    stride = (degree + 4) / 4 * 4;
    theta.assign((degree + 1) * angle.x.size() * stride, 0.);
    std::vector<double> Y(harmonic(degree + 1, 0));
    for (size_t j = 0; j < angle.x.size(); j++) {
        harmonics(degree, angle.x[j], Y.data());
        for (int m = 0; m <= degree; m++)
            for (int l = m; l <= degree; l++)
                theta[(m * angle.x.size() + j) * stride + l - m] = Y[harmonic(l, m)] * angle.w[j];
    }
}

Shifted::Values Shifted::values(double xi) const {
    Values v;
    const int number = harmonic(lmax + 1, 0);
    v.Yminus.assign(number, std::vector<double>(points));
    v.Yplus.assign(number, std::vector<double>(points));
    std::vector<double> Y(number);
    for (size_t i = 0, k = 0; i < radial.x.size(); i++) {
        for (size_t j = 0; j < angle.x.size(); j++, k++) {
            const double r = radial.x[i], z = r * angle.x[j], perpendicular = r * r * (1. - angle.x[j] * angle.x[j]);
            for (int side = 0; side < 2; side++) {
                const double shifted = z + (side ? 0.5 : -0.5) * xi, d = std::sqrt(perpendicular + shifted * shifted);
                (side ? v.plus : v.minus).push_back(d);
                harmonics(lmax, d > 0. ? shifted / d : 1., Y.data());
                for (int h = 0; h < number; h++)
                    (side ? v.Yplus : v.Yminus)[h][k] = Y[h];
            }
        }
    }
    return v;
}

std::vector<double> Shifted::function(const Function& f, const std::vector<double>& r) const {
    std::vector<double> R(f.n + 1), out(points);
    for (size_t k = 0; k < points; k++) {
        oscillator(f.n, f.l, r[k], nu, R.data());
        out[k] = R[f.n] * (f.tensor ? r[k] * r[k] : 1.);
    }
    return out;
}

const std::vector<double>& Shifted::coupled(Values& v, int la, int lb, int K, int m) const {
    if (v.projection != m) {
        v.B.clear();
        v.projection = m;
    }
    const auto found = v.B.insert({{{la, lb, K}}, {}});
    std::vector<double>& B = found.first->second;
    if (!found.second)
        return B;
    B.assign(points, 0.);
    for (int ma = std::max(-la, m - lb); ma <= std::min(la, m + lb); ma++) {
        const int mb = ma - m;
        const double three = gsl_sf_coupling_3j(2 * la, 2 * K, 2 * lb, -2 * ma, 2 * m, 2 * mb);
        if (three == 0.)
            continue;
        const double c = (2. * K + 1.) * sign(la - ma) * three * (ma < 0 ? sign(ma) : 1.) * (mb < 0 ? sign(mb) : 1.);
        const double *y = v.Yminus[harmonic(la, std::abs(ma))].data(), *z = v.Yplus[harmonic(lb, std::abs(mb))].data();
        for (size_t k = 0; k < points; k++)
            B[k] += c * y[k] * z[k];
    }
    return B;
}

void Shifted::project(const std::vector<double>& f, const std::vector<double>& g, const std::vector<double>& B, int m, const std::vector<Index>& list, int number, double* out) const {
    const int nr = radial.x.size(), nc = angle.x.size(), degree = number ? list[number - 1].degree() : -1;
    std::array<double, 128> partial;
    static thread_local std::vector<double> rows;
    rows.resize((degree + 1) * nr);
    const double* harmonic_m = &theta[m * nc * stride]; // [angle][l-m]
    for (int i = 0; i < nr; i++) {
        const double *x = &f[i * nc], *y = &g[i * nc], *z = &B[i * nc];
#pragma omp simd
        for (int j = 0; j < nc; j++)
            partial[j] = x[j] * y[j] * z[j];
        for (int first = 0; first <= degree - m; first += 8) { // 8 values of l at a time
            Four a = {}, b = {};
            const bool both = first + 4 <= degree - m;
            for (int j = 0; j < nc; j++) {
                const double* t = harmonic_m + j * stride + first;
                a += partial[j] * *four(t);
                if (both)
                    b += partial[j] * *four(t + 4);
            }
            for (int l = first; l < std::min(first + 8, degree - m + 1); l++)
                rows[(l + m) * nr + i] = l < first + 4 ? a[l - first] : b[l - first - 4];
        }
    }
    for (int k = 0; k < number; k++) {
        const double *x = &rows[list[k].l * nr], *y = &chi[list[k].l][list[k].n * nr];
        double sum = 0.;
#pragma omp simd reduction(+ : sum)
        for (int i = 0; i < nr; i++)
            sum += x[i] * y[i];
        out[k] = sum;
    }
}

CorrelationProducts::CorrelationProducts(const options::Settings& s, int degree, double refine)
    : settings(s), refine(refine), umax(0.5 * (11. + refine)), v(gauss_legendre((int)(refine * (20. + 0.7 * degree)), 0., 1.)) {}

std::array<double, 3> CorrelationProducts::functions(double r) const {
    const bool hard = settings.central == options::Central::HardCore;
    return {{!settings.corr.central ? 0. : hard ? min_central_fit_Hard(r)
                                                : min_central_fit_VMC(r),
             settings.corr.tensor && r > 0. ? tensor_fit(r) / (r * r) : 0., settings.corr.spinisospin ? spinisospin_fit(r) : 0.}};
}

void CorrelationProducts::products(const std::array<double, 3>& f, const std::array<double, 3>& g, double weight, double mirror, double* out) {
    out[0] = (weight + mirror) * (f[0] + g[0] + f[0] * g[0]);
    out[1] = weight * f[1] + mirror * g[1];
    out[2] = (weight + mirror) * f[1] * g[1];
    out[3] = weight * f[2] + mirror * g[2];
    out[4] = (weight + mirror) * f[2] * g[2];
    out[5] = weight * f[0] * g[1] + mirror * f[1] * g[0];
    out[6] = weight * f[0] * g[2] + mirror * f[2] * g[0];
    out[7] = weight * f[1] * g[2] + mirror * f[2] * g[1];
    for (int e = 0; e < ANGULAR; e++) // products with denormal numbers take a hundred times longer
        if (std::fabs(out[e]) < NEGLIGIBLE)
            out[e] = 0.;
}

void CorrelationProducts::at(double xi, Values& out) const {
    const double part = std::min(0.5 * xi / umax, 1.);
    Nodes rho = gauss_legendre((int)(refine * (10 + 24 * part)), 0.5 * xi - part * umax, 0.5 * xi);
    const Nodes rest = gauss_legendre((int)(refine * 34), 0.5 * xi, 0.5 * xi + umax);
    rho.x.insert(rho.x.end(), rest.x.begin(), rest.x.end());
    rho.w.insert(rho.w.end(), rest.w.begin(), rest.w.end());
    out.rho = std::move(rho.x);
    out.weight = std::move(rho.w);
    const int np = out.rho.size(), nv = angles();
    out.cosines.assign(np * nv, 1.);
    for (auto& w : out.W)
        w.assign(np * nv * ANGULAR, 0.);
    for (int i = 0; i < np; i++) {
        const double at = out.rho[i], low = std::fabs(at - 0.5 * xi), high = std::min(std::sqrt(at * at + 0.25 * xi * xi), umax);
        if (high <= low)
            continue;
        for (int j = 0; j < nv; j++) {
            const double u = low + (high - low) * v.x[j], d = std::sqrt(2. * at * at + 0.5 * xi * xi - u * u);
            const double weight = 2. * M_PI * v.w[j] * 2. * u * (high - low) / (at * xi);
            const std::array<double, 3> f = functions(u), g = functions(d);
            for (int parity = 0; parity < 2; parity++)
                products(f, g, weight, parity ? -weight : weight, &out.W[parity][(i * nv + j) * ANGULAR]);
            out.cosines[i * nv + j] = std::max(0., 1. - (high - low) * v.x[j] * (u + low) / (at * xi));
        }
    }
}

} // namespace shifted
} // namespace lca
