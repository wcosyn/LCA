// Test of the part of n2(k, P) that comes from pairs at small separation (lca::close_products, lca::PairDensity::close):
//  - oscillator functions: closed forms for l = 0 (Gaussians) and l = 1, for every limit; the limit to all separations; the integral over q is int_0^a r^2 dr f_i f_j,
//  - PairDensity: a large separation gives get(), for open and closed shells, single correlations, without the motion of the centre of mass, Woods-Saxon functions and a selection,
//  - 4He: the relative 0s state with the correlation operator written out, transformed with a rule in the angle (the other variables than in the library),
//  - number of close pairs of the mean field from the integral over k and P = the number from the pair states; finer rules.
#include "check.h"
#include "correlation_functions.h"
#include "driver.h"
#include "lca_error.h"
#include "nucleus_iso.h"
#include "pair_density.h"
#include "pair_separation.h"
#include "pair_waves.h"
#include "projected_links.h"
#include <gsl/gsl_sf_bessel.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

using lca::PairDensity;

static lca::SeparationWave wave(int n, int l, double nu) {
    return {l, [=](double r) { std::vector<double> R(n + 1); lca::oscillator(n, l, r, nu, R.data()); return R[n]; }};
}

/// int_0^a f(r) dr
static double integral(double a, const std::function<double(double)>& f) {
    const lca::Nodes r = lca::gauss_legendre(120, 0., a);
    double sum = 0.;
    for (size_t i = 0; i < r.x.size(); i++) sum += r.w[i] * f(r.x[i]);
    return sum;
}

/// Closed forms: the Wigner distributions of 0s and 0p oscillator states, averaged over the angle and m, are Gaussians times 1 and (2/3 (nu r^2 + q^2/nu) - 1)
static void closed_forms() {
    const double nu = 0.4;
    const std::vector<double> q = {0., 0.3, 1.1, 2.2, 3.5};
    const std::vector<lca::SeparationWave> waves = {wave(0, 0, nu), wave(0, 1, nu), wave(1, 0, nu), wave(3, 2, nu), wave(2, 2, nu)};
    for (const double a : {0.4, 1.77, 5.}) {
        const std::vector<std::vector<double>> w = lca::close_products(waves, {{0, 0}, {1, 1}}, a, 14., q);
        for (size_t i = 0; i < q.size(); i++) {
            const double gauss = 16. / M_PI * std::exp(-q[i] * q[i] / nu);
            CHECK_NEAR(w[0][i], gauss * integral(a, [&](double r) { return r * r * std::exp(-nu * r * r); }), 1e-13);
            CHECK_NEAR(w[1][i], gauss * integral(a, [&](double r) { return r * r * std::exp(-nu * r * r) * (2. / 3. * (nu * r * r + q[i] * q[i] / nu) - 1.); }), 1e-13);
        }
    }
    // all separations, and the integral over q
    const std::vector<std::vector<double>> all = lca::close_products(waves, {{0, 2}, {3, 4}, {2, 2}}, 100., 18., q);
    const auto transform = [&](int i, double p) { return std::sqrt(2. / M_PI) * integral(18., [&](double r) { return r * r * gsl_sf_bessel_jl(waves[i].l, p * r) * waves[i].f(r); }); };
    for (size_t i = 0; i < q.size(); i++) {
        CHECK_NEAR(all[0][i], transform(0, q[i]) * transform(2, q[i]), 1e-12);
        CHECK_NEAR(all[1][i], transform(3, q[i]) * transform(4, q[i]), 1e-12);
        CHECK_NEAR(all[2][i], transform(2, q[i]) * transform(2, q[i]), 1e-12);
    }
    std::vector<double> fine;
    for (int i = 0; i <= 240; i++) fine.push_back(0.05 * i);
    const std::vector<std::vector<double>> some = lca::close_products(waves, {{0, 2}, {3, 4}, {1, 1}}, 1.5, 18., fine);
    const int left[] = {0, 3, 1}, right[] = {2, 4, 1};
    for (int p = 0; p < 3; p++) {
        double sum = 0.;
        for (size_t i = 0; i < fine.size(); i++) sum += 0.05 * fine[i] * fine[i] * some[p][i] * (i + 1 == fine.size() ? 0.5 : 1.);
        CHECK_NEAR(sum, integral(1.5, [&](double r) { return r * r * waves[left[p]].f(r) * waves[right[p]].f(r); }), 2e-3); // oscillating tail above q = 12
    }
    bool thrown = false;
    try { lca::close_products(waves, {{0, 1}}, 1., 14., q); } catch (const lca::Error&) { thrown = true; }
    CHECK(thrown);
}

static const std::vector<double> ks = {0., 0.4, 1.1, 1.9, 3.3, 4.8}, Ps = {0., 0.7, 1.6};

/// A separation larger than the nucleus gives everything
static void everything(int A, int Z, options::Settings s, const lca::StateSelection& selection = lca::StateSelection()) {
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus({A, Z, ""}, s);
    const PairDensity d(*nucleus, s, ks, Ps, 2, selection, false, true, 40.);
    double largest = 0., error = 0.;
    for (const PairDensity::Type type : {PairDensity::PP, PairDensity::NN, PairDensity::NP, PairDensity::ALL})
        for (const PairDensity::Part part : {PairDensity::MF, PairDensity::TWO_BODY})
            for (size_t iP = 0; iP < Ps.size(); iP++)
                for (size_t ik = 0; ik < ks.size(); ik++) {
                    const double value = d.get(type, part, 0, iP, ik), scale = ks[ik] < 3. ? 1e-6 : 1e-4;
                    largest = std::max(largest, std::fabs(value));
                    error = std::max(error, std::fabs(d.close(type, part, iP, ik) - value));
                    CHECK_NEAR(d.close(type, part, iP, ik), value, scale * std::fabs(value) + 1e-9 * largest);
                }
    std::cout << A << " " << Z << " " << s.tag() << ": all separations, largest error " << error / largest << " of the maximum\n";
}

/// 4He, written out: two nucleons in 0s, relative 0s, S = 1, T = 0 (3 np pairs) and S = 0, T = 1 (one pair of every type)
static void helium(double a) {
    const options::Settings s;
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus({4, 2, ""}, s);
    const PairDensity d(*nucleus, s, ks, {0.6}, 0, lca::StateSelection(), false, false, a);
    const double nu = s.nu(4), root = std::sqrt(2.);
    const auto phi = [&](double r) { return 2. * std::pow(nu * nu * nu / M_PI, 0.25) * std::exp(-0.5 * nu * r * r); };
    const auto swave = [&](double r) { return phi(r) * (1. + lca::min_central_fit_Hard(r) - 3. * lca::spinisospin_fit(r)); };
    const auto dwave = [&](double r) { return -3. * std::sqrt(8.) * phi(r) * lca::tensor_fit(r); };
    const double cm = phi(0.) * phi(0.) / std::pow(nu, 3) * std::exp(-0.36 / 2. / nu); // R_00(P/sqrt2)^2 in momentum space
    const lca::Nodes x = lca::gauss_legendre(240, 0., 18.), r = lca::gauss_legendre(120, 0., a / root), c = lca::gauss_legendre(80, 0., 1.);
    std::vector<double> bare(x.x.size(), 0.), S(x.x.size(), 0.), D(x.x.size(), 0.);
    for (size_t i = 0; i < x.x.size(); i++)
        for (size_t j = 0; j < r.x.size(); j++)
            for (size_t m = 0; m < c.x.size(); m++) {
                const double sum = r.x[j] * r.x[j] + 0.25 * x.x[i] * x.x[i], cross = r.x[j] * x.x[i] * c.x[m];
                const double plus = std::sqrt(sum + cross), minus = std::sqrt(std::max(sum - cross, 1e-300));
                const double cosine = (r.x[j] * r.x[j] - 0.25 * x.x[i] * x.x[i]) / (plus * minus), w = r.w[j] * r.x[j] * r.x[j] * c.w[m];
                bare[i] += w * phi(plus) * phi(minus);
                S[i] += w * swave(plus) * swave(minus);
                D[i] += w * dwave(plus) * dwave(minus) * (1.5 * cosine * cosine - 0.5);
            }
    for (size_t ik = 0; ik < ks.size(); ik++) {
        double b = 0., t = 0., u = 0.;
        for (size_t i = 0; i < x.x.size(); i++) {
            const double w = 2. / M_PI * x.w[i] * x.x[i] * x.x[i] * gsl_sf_bessel_j0(root * ks[ik] * x.x[i]) * cm;
            b += w * bare[i];
            t += w * S[i];
            u += w * D[i];
        }
        const double scale = 1e-5 * d.get(PairDensity::NP, PairDensity::MF, 0, 0, 0);
        CHECK_NEAR(d.close(PairDensity::PP, PairDensity::MF, 0, ik), b, scale);
        CHECK_NEAR(d.close(PairDensity::NN, PairDensity::TWO_BODY, 0, ik), t - b, scale);
        CHECK_NEAR(d.close(PairDensity::NP, PairDensity::MF, 0, ik), 4. * b, scale);
        CHECK_NEAR(d.close(PairDensity::NP, PairDensity::TWO_BODY, 0, ik), 4. * (t - b) + 3. * u, scale);
        CHECK(std::fabs(d.close(PairDensity::NP, PairDensity::TWO_BODY, 0, ik)) > 0.);
    }
}

/// Number of close mean-field pairs: integral over k and P against the pair states; and finer rules
static void numbers(int A, int Z, double a) {
    const options::Settings s;
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus({A, Z, ""}, s);
    std::vector<double> k, P;
    for (int i = 0; i <= 90; i++) k.push_back(0.05 * i);
    for (int i = 0; i <= 50; i++) P.push_back(0.1 * i);
    const PairDensity d(*nucleus, s, k, P, 0, lca::StateSelection(), false, false, a);
    const lca::ProjectedLinks& links = nucleus->projected_links();
    std::array<double, 3> expected = {{0., 0., 0.}};
    for (const auto& link : links.links()) {
        const auto &x = links.states()[link.a], &y = links.states()[link.b];
        if (x.T != y.T || x.l != y.l || x.j != y.j || x.N != y.N || x.L != y.L) continue;
        const lca::SeparationWave f = wave(x.n, x.l, s.nu(A)), g = wave(y.n, y.l, s.nu(A));
        const double overlap = (link.a == link.b ? 1. : 2.) * integral(a / std::sqrt(2.), [&](double r) { return r * r * f.f(r) * g.f(r); });
        for (size_t i = 0; i < link.s.size(); i++) {
            const IsoMatrixElement m = link.s[i] * (overlap * lca::angular(0, x.S, x.l, x.j, x.L, y.l, y.j, y.L, link.Jmin + (int)i));
            expected[0] += m.pp_res;
            expected[1] += m.nn_res;
            expected[2] += m.np_p_res + m.np_n_res;
        }
    }
    for (int type = 0; type < 3; type++) {
        double close = 0., all = 0.;
        for (size_t iP = 0; iP < P.size(); iP++)
            for (size_t ik = 0; ik < k.size(); ik++) {
                const double w = 0.05 * 0.1 * k[ik] * k[ik] * P[iP] * P[iP];
                close += w * d.close(PairDensity::Type(PairDensity::PP + type), PairDensity::MF, iP, ik);
                all += w * d.get(PairDensity::Type(PairDensity::PP + type), PairDensity::MF, 0, iP, ik);
            }
        std::cout << A << " " << Z << " " << PairDensity::names()[1 + type] << ": " << close << " of " << all << " mean-field pairs closer than " << a << " fm\n";
        CHECK_NEAR(close, expected[type], 2e-3 * expected[type]); // oscillation of the tail above the grid
        CHECK(close < 0.9 * all);
    }
}

int main() {
    closed_forms();
    options::Settings s, vmc, tensor, ws;
    vmc.central = options::Central::VMC;
    vmc.cm = true;
    tensor.corr = {false, true, false};
    ws.mean_field = options::MeanField::WoodsSaxon;
    everything(12, 6, s);
    everything(18, 8, vmc);
    everything(9, 4, tensor);
    everything(7, 3, ws);
    lca::StateSelection selection;
    selection.S = 1;
    selection.nA = 0;
    selection.nB = 1;
    everything(16, 8, s, selection);
    helium(2.5);
    helium(1.2);
    numbers(12, 6, 2.5);
    numbers(18, 8, 2.);
    return test_report();
}
