// Test of lca::SpectatorDensity, the three-body part of n2(k, P, theta).
//
//  - The integral over k and P equals the norm per type of the measured pair (driver::pair_norms, from norm_iso_ob), closed and open shells.
//  - norm() equals the integral of the multipole K = 0 on a grid, and the multipoles are those of at_angle().
//  - The numerical settings: more nodes, a longer range and a finer table do not change the values.
//  - The values at given (k, P, theta) are tested in test_tbmd_threebody, against a calculation from Cartesian orbitals.
//  - A nucleus with two nucleons and a calculation without correlations have no three-body part; errors for momenta beyond pmax and an odd Kmax.
#include "check.h"
#include "driver.h"
#include "lca_error.h"
#include "nucleus_iso.h"
#include "paths.h"
#include "spectator_density.h"
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_legendre.h>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

using lca::PairDensity;
using lca::SpectatorDensity;

struct Case {
    int A, Z;
    options::Settings s;
};

template <class F>
static bool throws(F f) {
    try { f(); } catch (const lca::Error&) { return true; }
    return false;
}

int main() {
    char tmpl[] = "/tmp/lca_spectator_XXXXXX";
    const std::string cache = mkdtemp(tmpl);
    setenv("LCA_MOSH_DIR", DATA_MOSH_DIR, 1);
    setenv("LCA_CACHE_DIR", cache.c_str(), 1);
    paths::setup();

    const options::Settings standard, vmc{options::Central::VMC, {true, true, true}, 40., 10.}, tensor{options::Central::HardCore, {false, true, false}, 45., 25.},
        two{options::Central::HardCore, {false, true, true}, 45., 25.};
    for (const Case& c : std::vector<Case>{{3, 1, standard}, {4, 2, standard}, {7, 3, standard}, {9, 4, vmc}, {11, 5, tensor}, {15, 7, two}, {18, 8, standard}, {40, 20, standard}, {48, 20, vmc}}) {
        NucleusIso nucleus(DATA_MOSH_DIR, cache, c.A, c.Z);
        const SpectatorDensity density(nucleus, c.s, 1.);
        const driver::PairNorms norms = driver::pair_norms({c.A, c.Z, "test"}, c.s);
        double sum = 0.;
        for (int type = 0; type < 3; type++) {
            CHECK_NEAR(density.norm(PairDensity::Type(PairDensity::PP + type)), norms.three_body[type], 4e-7 * (norms.three_body[0] + norms.three_body[1] + norms.three_body[2]));
            sum += norms.two_body[type];
        }
        CHECK_NEAR(density.norm(PairDensity::ALL), 2. * (c.A - 2) * sum, 2e-7 * 2. * c.A * sum);
    }

    NucleusIso lithium(DATA_MOSH_DIR, cache, 7, 3);
    const SpectatorDensity density(lithium, standard, 12.);
    // integral over k (0 to 8) and P (0 to 8) with a Gauss-Legendre rule
    const int n = 60;
    gsl_integration_glfixed_table* rule = gsl_integration_glfixed_table_alloc(n);
    double integral[3] = {0., 0., 0.};
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double k, wk, P, wP;
            gsl_integration_glfixed_point(0., 8., i, &k, &wk, rule);
            gsl_integration_glfixed_point(0., 8., j, &P, &wP, rule);
            const std::vector<std::array<double, 3>> r = density.multipoles(k, P, 0);
            for (int type = 0; type < 3; type++) integral[type] += wk * k * k * wP * P * P * r[0][type];
        }
    for (int type = 0; type < 3; type++) {
        const double norm = density.norm(PairDensity::Type(PairDensity::PP + type));
        std::cout << "[test] 7Li " << PairDensity::names()[type + 1] << ": norm " << norm << ", integral up to 8 fm^-1 / norm " << integral[type] / norm << std::endl;
        CHECK_NEAR(integral[type] / norm, 1., 2e-3);
    }

    // multipoles from the angles, with many angles because of the peak at theta = 0
    gsl_integration_glfixed_table* fine = gsl_integration_glfixed_table_alloc(120);
    for (const std::array<double, 2>& p : std::vector<std::array<double, 2>>{{{0.4, 0.3}}, {{1., 1.9}}, {{2., 3.}}, {{3.1, 0.6}}, {{0., 1.}}, {{1.2, 0.}}, {{1e-4, 1.}}}) {
        const std::vector<std::array<double, 3>> r = density.multipoles(p[0], p[1], 6);
        CHECK(r.size() == 4);
        double largest = 0.;
        for (int type = 0; type < 3; type++) largest = std::max(largest, std::fabs(r[0][type]));
        for (int K = 0; K <= 6; K += 2) {
            double sum[4] = {0., 0., 0., 0.};
            for (int i = 0; i < 120; i++) {
                double u, w;
                gsl_integration_glfixed_point(-1., 1., i, &u, &w, fine);
                for (int type = 0; type < 4; type++) sum[type] += w * (2 * K + 1) * gsl_sf_legendre_Pl(K, u) * density.at_angle(PairDensity::Type(type), p[0], p[1], u);
            }
            for (int type = 0; type < 3; type++) CHECK_NEAR(r[K / 2][type], sum[type + 1], 1e-7 * largest);
            CHECK_NEAR(sum[0], sum[1] + sum[2] + sum[3], 1e-10 * largest);
        }
    }
    gsl_integration_glfixed_table_free(rule);
    gsl_integration_glfixed_table_free(fine);

    // numerical settings, with a d shell and the 1s shell
    NucleusIso calcium(DATA_MOSH_DIR, cache, 40, 20);
    SpectatorDensity::Accuracy better;
    better.nodes = 1.4;
    better.range = 1.2;
    better.step = 0.013;
    const SpectatorDensity a(calcium, standard, 7.5), b(calcium, standard, 7.5, better);
    double worst = 0., maximum = 0.;
    for (double k = 0.; k < 5.; k += 0.45)
        for (double P = 0.; P < 5.; P += 0.55)
            for (double u : {0., 0.6, 1.}) {
                const double x = a.at_angle(PairDensity::ALL, k, P, u), y = b.at_angle(PairDensity::ALL, k, P, u);
                maximum = std::max(maximum, std::fabs(y));
                worst = std::max(worst, std::fabs(x - y));
            }
    std::cout << "[test] 40Ca, finer rules: deviation " << worst / maximum << " of the maximum" << std::endl;
    CHECK(worst < 1e-8 * maximum);

    // no three-body part
    NucleusIso deuteron(DATA_MOSH_DIR, cache, 2, 1);
    CHECK(SpectatorDensity(deuteron, standard, 2.).at_angle(PairDensity::ALL, 0.5, 0.5, 1.) == 0.);
    CHECK(SpectatorDensity(lithium, {options::Central::HardCore, {false, false, false}, 45., 25.}, 2.).norm(PairDensity::ALL) == 0.);
    CHECK(throws([&] { density.at_angle(PairDensity::PP, 12., 5., 0.); }));
    CHECK(throws([&] { density.multipoles(1., 1., 3); }));
    return test_report();
}
