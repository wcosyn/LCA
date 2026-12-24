// Test: the one-body momentum distribution from the two-body one (manual, section "One-body distribution from the two-body one").
//
// n2(k, P, theta) is summed over spin and averaged over directions, so k, P and theta fix the momenta p, q of the two nucleons and the angle between them.
// The integral over q gives M(p), the number of pairs per p^2 dp with one given nucleon at p. In terms of density_iso_ob3 (Delta: its correlated part, per channel, not
// divided by a norm):
//  - mean field: M = (A-1)/2 times the mean field of the channel;
//  - two-body part: M = Delta/2 (np: the sum of np_p and np_n);
//  - three-body part, for every correlated pair and spectator: M = [ spectators * Delta + S ]/2. S is the momentum distribution of the spectator, which
//    the one-body calculation does not have. It vanishes at large p like the mean field, so M is known there. At small p: S = c_s R_0s^2 + c_p R_0p^2 for these
//    nuclei, and c_s + c_p is the norm of the term. For 4He c_p = 0; otherwise c_s and c_p follow from two momenta, and their sum and a third momentum are tested.
//  - np pairs with the odd multipoles, k = (k_n - k_p)/2: the integral over the proton (neutron) gives np_n (np_p) alone, not their average: (A-1) times the mean
//    field, and Delta. In the three-body part the nucleon at p is then either the one of the correlated pair, spectators * Delta at every p, or the spectator, S.
// The two calculations share the correlation functions and the brackets; the integrals and the sums over angular momenta and isospin are different.
#include "check.h"
#include "density_iso_ob3.h"
#include "driver.h"
#include "nucleus_iso.h"
#include "paths.h"
#include "spectator_density.h"
#include <gsl/gsl_integration.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

using lca::ObDistribution;
using lca::PairDensity;
using lca::SpectatorChannel;
using lca::SpectatorDensity;

struct Rule {
    std::vector<double> x, w;
    void add(int n, double a, double b) {
        gsl_integration_glfixed_table* table = gsl_integration_glfixed_table_alloc(n);
        for (int i = 0; i < n; i++) {
            double xi, wi;
            gsl_integration_glfixed_point(a, b, i, &xi, &wi, table);
            x.push_back(xi);
            w.push_back(wi);
        }
        gsl_integration_glfixed_table_free(table);
    }
};

/// M(p) of the mean field [0] and the two-body part [1] for pp, nn, np, and np with the proton at p, np with the neutron at p: (2/p) int dk dP k P n2(k, P, cos theta), cos theta = (p^2 - k^2 - P^2/4)/(k P)
static std::array<std::array<double, 5>, 2> marginal(const NucleusIso& nucleus, const options::Settings& s, double p) {
    std::array<std::array<double, 5>, 2> M{};
    const double Pmax = 6.;
    const int Kmax = PairDensity::largest_multipole(nucleus, s.corr.tensor, true);
    Rule ks;
    if (p > Pmax / 2) ks.add(24, p - Pmax / 2, p); // P > 2 |k - p|
    else ks.add(24, 0., p);
    ks.add(24, p, p + Pmax / 2);
    for (size_t i = 0; i < ks.x.size(); i++) {
        const double k = ks.x[i];
        Rule Ps;
        Ps.add(24, 2. * std::fabs(k - p), std::min(2. * (k + p), Pmax));
        const PairDensity density(nucleus, s, {k}, Ps.x, Kmax, lca::StateSelection(), true);
        for (size_t j = 0; j < Ps.x.size(); j++) {
            const double P = Ps.x[j], u = (p * p - k * k - P * P / 4) / (k * P);
            for (int part = 0; part < 2; part++)
                for (int type = 0; type < 5; type++) { // u is positive if the nucleon at p is the faster one
                    const auto value = [&](double cosine) { return density.at_angle(PairDensity::Type(PairDensity::PP + std::min(type, 2)), PairDensity::Part(part), cosine, j, 0); };
                    M[part][type] += 2. / p * ks.w[i] * Ps.w[j] * k * P * (type < 2 ? value(u) : type == 2 ? 0.5 * (value(u) + value(-u)) : value(type == 4 ? u : -u));
                }
        }
    }
    return M;
}

/// M(p) of the three-body part: int q^2 dq dcos(angle between p and q) n2(k, P, theta); orientation 1, -1: np pairs with the neutron, the proton at p, 0: average
static SpectatorDensity::Channels marginal(const SpectatorDensity& density, double p, double qmax, int orientation = 0) {
    SpectatorDensity::Channels M = {};
    Rule qs, us;
    qs.add(40, 0., std::min(p, qmax));
    if (qmax > p) qs.add(60, p, qmax);
    us.add(32, -1., 1.);
    for (size_t i = 0; i < qs.x.size(); i++)
        for (size_t j = 0; j < us.x.size(); j++) {
            const double q = qs.x[i], dot = p * q * us.x[j], k = 0.5 * std::sqrt(p * p + q * q - 2. * dot), P = std::sqrt(p * p + q * q + 2. * dot);
            const SpectatorDensity::Channels n = density.channels_at_angle(k, P, (orientation < 0 ? -0.5 : 0.5) * (p * p - q * q) / (k * P), orientation != 0);
            for (size_t c = 0; c < n.size(); c++) M[c] += qs.w[i] * q * q * us.w[j] * n[c];
        }
    return M;
}

int main() {
    char tmpl[] = "/tmp/lca_marginal_XXXXXX";
    const std::string cache = mkdtemp(tmpl);
    setenv("LCA_MOSH_DIR", DATA_MOSH_DIR, 1);
    setenv("LCA_CACHE_DIR", cache.c_str(), 1);
    paths::setup();
    const options::Settings standard, vmc{options::Central::VMC, {true, true, true}, 40., 10.};
    struct Case {
        int A, Z;
        options::Settings s;
    };
    for (const Case& c : std::vector<Case>{{4, 2, standard}, {7, 3, standard}, {12, 6, vmc}}) {
        NucleusIso nucleus(DATA_MOSH_DIR, cache, c.A, c.Z);
        const double nu = c.s.nu(c.A);
        const std::vector<double> ps = {0.3, 0.9, 1.6, 3., 4.};
        const ObDistribution one = density_iso_ob3(&nucleus, IsoMatrixElement(1., 1., 1., 1.), c.s).compute(ps);
        // channel pp, nn, np_p, np_n of the correlated part, and its maximum
        const auto delta = [&](int channel, size_t i) { return one.values[channel][ObDistribution::CORR][i]; };
        const SpectatorDensity density(nucleus, c.s, 24.); // the hard core has 1e-5 of the norm above 12 fm^-1
        const SpectatorDensity::Channels norms = density.channel_norms();
        double worst[3] = {0., 0., 0.}, worst_low = 0., worst_np[2] = {0., 0.}, worst_np3 = 0., difference = 0.;
        std::vector<SpectatorDensity::Channels> S; // at the small momenta, for A > 4
        const auto spectators_of = [&](const SpectatorChannel& ch) { return (ch.spectator == 0 ? c.Z : c.A - c.Z) - (ch.partner == ch.spectator) - (ch.measured == ch.spectator); };
        const auto channel_of = [](const SpectatorChannel& ch) { return ch.partner == ch.measured ? ch.measured : 2 + ch.measured; }; // pp, nn, np_p, np_n: nucleon 2 is measured
        const auto R2s = [&](double p) { return 4. / std::sqrt(M_PI) * std::pow(nu, -1.5) * std::exp(-p * p / nu); }; // 0s function squared
        const auto R2p = [&](double p) { return 2. / 3. * p * p / nu * R2s(p); };
        for (size_t i = 0; i < ps.size(); i++) {
            const double p = ps[i];
            const auto pair = marginal(nucleus, c.s, p);
            for (int type = 0; type < 3; type++) {
                const auto channels = [&](ObDistribution::Column column) {
                    return type < 2 ? one.values[type][column][i] : one.values[2][column][i] + one.values[3][column][i];
                };
                const double mf = 0.5 * (c.A - 1) * channels(ObDistribution::MF), corr = 0.5 * channels(ObDistribution::CORR);
                if (p < 2.) worst[0] = std::max(worst[0], std::fabs(pair[0][type] / mf - 1.)); // it vanishes above
                worst[1] = std::max(worst[1], std::fabs(pair[1][type] / corr - 1.));
            }
            for (int nucleon = 0; nucleon < 2; nucleon++) { // np_p, np_n
                const double mf = (c.A - 1) * one.values[2 + nucleon][ObDistribution::MF][i], corr = one.values[2 + nucleon][ObDistribution::CORR][i];
                if (p < 2.) worst_np[0] = std::max(worst_np[0], std::fabs(pair[0][3 + nucleon] / mf - 1.));
                worst_np[1] = std::max(worst_np[1], std::fabs(pair[1][3 + nucleon] / corr - 1.));
                difference = std::max(difference, std::fabs(corr / one.values[3 - nucleon][ObDistribution::CORR][i] - 1.));
                const SpectatorDensity::Channels ordered = marginal(density, p, 20., 2 * nucleon - 1);
                for (int n = 0; n < SpectatorChannel::COUNT; n++) {
                    const SpectatorChannel ch = SpectatorChannel::at(n);
                    if (ch.type() != 2 || ch.measured != nucleon || spectators_of(ch) == 0) continue;
                    worst_np3 = std::max(worst_np3, std::fabs(ordered[n] / (spectators_of(ch) * delta(channel_of(ch), i)) - 1.));
                }
            }
            const SpectatorDensity::Channels three = marginal(density, p, 20.);
            if (c.A > 4 && p < 2.5) {
                S.emplace_back();
                for (int n = 0; n < SpectatorChannel::COUNT; n++) S.back()[n] = 2. * three[n] - spectators_of(SpectatorChannel::at(n)) * delta(channel_of(SpectatorChannel::at(n)), i);
                continue;
            }
            for (int n = 0; n < SpectatorChannel::COUNT; n++) {
                const SpectatorChannel ch = SpectatorChannel::at(n);
                const int spectators = spectators_of(ch);
                const double expected = 0.5 * (spectators * delta(channel_of(ch), i) + (c.A == 4 ? norms[n] * R2s(p) : 0.)); // A > 4: S vanishes at these p
                if (spectators == 0) CHECK(std::fabs(three[n]) < 1e-12);
                else worst[2] = std::max(worst[2], std::fabs(three[n] / expected - 1.));
            }
        }
        if (!S.empty()) {
            const double a = R2s(ps[0]), b = R2p(ps[0]), d = R2s(ps[1]), e = R2p(ps[1]);
            for (int n = 0; n < SpectatorChannel::COUNT; n++) {
                const double cs = (S[0][n] * e - S[1][n] * b) / (a * e - b * d), cp = (S[1][n] * a - S[0][n] * d) / (a * e - b * d);
                // a spectator of the other kind than the two correlated nucleons: no exchange, S follows the numbers of nucleons in the shells
                const SpectatorChannel ch = SpectatorChannel::at(n);
                const int others = ch.spectator == 0 ? c.Z : c.A - c.Z;
                if (ch.partner == ch.measured && ch.spectator != ch.measured) CHECK_NEAR(cs, norms[n] * 2. / others, 1e-6 * std::fabs(norms[n]));
                const double third = cs * R2s(ps[2]) + cp * R2p(ps[2]), size = std::fabs(cs) * R2s(ps[2]) + std::fabs(cp) * R2p(ps[2]);
                worst_low = std::max(worst_low, std::fabs(cs + cp - norms[n]) / (std::fabs(cs) + std::fabs(cp)));
                worst_low = std::max(worst_low, std::fabs(S[2][n] - third) / size);
            }
            std::cout << "[test] A = " << c.A << ", spectators at small p: deviation of the norm and of the value at " << ps[2] << " fm^-1: " << worst_low << std::endl;
            CHECK(worst_low < 1e-6);
        }
        std::cout << "[test] A = " << c.A << ", one-body distribution from the two-body one, largest relative deviation: mean field " << worst[0] << ", two-body part " << worst[1]
                  << ", three-body part " << worst[2] << std::endl;
        std::cout << "[test] A = " << c.A << ", np_p and np_n apart: mean field " << worst_np[0] << ", two-body part " << worst_np[1] << ", three-body part " << worst_np3
                  << " (difference of the two " << difference << ")" << std::endl;
        CHECK(worst_np[0] < 1e-8);
        CHECK(worst_np[1] < 1e-8);
        CHECK(worst_np3 < 1e-5);
        CHECK((difference > 0.05) == (2 * c.Z != c.A));
        CHECK(worst[0] < 1e-8);
        CHECK(worst[1] < 1e-8);
        CHECK(worst[2] < 1e-5); // relative to the value itself, which is small at 4 fm^-1
    }
    return test_report();
}
