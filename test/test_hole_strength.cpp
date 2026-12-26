// Test: lca::HoleStrength (momentum distribution with the partner still in its shell) against
// (1) the mean field of lca::ShellPairDensity per channel;
// (2) the integrals of the terms with one correlation operator, from the projected links and radial integrals made here (tensor and open shells too);
// (3) 4He with central correlations: the overlap of the correlated pair with a partner in 0s1/2, as an integral over the momentum of the partner;
// (4) all shells of the table as occupied: linear + bound + blocked is nearly the complete correlated part, from below; blocked by the real shells only: less than the two-hole part;
// (5) the rest, ShellPairDensity minus linear minus bound (two holes), is positive at every momentum.
#include "check.h"
#include "correlation_functions.h"
#include "hole_strength.h"
#include "mean_field.h"
#include "one_body_density.h"
#include "pair_waves.h"
#include "paths.h"
#include "shell.h"
#include "tensor_me.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace {

double oscillator(int n, int l, double nu, double r) {
    lca::MeanField::Expansion c(n + 1, 0.);
    c[n] = 1.;
    return lca::radial_function(c, l, nu, r);
}

double central_function(const options::Settings& s, double r) { return s.hard() ? lca::min_central_fit_Hard(r) : lca::min_central_fit_VMC(r); }

/// 2 <l> of all pairs per channel, normalised as the mean field with 2 (np: 1 per species)
std::vector<double> linear_norms(int A, int Z, const options::Settings& s) {
    const double nu = s.nu(A);
    const lca::ProjectedLinks links(lca::shell_pairs(A, Z), paths::cache_dir());
    const lca::Nodes rule = lca::gauss_legendre(200, 0., 12. / std::sqrt(nu));
    std::vector<double> unit(4, 0.), sum(4, 0.);
    for (const auto& link : links.links()) {
        const lca::ProjectedLinks::State &a = links.states()[link.a], &b = links.states()[link.b];
        if (a.S != b.S || a.j != b.j || a.T != b.T || a.N != b.N || a.L != b.L) continue;
        double me = 0., tensor = 0.;
        lca::tensor_me(a.l, b.l, a.S, a.j, a.T, tensor);
        for (size_t i = 0; i < rule.x.size(); i++) {
            const double r = rule.x[i];
            double f = tensor * s.corr.tensor * lca::tensor_fit(r);
            if (a.l == b.l) f += s.corr.central * central_function(s, r) + s.corr.spinisospin * (4 * a.S - 3) * (4 * a.T - 3) * lca::spinisospin_fit(r);
            me += rule.w[i] * r * r * f * oscillator(a.n, a.l, nu, r) * oscillator(b.n, b.l, nu, r);
        }
        for (size_t J = 0; J < link.s.size(); J++)
            for (int c = 0; c < 4; c++) {
                sum[c] += (link.a == link.b ? 2. : 4.) * link.s[J].getValue(c) * me; // l on both sides; a link stands for (a,b) and (b,a)
                if (link.a == link.b) unit[c] += link.s[J].getValue(c);
            }
    }
    const double nucleons[4] = {Z * (Z - 1.), (A - Z) * (A - Z - 1.), double(Z * (A - Z)), double(Z * (A - Z))};
    for (int c = 0; c < 4; c++) sum[c] *= nucleons[c] / unit[c];
    return sum;
}

void nucleus(const char* name, int A, int Z, const options::Settings& s) {
    std::vector<double> p;
    for (int i = 0; i <= 16; i++) p.push_back(0.3 * i);
    const auto pairs = lca::shell_pairs(A, Z);
    const lca::HoleStrength holes(pairs, paths::cache_dir(), s, s.nu(A), p, 24);
    const lca::ShellPairDensity all(pairs, paths::cache_dir(), s, s.nu(A), p, 2.);
    const std::vector<double> reference = linear_norms(A, Z, s);
    for (int channel = 0; channel < 4; channel++) {
        std::vector<double> mf(p.size(), 0.), rest(p.size(), 0.);
        double linear = 0., largest = 0., worst = 0., smallest = 1e9;
        for (const lca::HolePart& part : holes.parts()) {
            if (part.channel != channel) continue;
            linear += part.norm.linear;
            for (size_t i = 0; i < p.size(); i++) mf[i] += part.mf[i], rest[i] -= part.linear[i] + part.bound[i];
        }
        for (const lca::ShellPart& part : all.parts())
            if (part.channel == channel)
                for (size_t i = 0; i < p.size(); i++) {
                    mf[i] -= part.n[i].mf;
                    rest[i] += part.n[i].corr();
                    largest = std::max(largest, part.n[i].mf);
                }
        for (size_t i = 0; i < p.size(); i++) {
            worst = std::max(worst, std::fabs(mf[i]) / largest);
            smallest = std::min(smallest, rest[i]);
        }
        std::printf("%s channel %d: mean field %.1e, linear %.8f (%.8f), smallest two-hole part %.2e\n", name, channel, worst, linear, reference[channel], smallest);
        CHECK(worst < 1e-12);
        CHECK_NEAR(linear, reference[channel], 1e-8 * std::fabs(reference[channel]));
        CHECK(smallest > 0.);
    }
}

/// 4He, central correlations: all nucleons in 0s, X(p) = int d3h phi(h) psi(k, P) with k = (p-h)/sqrt(2), P = (p+h)/sqrt(2)
void helium(const options::Settings& s) {
    const double nu = s.nu(4);
    const std::vector<double> p = {0., 0.5, 1., 1.5, 2., 2.5};
    const lca::HoleStrength holes(lca::shell_pairs(4, 2), paths::cache_dir(), s, nu, p, 40);
    const lca::Nodes radial = lca::gauss_legendre(300, 0., 10. / std::sqrt(nu)), h = lca::gauss_legendre(60, 0., 8. * std::sqrt(nu)), angle = lca::gauss_legendre(40, -1., 1.);
    for (size_t ip = 0; ip < p.size(); ip++) {
        double X = 0.;
        for (size_t i = 0; i < h.x.size(); i++)
            for (size_t j = 0; j < angle.x.size(); j++) {
                const double cross = 2. * p[ip] * h.x[i] * angle.x[j], sum = p[ip] * p[ip] + h.x[i] * h.x[i], k = std::sqrt(0.5 * (sum - cross)), P = std::sqrt(0.5 * (sum + cross));
                double wave = 0.;
                for (size_t m = 0; m < radial.x.size(); m++) {
                    const double r = radial.x[m], y = k * r;
                    wave += radial.w[m] * r * r * central_function(s, r) * oscillator(0, 0, nu, r) * (y < 1e-6 ? 1. : std::sin(y) / y);
                }
                X += h.w[i] * angle.w[j] * h.x[i] * h.x[i] * oscillator(0, 0, 1. / nu, h.x[i]) * std::sqrt(2. / M_PI) * wave * oscillator(0, 0, 1. / nu, P);
            }
        X *= 0.5; // average over the angle, three Y00 of the functions cancel against 4 pi and the Y00 of X
        const double phi = oscillator(0, 0, 1. / nu, p[ip]);
        for (const lca::HolePart& part : holes.parts()) {
            const double number = part.channel < 2 ? 2. : 4.;
            CHECK_NEAR(part.linear[ip], number * 2. * phi * X, 2e-5 * number * phi * phi + 1e-8);
            CHECK_NEAR(part.bound[ip], number * X * X, 1e-6);
            if (part.channel == 2) std::printf("4He p = %.1f: linear %.7e (%.7e), bound %.7e (%.7e)\n", p[ip], part.linear[ip], number * 2. * phi * X, part.bound[ip], number * X * X);
        }
    }
}

/// The other nucleon in any of the 22 shells (up to 6 quanta) is nearly a complete sum at small p, so the parts add up to ShellPairDensity
void completeness(const char* name, int A, int Z, const options::Settings& s, double tolerance) {
    const std::vector<double> p = {0.3, 0.6, 0.9};
    const auto pairs = lca::shell_pairs(A, Z);
    const lca::Occupation full{std::vector<double>(Shell::shells.size(), 1.), std::vector<double>(Shell::shells.size(), 1.)};
    const lca::HoleStrength all(pairs, paths::cache_dir(), s, s.nu(A), p, 24, full), real(pairs, paths::cache_dir(), s, s.nu(A), p, 12, lca::shell_occupation(A, Z));
    const lca::ShellPairDensity density(pairs, paths::cache_dir(), s, s.nu(A), p, 2.);
    for (int channel = 0; channel < 4; channel++)
        for (size_t i = 0; i < p.size(); i++) {
            double two = 0., everything = 0., blocked = 0.;
            for (const lca::ShellPart& part : density.parts())
                if (part.channel == channel) two += part.n[i].corr();
            for (const lca::HolePart& part : all.parts())
                if (part.channel == channel) two -= part.linear[i] + part.bound[i], everything += part.blocked[i];
            for (const lca::HolePart& part : real.parts())
                if (part.channel == channel) blocked += part.blocked[i];
            std::printf("%s channel %d p = %.1f: two holes %.6e, other nucleon in one of 22 shells %.6e, in an occupied one %.6e\n", name, channel, p[i], two, everything, blocked);
            CHECK(everything < two * 1.01);
            CHECK(everything > two * (1. - tolerance));
            CHECK(blocked > 0. && blocked < everything);
        }
}

/// Occupied shells of the right species: 8He has protons in 0s1/2 only, so a proton that is not measured is never in another occupied shell
void species() {
    const lca::Occupation lithium = lca::shell_occupation(7, 3);
    CHECK(lithium.protons.size() == 2 && lithium.neutrons.size() == 2);
    CHECK_NEAR(lithium.protons[1], 0.25, 1e-15);
    CHECK_NEAR(lithium.neutrons[1], 0.5, 1e-15);
    const options::Settings s{options::Central::HardCore, {true, true, true}, 45., 25.};
    double blocked[4] = {0., 0., 0., 0.};
    const lca::HoleStrength holes(lca::shell_pairs(8, 2), paths::cache_dir(), s, s.nu(8), {0.5}, 12, lca::shell_occupation(8, 2));
    for (const lca::HolePart& part : holes.parts())
        blocked[part.channel] += part.norm.blocked;
    std::printf("8He blocked norms %.3e %.3e %.3e %.3e\n", blocked[0], blocked[1], blocked[2], blocked[3]);
    CHECK(blocked[0] == 0. && blocked[3] == 0.);
    CHECK(blocked[1] > 0. && blocked[2] > 0.);
}

} // namespace

int main() {
    paths::setup();
    const options::Settings hard{options::Central::HardCore, {true, true, true}, 45., 25.}, soft{options::Central::VMC, {true, true, true}, 45., 25.};
    nucleus("7Li", 7, 3, hard);
    nucleus("12C", 12, 6, soft);
    nucleus("18O", 18, 8, hard);
    completeness("12C", 12, 6, {options::Central::VMC, {true, true, true}, 45., 25.}, 0.3);
    species();
    helium({options::Central::VMC, {true, false, false}, 45., 25.});
    helium({options::Central::HardCore, {true, false, false}, 45., 25.});
    return test_report();
}
