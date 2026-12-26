// Test: lca::TwoHoleDensity (two-hole part as a function of the momenta of both nucleons) against
// (1) lca::ShellPairDensity and lca::HoleStrength: its integral over q is correlated minus linear minus bound for every pair of shells, channel and p, with and without the recoil;
//     its one-hole parts are those of HoleStrength, and all together are the momentum distribution;
// (2) lca::PairDensity: the square of the complete pair state (nothing taken out) is n2(k, P, theta), odd multipoles included, at every pair of momenta;
// (3) 4He with central correlations: the wave function written out at a point.
#include "check.h"
#include "correlation_functions.h"
#include "hole_strength.h"
#include "lca_error.h"
#include "mean_field.h"
#include "nucleus_iso.h"
#include "one_body_density.h"
#include "pair_density.h"
#include "pair_waves.h"
#include "paths.h"
#include "two_hole_density.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <tuple>
#include <vector>

namespace {

typedef std::tuple<int, int, int> Key; // channel and the two shells

void marginal(const char* name, int A, int Z, int recoil, const options::Settings& s) {
    const std::vector<double> p = {0.5, 1.2, 2.3, 4.}; // near p = 0 HoleStrength needs more than 32 quanta
    const auto pairs = lca::shell_pairs(A, Z);
    const lca::Nodes q = lca::gauss_legendre(56, 0., 13.);
    const lca::TwoHoleDensity two(pairs, paths::cache_dir(), s, s.nu(A), recoil, p, q.x);
    const lca::HoleStrength holes(pairs, paths::cache_dir(), s, s.nu(A), p, 32);
    const lca::ShellPairDensity all(pairs, paths::cache_dir(), s, s.nu(A), p, 2.);
    std::map<Key, std::vector<double>> rest, corr;
    std::map<Key, const lca::HolePart*> one; // here the key is channel, hole, partner
    for (const lca::ShellPart& part : all.parts())
        for (size_t i = 0; i < p.size(); i++) rest[Key(part.channel, part.i1, part.i2)].push_back(part.n[i].corr()), corr[Key(part.channel, part.i1, part.i2)].push_back(part.n[i].corr());
    for (const lca::HolePart& part : holes.parts()) {
        int i1 = part.hole, i2 = part.partner; // hole = shell of the measured nucleon
        if (part.channel == 2) std::swap(i1, i2);
        if (part.channel < 2 && i1 > i2) std::swap(i1, i2);
        std::vector<double>& r = rest[Key(part.channel, i1, i2)];
        one[Key(part.channel, part.hole, part.partner)] = &part;
        for (size_t i = 0; i < p.size(); i++) r[i] -= part.linear[i] + part.bound[i];
    }
    double worst = 0., worst_one = 0., worst_sum = 0.;
    size_t number = 0;
    std::vector<double> scale(p.size(), 0.);
    for (const auto& r : rest)
        for (size_t i = 0; i < p.size(); i++) scale[i] = std::max(scale[i], std::fabs(r.second[i]));
    CHECK(two.parts().size() == rest.size());
    for (const lca::TwoHolePart& part : two.parts()) {
        const Key key(part.channel, part.hole1, part.hole2);
        CHECK(rest.count(key) == 1);
        for (size_t i = 0; i < p.size(); i++) {
            double sum = 0.;
            for (size_t iq = 0; iq < q.x.size(); iq++) {
                sum += q.w[iq] * q.x[iq] * q.x[iq] * part.n[i * q.x.size() + iq];
                CHECK(part.n[i * q.x.size() + iq] >= 0.);
            }
            double all = sum;
            for (const lca::OneHole& hole : part.one) all += hole.linear[i] + hole.bound[i];
            worst_sum = std::max(worst_sum, std::fabs(all / corr[key][i] - 1.));
            const double difference = std::fabs(sum - rest[key][i]) / scale[i];
            if (difference > worst) worst = difference, std::printf("  channel %d shells %d %d p = %.1f: %.8e (%.8e)\n", part.channel, part.hole1, part.hole2, p[i], sum, rest[key][i]);
        }
        for (const lca::OneHole& hole : part.one) {
            const Key which(part.channel, hole.hole, hole.partner);
            CHECK(one.count(which) == 1);
            const lca::HolePart& reference = *one[which];
            number++;
            for (size_t i = 0; i < p.size(); i++) {
                const double unit = reference.mf[0]; // of the order of the maximum of the mean field
                worst_one = std::max({worst_one, std::fabs(hole.mf[i] - reference.mf[i]) / unit, std::fabs(hole.linear[i] - reference.linear[i]) / unit, std::fabs(hole.bound[i] - reference.bound[i]) / unit});
            }
        }
    }
    std::printf("%s recoil %d: integral over q %.1e of the largest pair, one-hole parts %.1e, sum %.1e\n", name, recoil, worst, worst_one, worst_sum);
    CHECK(worst < 2e-3);
    CHECK(number == holes.parts().size());
    CHECK(worst_one < 1e-4);
    CHECK(worst_sum < 1e-5);
}

void pair_density(int A, int Z, const options::Settings& s) {
    const NucleusIso nucleus(paths::cache_dir(), paths::cache_dir(), A, Z);
    const std::vector<double> p = {0.4, 1.3, 2.4}, q = {0.2, 0.9, 2.1, 3.};
    const lca::TwoHoleDensity two(lca::shell_pairs(A, Z), paths::cache_dir(), s, s.nu(A), 0, p, q, lca::TwoHoleDensity::COMPLETE_PAIR);
    const lca::Nodes angle = lca::gauss_legendre(24, -1., 1.);
    const int Kmax = lca::PairDensity::largest_multipole(nucleus, true, true);
    for (size_t ip = 0; ip < p.size(); ip++)
        for (size_t iq = 0; iq < q.size(); iq++) {
            double n[4] = {0., 0., 0., 0.}, reference[4] = {0., 0., 0., 0.};
            for (const lca::TwoHolePart& part : two.parts()) n[part.channel] += part.n[ip * q.size() + iq];
            std::vector<double> ks, Ps;
            for (double c : angle.x) {
                const double cross = 2. * p[ip] * q[iq] * c, sum = p[ip] * p[ip] + q[iq] * q[iq];
                ks.push_back(0.5 * std::sqrt(sum - cross)), Ps.push_back(std::sqrt(sum + cross));
            }
#pragma omp parallel for reduction(+ : reference[ : 4])
            for (size_t i = 0; i < ks.size(); i++) {
                const lca::PairDensity density(nucleus, s, {ks[i]}, {Ps[i]}, Kmax, lca::StateSelection(), true);
                const double costheta = (p[ip] * p[ip] - q[iq] * q[iq]) / (2. * ks[i] * Ps[i]); // between (p-q)/2 and p+q, the neutron has p
                for (int part = 0; part < 2; part++) {
                    const auto which = part == 0 ? lca::PairDensity::MF : lca::PairDensity::TWO_BODY;
                    reference[0] += 2. * angle.w[i] * density.at_angle(lca::PairDensity::PP, which, costheta, 0, 0);
                    reference[1] += 2. * angle.w[i] * density.at_angle(lca::PairDensity::NN, which, costheta, 0, 0);
                    reference[2] += angle.w[i] * density.at_angle(lca::PairDensity::NP, which, -costheta, 0, 0);
                    reference[3] += angle.w[i] * density.at_angle(lca::PairDensity::NP, which, costheta, 0, 0);
                }
            }
            std::printf("%d %d p = %.1f q = %.1f:", A, Z, p[ip], q[iq]);
            for (int channel = 0; channel < 4; channel++) {
                std::printf(" %.6e (%.1e)", n[channel], n[channel] / reference[channel] - 1.);
                CHECK_NEAR(n[channel], reference[channel], 1e-8 * reference[channel]);
            }
            std::printf("\n");
        }
}

/// 4He, central: l|0s 0s> = phi_0s(P) psi(k), without the part with the second nucleon in 0s
void helium(const options::Settings& s) {
    const double nu = s.nu(4);
    const std::vector<double> p = {0., 1., 2.2}, q = {0.3, 1.5, 2.6};
    const lca::TwoHoleDensity two(lca::shell_pairs(4, 2), paths::cache_dir(), s, nu, 4, p, q);
    const lca::Nodes radial = lca::gauss_legendre(200, 0., 10. / std::sqrt(nu)), h = lca::gauss_legendre(40, 0., 8. * std::sqrt(nu)), angle = lca::gauss_legendre(40, -1., 1.);
    const auto phi = [&](double x) { return std::pow(M_PI * nu, -0.75) * std::exp(-0.5 * x * x / nu); }; // with its Y00
    const auto pair = [&](double p, double h, double c) {
        const double k = std::sqrt(0.5 * (p * p + h * h - 2. * p * h * c)), P = std::sqrt(0.5 * (p * p + h * h + 2. * p * h * c));
        double psi = 0.;
        for (size_t m = 0; m < radial.x.size(); m++) {
            const double r = radial.x[m], y = k * r;
            psi += radial.w[m] * r * r * (s.hard() ? lca::min_central_fit_Hard(r) : lca::min_central_fit_VMC(r)) * std::exp(-0.5 * nu * r * r) * (y < 1e-6 ? 1. : std::sin(y) / y);
        }
        return std::sqrt(2. / M_PI) * psi * std::pow(nu / M_PI, 0.75) * phi(P);
    };
    for (size_t ip = 0; ip < p.size(); ip++) {
        double overlap = 0.;
        for (size_t i = 0; i < h.x.size(); i++)
            for (size_t j = 0; j < angle.x.size(); j++) overlap += 2. * M_PI * h.w[i] * angle.w[j] * h.x[i] * h.x[i] * phi(h.x[i]) * pair(p[ip], h.x[i], angle.x[j]);
        for (size_t iq = 0; iq < q.size(); iq++) {
            double sum = 0.;
            for (size_t j = 0; j < angle.x.size(); j++) { // h = q - p/3
                const double hz = q[iq] * angle.x[j] - p[ip] / 3., hx = q[iq] * std::sqrt(1. - angle.x[j] * angle.x[j]), size = std::hypot(hz, hx);
                const double value = pair(p[ip], size, hz / size) - overlap * phi(size);
                sum += 8. * M_PI * M_PI * angle.w[j] * value * value;
            }
            for (const lca::TwoHolePart& part : two.parts()) CHECK_NEAR(part.n[ip * q.size() + iq], (part.channel < 2 ? 2. : 4.) * sum, 1e-7 * sum + 1e-13);
        }
    }
}

} // namespace

int main() {
    paths::setup();
    const options::Settings hard{options::Central::HardCore, {true, true, true}, 45., 25.}, soft{options::Central::VMC, {true, true, true}, 45., 25.};
    marginal("7Li", 7, 3, 7, hard);
    marginal("12C", 12, 6, 0, soft);
    pair_density(7, 3, hard);
    pair_density(18, 10, soft);
    helium({options::Central::VMC, {true, false, false}, 45., 25.});
    helium({options::Central::HardCore, {true, false, false}, 45., 25.});
    bool threw = false;
    try {
        lca::TwoHoleDensity(lca::shell_pairs(2, 1), paths::cache_dir(), hard, hard.nu(2), 2, {1.}, {1.});
    } catch (const lca::Error&) {
        threw = true;
    }
    CHECK(threw);
    return test_report();
}
