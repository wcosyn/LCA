// Test: lca::TwoHoleDensity (two-hole part as a function of the momenta of both nucleons) against
// (1) lca::ShellPairDensity and lca::HoleStrength: its integral over q is correlated minus linear minus bound for every pair of shells, channel and p, with and without the recoil;
//     its one-hole parts are those of HoleStrength, and all together are the momentum distribution;
// (2) lca::PairDensity: the square of the complete pair state (nothing taken out) is n2(k, P, theta), odd multipoles included, at every pair of momenta;
// (3) 4He with central correlations: the wave function written out at a point.
// The same without the motion of the centre of mass (Settings::cm): the sum of all parts against lca::OneBodyDensity, (2) and (3) in the coordinates p and q, and
// (4) the holes: 12C and 16O have 2 - n/(A-1) nucleons in 0s1/2 and n A/(A-1) in the p shell with n nucleons, with the radial functions for nu (1-1/A); 40Ca: the numbers of Dieperink and de Forest, Phys. Rev. C 10, 543 (1974); 40Ca and 18O: positive numbers that add
//     up, and the linear terms of a shell vanish at the nodes of its radial function; for a very large A nothing changes.
// (5) other radial functions than those of the oscillator with nu (lca::MeanField): the oscillator functions of another nu, expanded, give the ordinary result for every part; with different
//     functions for protons and neutrons, interchanging the species interchanges the channels.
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
#include "pairs_at_rest.h"
#include "shell.h"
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
    const lca::TwoHoleDensity two(lca::shell_pairs(A, Z), paths::cache_dir(), s, s.nu(A), s.cm ? A : 0, p, q, lca::TwoHoleDensity::COMPLETE_PAIR);
    const lca::Nodes angle = lca::gauss_legendre(24, -1., 1.);
    const int Kmax = lca::PairDensity::largest_multipole(nucleus, true, true);
    for (size_t ip = 0; ip < p.size(); ip++)
        for (size_t iq = 0; iq < q.size(); iq++) {
            double n[4] = {0., 0., 0., 0.}, reference[4] = {0., 0., 0., 0.};
            for (const lca::TwoHolePart& part : two.parts()) n[part.channel] += part.n[ip * q.size() + iq];
            std::vector<double> ks, Ps;
            std::vector<double> hs;
            for (double c : angle.x) { // h = q - p/(A-1), or h = q
                const double shift = s.cm ? 1. / (A - 1.) : 0., h2 = q[iq] * q[iq] + shift * shift * p[ip] * p[ip] - 2. * shift * p[ip] * q[iq] * c;
                const double cross = 2. * p[ip] * (q[iq] * c - shift * p[ip]), sum = p[ip] * p[ip] + h2;
                hs.push_back(h2), ks.push_back(0.5 * std::sqrt(sum - cross)), Ps.push_back(std::sqrt(sum + cross));
            }
#pragma omp parallel for reduction(+ : reference[ : 4])
            for (size_t i = 0; i < ks.size(); i++) {
                const lca::PairDensity density(nucleus, s, {ks[i]}, {Ps[i]}, Kmax, lca::StateSelection(), true);
                const double costheta = (p[ip] * p[ip] - hs[i]) / (2. * ks[i] * Ps[i]); // between (p-h)/2 and p+h, the neutron has p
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
    const double nu = s.nu(4), nu_pair = s.cm ? nu / 2. : nu, nu_shell = s.cm ? nu * 2. / 3. : nu; // of the c.m. of the pair and of the second nucleon relative to the two others
    const std::vector<double> p = {0., 1., 2.2}, q = {0.3, 1.5, 2.6};
    const lca::TwoHoleDensity two(lca::shell_pairs(4, 2), paths::cache_dir(), s, nu, 4, p, q);
    const lca::Nodes radial = lca::gauss_legendre(200, 0., 10. / std::sqrt(nu)), h = lca::gauss_legendre(40, 0., 8. * std::sqrt(nu)), angle = lca::gauss_legendre(40, -1., 1.);
    const auto phi = [](double x, double nu) { return std::pow(M_PI * nu, -0.75) * std::exp(-0.5 * x * x / nu); }; // with its Y00
    const auto pair = [&](double p, double h, double c) {
        const double k = std::sqrt(0.5 * (p * p + h * h - 2. * p * h * c)), P = std::sqrt(0.5 * (p * p + h * h + 2. * p * h * c));
        double psi = 0.;
        for (size_t m = 0; m < radial.x.size(); m++) {
            const double r = radial.x[m], y = k * r;
            psi += radial.w[m] * r * r * (s.hard() ? lca::min_central_fit_Hard(r) : lca::min_central_fit_VMC(r)) * std::exp(-0.5 * nu * r * r) * (y < 1e-6 ? 1. : std::sin(y) / y);
        }
        return std::sqrt(2. / M_PI) * psi * std::pow(nu / M_PI, 0.75) * phi(P, nu_pair);
    };
    for (size_t ip = 0; ip < p.size(); ip++) {
        double overlap = 0.;
        for (size_t i = 0; i < h.x.size(); i++)
            for (size_t j = 0; j < angle.x.size(); j++) { // over h, or over q with h = q - p/3
                const double z = h.x[i] * angle.x[j] - (s.cm ? p[ip] / 3. : 0.), size = std::hypot(z, h.x[i] * std::sqrt(1. - angle.x[j] * angle.x[j]));
                overlap += 2. * M_PI * h.w[i] * angle.w[j] * h.x[i] * h.x[i] * phi(h.x[i], nu_shell) * pair(p[ip], size, z / size);
            }
        for (size_t iq = 0; iq < q.size(); iq++) {
            double sum = 0.;
            for (size_t j = 0; j < angle.x.size(); j++) { // h = q - p/3
                const double hz = q[iq] * angle.x[j] - p[ip] / 3., hx = q[iq] * std::sqrt(1. - angle.x[j] * angle.x[j]), size = std::hypot(hz, hx);
                const double value = pair(p[ip], size, hz / size) - overlap * phi(s.cm ? q[iq] : size, nu_shell);
                sum += 8. * M_PI * M_PI * angle.w[j] * value * value;
            }
            for (const lca::TwoHolePart& part : two.parts()) CHECK_NEAR(part.n[ip * q.size() + iq], (part.channel < 2 ? 2. : 4.) * sum, 1e-7 * sum + 1e-13);
        }
    }
}

/// Without the motion of the centre of mass: all parts together are n(p) of OneBodyDensity
std::vector<lca::TwoHolePart> at_rest(const char* name, int A, int Z, options::Settings s, const std::vector<double>& p) {
    s.cm = true;
    const auto pairs = lca::shell_pairs(A, Z);
    const lca::Nodes q = lca::gauss_legendre(56, 0., 13.);
    const lca::TwoHoleDensity two(pairs, paths::cache_dir(), s, s.nu(A), A, p, q.x);
    const lca::OneBodyDensity reference(lca::ProjectedLinks(pairs, paths::cache_dir()), s, s.nu(A), p, lca::StateSelection(), 1., lca::Space::Momentum, A);
    double worst_mf = 0., worst = 0., lowest = 0.;
    for (size_t ip = 0; ip < p.size(); ip++) {
        double mf[4] = {}, corr[4] = {};
        for (const lca::TwoHolePart& part : two.parts()) {
            for (const lca::OneHole& hole : part.one) mf[part.channel] += hole.mf[ip], corr[part.channel] += hole.linear[ip] + hole.bound[ip], lowest = std::min(lowest, hole.mf[ip]);
            for (size_t iq = 0; iq < q.x.size(); iq++) corr[part.channel] += q.w[iq] * q.x[iq] * q.x[iq] * part.n[ip * q.x.size() + iq], lowest = std::min(lowest, part.n[ip * q.x.size() + iq]);
        }
        for (int channel = 0; channel < 4; channel++) {
            double sum = 0.;
            for (const IsoMatrixElement& term : reference.terms(ip)) sum += term.getValue(channel);
            worst = std::max(worst, std::fabs(corr[channel] / sum - 1.));
            worst_mf = std::max(worst_mf, std::fabs(mf[channel] - reference.mean_field(ip).getValue(channel)) / reference.mean_field(0).getValue(channel));
        }
    }
    std::printf("%s without c.m. motion: mean field %.1e of its value at p = 0, correlated part %.1e\n", name, worst_mf, worst);
    CHECK(worst_mf < 1e-9);
    CHECK(worst < 1e-8);
    CHECK(lowest == 0.);
    return two.parts();
}

/// The numbers of nucleons that are removed from the shells: closed forms for the p shell, and what must hold for any nucleus
void holes(int A, int Z, options::Settings s) {
    s.cm = true;
    const double nu = s.nu(A) * (1. - 1. / A);
    const auto shell = [&](int i, double p) { return lca::momentum_function(i == 4 ? lca::MeanField::Expansion{0., 1.} : lca::MeanField::Expansion{1.}, i == 0 || i == 4 ? 0 : 1, nu, p); };
    // the node of 1s, if that shell is there
    double node = 1.2 * std::sqrt(nu);
    for (int k = 0; k < 50; k++) node -= shell(4, node) * 1e-5 / (shell(4, node + 5e-6) - shell(4, node - 5e-6));
    const std::vector<double> p = {0.4, 1.1, node};
    const std::vector<lca::TwoHolePart> parts = at_rest(A == 40 ? "40Ca" : A == 18 ? "18O" : A == 16 ? "16O" : "12C", A, Z, s, p);
    CHECK(Shell::shells[0].name() == "0s1/2" && Shell::shells[1].name() == "0p3/2" && Shell::shells[2].name() == "0p1/2");
    const int s2 = 4;
    std::map<int, std::array<double, 3>> mf, linear;
    for (const lca::TwoHolePart& part : parts)
        if (part.channel == 0 || part.channel == 2) // protons
            for (const lca::OneHole& hole : part.one)
                for (size_t i = 0; i < 3; i++) mf[hole.hole][i] += hole.mf[i] / (A - 1.), linear[hole.hole][i] += hole.linear[i];
    if (A <= 16) {
        const double in_p = Z - 2., first = 2. - in_p / (A - 1.), second = in_p * A / (A - 1.);
        for (size_t i = 0; i < 2; i++) {
            CHECK_NEAR(mf[0][i], first * std::pow(shell(0, p[i]), 2), 1e-9);
            CHECK_NEAR(mf[1][i] + mf[2][i], second * std::pow(shell(1, p[i]), 2), 1e-9);
            if (A == 16) CHECK_NEAR(mf[1][i], 2. * mf[2][i], 1e-9);
        }
    }
    if (A == 40) {
        CHECK(Shell::shells[s2].getN() == 1 && Shell::shells[s2].getL() == 0);
        std::printf("40Ca at the node of 1s1/2, %.3f fm^-1: linear terms %.1e (0s1/2: %.1e)\n", node, linear[s2][2], linear[0][2]);
        CHECK(std::fabs(linear[s2][2]) < 1e-8 * std::fabs(linear[s2][0]) && mf[s2][2] < 1e-8 * mf[s2][0]);
        CHECK(std::fabs(linear[0][2]) > 1e-3 * std::fabs(linear[0][0]));
        const double number[6] = {2. * 1410. / 1521., 4. * 1400. / 1521., 2. * 1400. / 1521., 6. * 1600. / 1521., 2. * 1600. / 1521., 4. * 1600. / 1521.}; // Dieperink, de Forest, Phys. Rev. C 10, 543
        for (int i : {0, 1, 2, 4}) CHECK_NEAR(mf[i][0], number[i] * std::pow(shell(i, p[0]), 2), 1e-8);
        CHECK_NEAR(mf[3][0] / mf[5][0], number[3] / number[5], 1e-8);
    }
    // the numbers of pairs
    const auto pairs = lca::shell_pairs(A, Z);
    const lca::PairsAtRest rest(pairs, A, paths::cache_dir());
    double number[3] = {};
    for (size_t i = 0; i < pairs.size(); i++) {
        const double now[3] = {pairs[i].pp, pairs[i].nn, pairs[i].np};
        for (int type = 0; type < 3; type++) CHECK((now[type] > 0.) == !rest.overlaps(lca::PairsAtRest::Type(type), i).empty());
        number[2] += rest.weight(lca::PairsAtRest::NP, i);
    }
    CHECK(number[2] < Z * (A - Z)); // the factors t^(-N/2) are not in it
}

/// The motion of a very heavy nucleus is negligible: the calculation without cm
void large_mass(options::Settings s) {
    const std::vector<double> p = {0.3, 1.4, 2.5}, q = {0.5, 1.6};
    const int A = 100000000;
    const auto pairs = lca::shell_pairs(12, 6);
    const lca::TwoHoleDensity old(pairs, paths::cache_dir(), s, 0.4, A, p, q);
    s.cm = true;
    const lca::TwoHoleDensity rest(pairs, paths::cache_dir(), s, 0.4, A, p, q);
    for (const lca::TwoHolePart& a : old.parts())
        for (const lca::TwoHolePart& b : rest.parts()) {
            if (a.channel != b.channel || a.hole1 != b.hole1 || a.hole2 != b.hole2) continue;
            for (size_t i = 0; i < a.n.size(); i++) CHECK_NEAR(a.n[i], b.n[i], 1e-5 * a.n[i]);
            for (size_t k = 0; k < a.one.size(); k++) {
                CHECK(a.one[k].hole == b.one[k].hole && a.one[k].partner == b.one[k].partner);
                for (size_t i = 0; i < p.size(); i++) {
                    CHECK_NEAR(a.one[k].mf[i], b.one[k].mf[i], 1e-5 * a.one[k].mf[0]);
                    CHECK_NEAR(a.one[k].linear[i], b.one[k].linear[i], 1e-5 * std::fabs(a.one[k].linear[0]));
                    CHECK_NEAR(a.one[k].bound[i], b.one[k].bound[i], 1e-5 * a.one[k].bound[0]);
                }
            }
        }
}

typedef std::vector<lca::MeanField::Expansion> Functions;

/// Compares all parts; `mirror`: the second calculation has protons and neutrons interchanged
void compare_parts(const char* name, const lca::TwoHoleDensity& x, const lca::TwoHoleDensity& y, bool mirror, double tolerance) {
    std::map<Key, const lca::TwoHolePart*> list;
    for (const lca::TwoHolePart& part : y.parts()) list[Key(part.channel, part.hole1, part.hole2)] = &part;
    CHECK(x.parts().size() == list.size());
    double two = 0., mf = 0., one = 0.;
    double largest_two = 0., largest_mf = 0., largest_one = 0.;
    for (const lca::TwoHolePart& part : x.parts()) {
        const bool np = part.channel > 1;
        const Key key = !mirror ? Key(part.channel, part.hole1, part.hole2) : np ? Key(5 - part.channel, part.hole2, part.hole1)
                                                                                : Key(1 - part.channel, part.hole1, part.hole2);
        CHECK(list.count(key) == 1);
        if (!list.count(key)) continue;
        const lca::TwoHolePart& other = *list[key];
        for (size_t i = 0; i < part.n.size(); i++) two = std::max(two, std::fabs(part.n[i] - other.n[i])), largest_two = std::max(largest_two, std::fabs(other.n[i]));
        CHECK(part.one.size() == other.one.size());
        for (const lca::OneHole& hole : part.one)
            for (const lca::OneHole& same : other.one) {
                if (hole.hole != same.hole || hole.partner != same.partner) continue;
                for (size_t i = 0; i < hole.mf.size(); i++) {
                    mf = std::max(mf, std::fabs(hole.mf[i] - same.mf[i])), largest_mf = std::max(largest_mf, std::fabs(same.mf[i]));
                    one = std::max({one, std::fabs(hole.linear[i] - same.linear[i]), std::fabs(hole.bound[i] - same.bound[i])});
                    largest_one = std::max({largest_one, std::fabs(same.linear[i]), std::fabs(same.bound[i])});
                }
            }
    }
    std::printf("%s: two holes %.1e, mean field %.1e, terms of one hole %.1e of the largest value\n", name, two / largest_two, mf / largest_mf, one / largest_one);
    CHECK(largest_two > 0. && largest_mf > 0. && largest_one > 0.);
    CHECK(two < tolerance * largest_two);
    CHECK(mf < 1e-7 * largest_mf);
    CHECK(one < tolerance * largest_one);
}

/// (5)
void other_functions(int A, int Z, const options::Settings& s) {
    const double nu2 = s.nu(A), nu = 1.15 * nu2; // the shells have nu2, the expansion nu
    const lca::Nodes rule = lca::gauss_legendre(200, 0., 14. / std::sqrt(nu2));
    Functions scaled, mixed;
    for (int i = 0; i < 3; i++) {
        const int l = Shell::shells[i].getL();
        lca::MeanField::Expansion c;
        double sum = 0.;
        for (int n = 0; n < 9; n++) {
            double overlap = 0.;
            lca::MeanField::Expansion one(n + 1, 0.);
            one[n] = 1.;
            for (size_t k = 0; k < rule.x.size(); k++) overlap += rule.w[k] * rule.x[k] * rule.x[k] * lca::radial_function(one, l, nu, rule.x[k]) * lca::radial_function({1.}, l, nu2, rule.x[k]);
            c.push_back(overlap);
            sum += overlap * overlap;
        }
        CHECK_NEAR(sum, 1., 1e-12);
        for (double& x : c) x /= std::sqrt(sum);
        scaled.push_back(c);
        const double angle = 0.2 + 0.1 * i;
        mixed.push_back({std::cos(angle), std::sin(angle)});
    }
    const std::vector<double> p = {0., 0.6, 1.5, 3.}, q = {0., 0.4, 1.1, 2.4, 4.};
    const auto calculate = [&](int protons, double nu_, const lca::MeanField& field, double cut) {
        return lca::TwoHoleDensity(lca::shell_pairs(A, protons), paths::cache_dir(), s, nu_, A, p, q, lca::TwoHoleDensity::TWO_HOLES, 48, field, cut);
    };
    compare_parts("oscillator functions of another nu", calculate(Z, nu, lca::MeanField(std::array<Functions, 2>{{scaled, scaled}}, nu, "scaled"), 1e-7), calculate(Z, nu2, lca::MeanField(), 0.), false, 1e-5);
    compare_parts("protons and neutrons interchanged", calculate(Z, nu, lca::MeanField(std::array<Functions, 2>{{scaled, mixed}}, nu, "a"), 1e-5),
                  calculate(A - Z, nu, lca::MeanField(std::array<Functions, 2>{{mixed, scaled}}, nu, "b"), 1e-5), true, 1e-10);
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
    options::Settings rest = hard;
    rest.cm = true;
    pair_density(7, 3, rest);
    rest.central = options::Central::VMC;
    pair_density(18, 10, rest);
    rest.corr = {true, false, false};
    helium(rest);
    at_rest("3He", 3, 2, hard, {0.3, 1.5, 3.});
    at_rest("4He", 4, 2, soft, {0.3, 1.5, 3.});
    at_rest("7Li", 7, 3, hard, {0.3, 1.5, 3.});
    holes(12, 6, soft);
    holes(16, 8, hard);
    holes(18, 8, hard);
    holes(40, 20, soft);
    large_mass(hard);
    other_functions(7, 3, hard);
    other_functions(13, 6, soft);
    bool threw = false;
    try {
        lca::TwoHoleDensity(lca::shell_pairs(2, 1), paths::cache_dir(), hard, hard.nu(2), 2, {1.}, {1.});
    } catch (const lca::Error&) {
        threw = true;
    }
    CHECK(threw);
    return test_report();
}
