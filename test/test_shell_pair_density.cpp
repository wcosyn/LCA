// Test: lca::ShellPairDensity (one-body momentum distribution split by pairs of shells, all in one calculation) against
// (1) lca::OneBodyDensity with the link strengths of one pair of shells at a time, for every channel and term;
// (2) lca::OneBodyDensity of the whole nucleus: the parts add up;
// (4) without the motion of the centre of mass: the pair states of lca::PairsAtRest against the factor for the whole nucleus in lca::OneBodyDensity, also for selections of pair states
//     (two separate derivations); the numbers of nucleons in the shells against lca::TwoHoleDensity; the split by single shells;
// (3) norm_iso_ob for the norm of every pair of shells, and the integral of n(p) on a grid for the part above the cut.
#include "check.h"
#include "density_iso_ob3.h"
#include "driver_steps.h"
#include "hole_strength.h"
#include "lca_error.h"
#include "mean_field.h"
#include "norm_iso_ob.h"
#include "one_body_density.h"
#include "pairs_at_rest.h"
#include "shell.h"
#include "two_hole_density.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>

namespace {

typedef std::array<double, 7> Values; // mean field and the six terms

double worst_difference(const std::vector<Values>& a, const std::vector<Values>& b, const Values& scale) {
    double worst = 0.;
    for (size_t i = 0; i < a.size(); i++)
        for (int t = 0; t < 7; t++) worst = std::max(worst, std::fabs(a[i][t] - b[i][t]) / scale[t]);
    return worst;
}

Values values(const lca::ShellPart::Terms& t) {
    return {{t.mf, t.terms[0], t.terms[1], t.terms[2], t.terms[3], t.terms[4], t.terms[5]}};
}

Values values(const lca::OneBodyDensity& d, size_t ip, int channel) {
    Values v = {{d.mean_field(ip).getValue(channel)}};
    for (int t = 0; t < 6; t++) v[t + 1] = d.terms(ip)[t].getValue(channel);
    return v;
}

void compare(int A, int Z, const options::Settings& s, const lca::StateSelection& selection, bool norms) {
    const double nu = s.nu(A), cut = 2.;
    std::vector<double> p;
    for (int i = 0; i <= 14; i++) p.push_back(0.35 * i);
    const std::vector<lca::ShellPair> pairs = lca::shell_pairs(A, Z);
    const lca::ShellPairDensity density(pairs, DATA_MOSH_DIR, s, nu, p, cut, selection);
    const lca::ProjectedLinks links(pairs, DATA_MOSH_DIR);
    const lca::OneBodyDensity whole(links, s, nu, p, selection);

    // scale of the differences: the largest value of every term in the nucleus
    Values scale = {};
    for (size_t ip = 0; ip < p.size(); ip++)
        for (int channel = 0; channel < 4; channel++) {
            const Values v = values(whole, ip, channel);
            for (int t = 0; t < 7; t++) scale[t] = std::max(scale[t], std::fabs(v[t]));
        }
    for (int t = 1; t < 7; t++) scale[t] = std::max(scale[t], 1e-9 * scale[0]); // terms that vanish

    double single = 0., split = 0.; // split: difference of proton and neutron in the np parts
    std::vector<std::vector<Values>> sum(4, std::vector<Values>(p.size(), Values{}));
    double number[4] = {};
    for (const lca::ShellPair& pair : pairs) {
        const lca::OneBodyDensity one(lca::ProjectedLinks({pair}, DATA_MOSH_DIR), s, nu, p, selection);
        for (int channel = 0; channel < 4; channel++) {
            const auto part = std::find_if(density.parts().begin(), density.parts().end(), [&](const lca::ShellPart& x) { return x.channel == channel && x.i1 == pair.i1 && x.i2 == pair.i2; });
            const double weight = channel == 0 ? pair.pp : channel == 1 ? pair.nn
                                                                        : pair.np;
            CHECK((part == density.parts().end()) == (weight == 0.));
            if (part == density.parts().end()) continue;
            number[channel] += part->pairs;
            std::vector<Values> a, b;
            for (size_t ip = 0; ip < p.size(); ip++) {
                a.push_back(values(part->n[ip]));
                b.push_back(values(one, ip, channel));
                for (int t = 0; t < 7; t++) sum[channel][ip][t] += a.back()[t];
                if (channel == 2) split = std::max(split, std::fabs(one.mean_field(ip).getValue(2) - one.mean_field(ip).getValue(3)) / scale[0]);
            }
            single = std::max(single, worst_difference(a, b, scale));
        }
    }
    double total = 0.;
    for (int channel = 0; channel < 4; channel++) {
        std::vector<Values> b;
        for (size_t ip = 0; ip < p.size(); ip++) b.push_back(values(whole, ip, channel));
        total = std::max(total, worst_difference(sum[channel], b, scale));
    }
    std::printf("A=%d%s: %zu parts, single pairs of shells %.1e, sum %.1e, proton-neutron difference %.1e\n", A, selection.describe().c_str(), density.parts().size(), single, total, split);
    CHECK(single < 1e-10);
    CHECK(total < 1e-10);
    CHECK(split > 1e-3);
    const int N = A - Z;
    CHECK_NEAR(number[0], 0.5 * Z * (Z - 1), 1e-10);
    CHECK_NEAR(number[1], 0.5 * N * (N - 1), 1e-10);
    CHECK_NEAR(number[2], double(N) * Z, 1e-10);
    if (!norms) return;

    // norms: the norm operator with the strengths of one pair of shells; part above the cut: integral up to the cut from a rule in p
    NucleusIso nucleus(DATA_MOSH_DIR, "/tmp", A, Z);
    norm_iso_ob norm(&nucleus, IsoMatrixElement(1., 1., 1., 1.), s);
    std::vector<double> fine;
    for (int i = 0; i <= 80; i++) fine.push_back(cut * i / 80);
    const lca::ShellPairDensity below(pairs, DATA_MOSH_DIR, s, nu, fine, cut, selection);
    double worst_norm = 0., worst_high = 0.;
    for (size_t i = 0; i < density.parts().size(); i++) {
        const lca::ShellPart& part = density.parts()[i];
        const auto pair = std::find_if(pairs.begin(), pairs.end(), [&](const lca::ShellPair& x) { return x.i1 == part.i1 && x.i2 == part.i2; });
        nucleus.set_projected_links(std::make_shared<const lca::ProjectedLinks>(std::vector<lca::ShellPair>(1, *pair), DATA_MOSH_DIR));
        const double mf = norm.sum_me_coefs({}).getValue(part.channel) * A * (A - 1), corr = norm.sum_me_corr({}).getValue(part.channel) * A; // it is per nucleon
        worst_norm = std::max({worst_norm, std::fabs(part.norm.mf / mf - 1.), std::fabs(part.norm.corr() / corr - 1.)});
        double low_mf = 0., low = 0.; // Simpson
        for (int k = 0; k <= 80; k++) {
            const double w = cut / 80 / 3 * (k == 0 || k == 80 ? 1 : k % 2 ? 4 : 2) * fine[k] * fine[k];
            low_mf += w * below.parts()[i].n[k].mf;
            low += w * below.parts()[i].n[k].corr();
        }
        worst_high = std::max({worst_high, std::fabs(part.norm.mf - low_mf - part.high.mf) / mf, std::fabs(part.norm.corr() - low - part.high.corr()) / mf});
    }
    std::printf("      norms %.1e, part above %g fm^-1 %.1e\n", worst_norm, cut, worst_high);
    CHECK(worst_norm < 1e-9);
    CHECK(worst_high < 1e-6);
}

/// (4) sum of the parts, norms and numbers of pairs
void at_rest(int A, int Z, const options::Settings& s, const lca::StateSelection& selection = {}) {
    const double nu = s.nu(A), cut = 2.;
    const std::vector<double> p = {0., 0.3, 0.8, 1.3, 2.1, 3.4, 4.9};
    const std::vector<lca::ShellPair> pairs = lca::shell_pairs(A, Z);
    const lca::ShellPairDensity density(pairs, DATA_MOSH_DIR, s, nu, p, cut, selection, 1., A), moving(pairs, DATA_MOSH_DIR, s, nu, p, cut, selection);
    const lca::OneBodyDensity whole(lca::ProjectedLinks(pairs, DATA_MOSH_DIR), s, nu, p, selection, 1., lca::Space::Momentum, A);
    double number[4] = {}, norm[4][2][2] = {}, worst = 0., scale = 0., change = 0.;
    std::vector<double> before(4 * p.size(), 0.); // mean field with the motion of the nucleus
    for (int channel = 0; channel < 4; channel++) {
        std::vector<Values> sum(p.size(), Values{});
        for (const lca::ShellPart& part : density.parts())
            if (part.channel == channel) {
                number[channel] += part.pairs;
                norm[channel][0][0] += part.norm.mf;
                norm[channel][0][1] += part.norm.corr();
                for (size_t ip = 0; ip < p.size(); ip++)
                    for (int t = 0; t < 7; t++) sum[ip][t] += values(part.n[ip])[t];
            }
        for (const lca::ShellPart& part : moving.parts())
            if (part.channel == channel) {
                norm[channel][1][0] += part.norm.mf;
                norm[channel][1][1] += part.norm.corr();
                for (size_t ip = 0; ip < p.size(); ip++) before[channel * p.size() + ip] += part.n[ip].mf;
            }
        for (size_t ip = 0; ip < p.size(); ip++) {
            const Values v = values(whole, ip, channel);
            change = std::max(change, std::fabs(v[0] - before[channel * p.size() + ip]));
            for (int t = 0; t < 7; t++) {
                scale = std::max(scale, std::fabs(v[t]));
                worst = std::max(worst, std::fabs(v[t] - sum[ip][t]));
            }
        }
    }
    const int N = A - Z;
    std::printf("A=%d%s at rest: sum of the parts %.1e, change of the mean field %.2f of the maximum\n", A, selection.describe().c_str(), worst / scale, change / scale);
    CHECK(worst < 1e-10 * scale);
    CHECK(change > 1e-2 * scale);
    CHECK_NEAR(number[0], 0.5 * Z * (Z - 1), 1e-8);
    CHECK_NEAR(number[1], 0.5 * N * (N - 1), 1e-8);
    CHECK_NEAR(number[2], double(N) * Z, 1e-8);
    for (int channel = 0; channel < 4; channel++) // the motion of the nucleus has no effect on norms
        for (int i = 0; i < 2; i++) CHECK_NEAR(norm[channel][0][i], norm[channel][1][i], 1e-8 * A * A);
}

/// (4) numbers of nucleons in the shells, and the split by single shells
void shells_at_rest(int A, int Z) {
    options::Settings s;
    s.central = options::Central::VMC;
    s.cm = true;
    const double nu = s.nu(A), t = 1. - 1. / A, p0 = 0.9 * std::sqrt(nu);
    const lca::Occupation occupied = lca::shell_occupation(A, Z);
    options::Settings plain = s;
    plain.corr = options::Correlations(false, false, false);
    const lca::TwoHoleDensity holes(lca::shell_pairs(A, Z), DATA_MOSH_DIR, plain, nu, A, {p0}, {0.});
    for (const bool neutron : {false, true}) {
        const std::vector<double> numbers = lca::shell_numbers_at_rest(neutron ? occupied.neutrons : occupied.protons, A);
        double sum = 0.;
        for (size_t i = 0; i < numbers.size(); i++) {
            double mf = 0.; // np pairs
            for (const lca::TwoHolePart& part : holes.parts())
                for (const lca::OneHole& one : part.one)
                    if (part.channel == (neutron ? 3 : 2) && one.hole == int(i)) mf += one.mf[0];
            const double R = lca::momentum_function(lca::MeanField().expansion(lca::Species(0), i), Shell::shells[i].getL(), nu * t, p0);
            CHECK_NEAR(mf / (neutron ? Z : A - Z), numbers[i] * R * R, 1e-7);
            sum += numbers[i];
        }
        CHECK_NEAR(sum, neutron ? A - Z : Z, 1e-10);
        if (A == 16) { // 16O by hand: 0s 1.6, 0p 6.4 (manual, sec. Spectral function)
            CHECK_NEAR(numbers[0], 1.6, 1e-12);
            CHECK_NEAR(numbers[1], 6.4 * 2 / 3, 1e-12);
        }
    }
    NucleusIso nucleus(DATA_MOSH_DIR, "/tmp", A, Z);
    const driver::Norms norms = driver::compute_norms(nucleus, s);
    const std::vector<double> k = {0., 0.5, 1.2, 2.5, 4.};
    const lca::ObDistribution n = density_iso_ob3(&nucleus, norms.total, s).compute(k);
    const driver::ShellSplit split = driver::compute_shell_split(nucleus, s, norms, k, 2.);
    for (const bool proton : {true, false}) {
        const auto& total = n.values[proton ? 4 : 5];
        double high = 0., high_pairs = 0., low = 0., low_pairs = 0.;
        std::vector<double> mf(k.size(), 0.), corr(k.size(), 0.);
        for (const auto& single : split.shells)
            if (single.proton == proton) {
                high += single.high.mf;
                low += single.norm.mf;
                for (size_t i = 0; i < k.size(); i++) {
                    mf[i] += single.n[i].mf;
                    corr[i] += single.n[i].corr();
                }
            }
        for (const lca::ShellPart& part : split.pairs)
            if (part.channel == (proton ? 0 : 1) || part.channel == (proton ? 2 : 3)) {
                high_pairs += part.high.mf;
                low_pairs += part.norm.mf;
            }
        CHECK_NEAR(high, high_pairs, 1e-9);
        CHECK_NEAR(low, low_pairs, 1e-8);
        for (size_t i = 0; i < k.size(); i++) {
            CHECK_NEAR(mf[i], total[lca::ObDistribution::MF][i], 1e-10 * total[lca::ObDistribution::MF][0]);
            CHECK_NEAR(corr[i], total[lca::ObDistribution::CORR][i], 1e-10 * total[lca::ObDistribution::MF][0]);
        }
    }
}

} // namespace

int main() {
    options::Settings s;
    compare(7, 3, s, {}, true);
    compare(18, 8, s, {}, true);
    s.central = options::Central::VMC;
    s.corr = options::Correlations(true, true, false);
    compare(12, 6, s, {}, true);
    lca::StateSelection selection;
    selection.lA = 0;
    selection.lB = 1;
    s = options::Settings();
    compare(9, 4, s, selection, false);
    selection = lca::StateSelection();
    selection.S = 1;
    compare(27, 13, s, selection, false);
    at_rest(27, 13, s, selection);
    at_rest(3, 1, s);
    at_rest(7, 3, s);
    at_rest(22, 8, s);
    selection = lca::StateSelection();
    selection.lA = 0;
    selection.lB = 1;
    at_rest(9, 4, s, selection);
    selection = lca::StateSelection();
    selection.nA = selection.nB = 0;
    selection.T = 0;
    s.central = options::Central::VMC;
    at_rest(16, 8, s, selection);
    for (const auto& nucleus : {std::array<int, 2>{{7, 3}}, {{12, 6}}, {{16, 8}}, {{18, 8}}, {{40, 20}}}) shells_at_rest(nucleus[0], nucleus[1]);
    bool refused = false;
    try {
        lca::ShellPairDensity(lca::shell_pairs(2, 1), DATA_MOSH_DIR, s, s.nu(2), {0.}, 2., {}, 1., 2);
    } catch (const lca::Error&) { refused = true; }
    CHECK(refused);
    return test_report();
}
