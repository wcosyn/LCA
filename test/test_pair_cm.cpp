// Test: n2(k, P, theta) without the motion of the centre of mass (options::Settings::cm; manual, section "Pairs without the motion of the centre of mass").
// The nucleus is in the state 0s of the oscillator, so the distribution with this motion is the one without it folded with a Gaussian: P = P_rest + (2/A) P_A, and
// P_A/A^(1/2) has the distribution exp(-P_A^2/(A nu)). The variable k is not affected.
// (1) the folding, done numerically with the momenta as vectors, gives the distribution of the calculation without cm for every k, P, theta: mean field and two-body part per
//     pair type, three-body part per channel; also with a selection of the correlated and of the measured pair;
// (2) 4He without correlations: a Gaussian with <P^2> reduced by 1-2/A;
// (3) 3H: the pair and the third nucleon have opposite momenta. In the mean field n2(P) of all pairs is the distribution of the third nucleon, n(p) with cm;
// (4) n2(k), the terms per correlation function, and what is refused.
#include "check.h"
#include "density_iso_ob3.h"
#include "lca_error.h"
#include "nucleus_iso.h"
#include "pair_density.h"
#include "pair_waves.h"
#include "relative_density.h"
#include "spectator_density.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <unistd.h>
#include <vector>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

namespace {
using lca::MeasuredPair;
using lca::PairDensity;
using lca::SpectatorChannel;
using lca::SpectatorDensity;
using lca::StateSelection;

typedef std::array<double, 3> Vector;

/// (1) @param n(k, P, cos theta) @return the distribution at (k, P, cos theta), folded with the motion of the nucleus
template <class Values, class Function>
Values fold(const Function& n, double nu, int A, double k, double P, double costheta) {
    const double width = std::sqrt(4. * nu / A); // exp(-Q^2/width^2), Q = (2/A) P_A
    const lca::Nodes q = lca::gauss_legendre(30, 0., 6.5 * width), c = lca::gauss_legendre(A == 3 ? 26 : 16, -1., 1.);
    const int angles = A == 3 ? 24 : 14;
    const double s = std::sqrt(1. - costheta * costheta);
    Values sum = {};
    for (size_t i = 0; i < q.x.size(); i++)
        for (size_t j = 0; j < c.x.size(); j++)
            for (int m = 0; m < angles; m++) { // P along z, k in the (x, z) plane
                const double phi = 2. * M_PI * (m + 0.5) / angles, st = std::sqrt(1. - c.x[j] * c.x[j]);
                const Vector rest = {{q.x[i] * st * std::cos(phi), q.x[i] * st * std::sin(phi), P + q.x[i] * c.x[j]}};
                const double size = std::sqrt(rest[0] * rest[0] + rest[1] * rest[1] + rest[2] * rest[2]);
                const double w = q.w[i] * q.x[i] * q.x[i] * c.w[j] * 2. * M_PI / angles * std::exp(-q.x[i] * q.x[i] / (width * width)) * std::pow(M_PI, -1.5) / (width * width * width);
                const Values value = n(k, size, (rest[0] * s + rest[2] * costheta) / size);
                for (size_t v = 0; v < value.size(); v++)
                    sum[v] += w * value[v];
            }
    return sum;
}

void folding(int A, int Z, options::Settings s, const StateSelection& selection = StateSelection(), const MeasuredPair& measured = MeasuredPair()) {
    NucleusIso nucleus(DATA_MOSH_DIR, ".", A, Z);
    const double nu = s.nu(A);
    options::Settings rest = s;
    rest.cm = true;
    const double points[][3] = {{0.3, 0.2, 0.3}, {1.2, 0.8, -0.6}, {1.5, 2.8, 0.9}, {2.5, 0.4, 0.5}};

    const SpectatorDensity three(nucleus, s, 6., selection, false, measured), three_rest(nucleus, rest, 9., selection, false, measured);
    double worst[3] = {0., 0., 0.}, change = 0.;
    SpectatorDensity::Channels largest = {};
    std::vector<std::array<SpectatorDensity::Channels, 2>> values;
    for (const auto& x : points) {
        const auto at = [&](double k, double P, double u) { return three_rest.channels_at_angle(k, P, u, true); };
        values.push_back({{three.channels_at_angle(x[0], x[1], x[2], true), fold<SpectatorDensity::Channels>(at, nu, A, x[0], x[1], x[2])}});
        for (size_t c = 0; c < largest.size(); c++)
            largest[c] = std::max(largest[c], std::fabs(values.back()[0][c]));
        const SpectatorDensity::Channels direct = at(x[0], x[1], x[2]);
        for (size_t c = 0; c < largest.size(); c++)
            if (largest[c] > 0.) change = std::max(change, std::fabs(direct[c] - values.back()[0][c]) / largest[c]);
    }
    for (const auto& v : values)
        for (size_t c = 0; c < largest.size(); c++) {
            CHECK_NEAR(v[1][c], v[0][c], 1e-8 * largest[c] + 1e-14);
            if (largest[c] > 0.) worst[2] = std::max(worst[2], std::fabs(v[1][c] - v[0][c]) / largest[c]);
        }
    CHECK(change > 0.02); // the correction is not small, so the comparison means something
    for (size_t c = 0; c < largest.size(); c++)
        CHECK_NEAR(three.channel_norms()[c], three_rest.channel_norms()[c], 1e-12 * std::fabs(three.channel_norms()[c]) + 1e-14);
    CHECK_NEAR(three.relative(1.3)[0], three_rest.relative(1.3)[0], 1e-10 * std::fabs(three.relative(0.)[0]) + 1e-14);

    const int Kmax = PairDensity::largest_multipole(nucleus, s.corr.tensor, true);
    for (const auto& x : points) {
        const PairDensity two(nucleus, s, {x[0]}, {x[1], 0.}, Kmax, selection.with(measured), true);
        // the folding needs many P: a table of the multipoles would need interpolation, so all points are calculated together
        std::vector<double> Ps, us;
        fold<std::array<double, 1>>([&](double, double P, double u) { Ps.push_back(P); us.push_back(u); return std::array<double, 1>(); }, nu, A, x[0], x[1], x[2]);
        const PairDensity two_rest(nucleus, rest, {x[0]}, Ps, Kmax, selection.with(measured), true);
        size_t i = 0;
        const auto folded = fold<std::array<double, 6>>([&](double, double, double) {
            std::array<double, 6> v;
            for (int type = 0; type < 3; type++)
                for (int part = 0; part < 2; part++)
                    v[2 * type + part] = two_rest.at_angle(PairDensity::Type(PairDensity::PP + type), PairDensity::Part(part), us[i], i, 0);
            i++;
            return v;
        }, nu, A, x[0], x[1], x[2]);
        for (int type = 0; type < 3; type++)
            for (int part = 0; part < 2; part++) {
                const PairDensity::Type t = PairDensity::Type(PairDensity::PP + type);
                const double expected = two.at_angle(t, PairDensity::Part(part), x[2], 0, 0), scale = std::fabs(two.get(t, PairDensity::Part(part), 0, 1, 0)) + std::fabs(expected);
                CHECK_NEAR(folded[2 * type + part], expected, 1e-9 * scale);
                if (scale > 0.) worst[part] = std::max(worst[part], std::fabs(folded[2 * type + part] - expected) / scale);
            }
    }
    std::printf("A = %d, Z = %d%s%s: folded with the motion of the nucleus, deviation of the mean field %.1e, two-body part %.1e, three-body part %.1e; size of the correction %.2f\n", A, Z,
                selection.describe().c_str(), measured.describe().c_str(), worst[0], worst[1], worst[2], change);
}

/// (2), (3)
void closed_forms() {
    options::Settings s;
    s.cm = true;
    s.corr = {false, false, false};
    const std::vector<double> ks = {0., 0.7}, Ps = {0., 0.6, 2., 6.};
    NucleusIso helium(DATA_MOSH_DIR, ".", 4, 2);
    const PairDensity density(helium, s, ks, Ps, 0);
    const double nu = s.nu(4), a = 0.5 * nu, b = 2. * nu * 0.5; // exp(-k^2/a) exp(-P^2/b)
    for (size_t i = 0; i < Ps.size(); i++)
        for (size_t j = 0; j < ks.size(); j++) {
            const double expected = 4. * 16. / M_PI * std::pow(a * b, -1.5) * std::exp(-ks[j] * ks[j] / a - Ps[i] * Ps[i] / b);
            CHECK_NEAR(density.get(PairDensity::NP, PairDensity::MF, 0, i, j), expected, 1e-10 * expected);
        }

    NucleusIso tritium(DATA_MOSH_DIR, ".", 3, 1);
    const std::vector<double> points = {0., 0.5, 1.4};
    const lca::ObDistribution n = density_iso_ob3(&tritium, IsoMatrixElement(1., 1., 1., 1.), s).compute(points);
    const lca::Nodes k = lca::gauss_legendre(40, 0., 5.);
    const PairDensity pairs(tritium, s, k.x, points, 0);
    for (size_t i = 0; i < points.size(); i++) {
        double sum = 0.;
        for (size_t j = 0; j < k.x.size(); j++) sum += k.w[j] * k.x[j] * k.x[j] * pairs.get(PairDensity::ALL, PairDensity::MF, 0, i, j);
        CHECK_NEAR(sum, n.values[6][lca::ObDistribution::MF][i], 1e-9 * sum);
    }
}

/// (4)
void other() {
    NucleusIso nucleus(DATA_MOSH_DIR, ".", 7, 3), deuteron(DATA_MOSH_DIR, ".", 2, 1);
    options::Settings s;
    s.cm = true;
    const std::vector<double> ks = {0.5, 2.}, Ps = {0., 1., 2.5};
    const PairDensity two(nucleus, s, ks, Ps, 0, StateSelection(), false, true);
    for (size_t i = 0; i < Ps.size(); i++) {
        double sum = 0.;
        for (int t = 0; t < lca::PairTerms::COUNT; t++) sum += two.term(PairDensity::NP, t, i, 1);
        CHECK_NEAR(sum, two.get(PairDensity::NP, PairDensity::TWO_BODY, 0, i, 1), 1e-12 * std::fabs(two.get(PairDensity::NP, PairDensity::TWO_BODY, 0, 0, 1)));
    }
    const SpectatorDensity three(nucleus, s, 5., StateSelection(), true);
    SpectatorDensity::TermChannels terms;
    const auto all = three.channel_multipoles(1.1, 1.7, 0, &terms);
    for (int c = 0; c < SpectatorChannel::COUNT; c++) {
        double sum = 0.;
        for (const auto& t : terms) sum += t[c];
        CHECK_NEAR(sum, all[0][c], 1e-12 * std::fabs(all[0][c]) + 1e-15);
    }
    // the integrals of the parts over k and P are the norms
    const lca::Nodes k = lca::gauss_legendre(50, 0., 9.), P = lca::gauss_legendre(40, 0., 18.);
    const SpectatorDensity far(nucleus, s, 18.);
    SpectatorDensity::Channels integral = {};
    for (size_t i = 0; i < k.x.size(); i++)
        for (size_t j = 0; j < P.x.size(); j++) {
            const auto value = far.channel_multipoles(k.x[i], P.x[j], 0);
            for (int c = 0; c < SpectatorChannel::COUNT; c++) integral[c] += k.w[i] * P.w[j] * std::pow(k.x[i] * P.x[j], 2) * value[0][c];
        }
    for (int c = 0; c < SpectatorChannel::COUNT; c++) CHECK_NEAR(integral[c], far.channel_norms()[c], 1e-3 * std::fabs(far.channel_norms()[c]) + 1e-12);
    // n2(k) of the deuteron exists with cm, n2(k, P) does not
    options::Settings moving = s;
    moving.cm = false;
    const lca::RelativeDensity rest(deuteron, s, ks, false), ordinary(deuteron, moving, ks, false);
    for (size_t i = 0; i < ks.size(); i++)
        CHECK_NEAR(rest.get(PairDensity::NP, PairDensity::TWO_BODY, i), ordinary.get(PairDensity::NP, PairDensity::TWO_BODY, i), 1e-12);
    bool refused = false;
    try {
        PairDensity(deuteron, s, ks, Ps, 0);
    } catch (const lca::Error&) { refused = true; }
    CHECK(refused);
}
} // namespace

int main() {
    char directory[] = "/tmp/lca_pair_cm_XXXXXX";
    if (!mkdtemp(directory) || chdir(directory)) return 1;
    options::Settings hard, vmc;
    vmc.central = options::Central::VMC;
    folding(3, 1, hard);
    folding(4, 2, vmc);
    folding(7, 3, hard);
    folding(18, 8, vmc);
    StateSelection s_waves;
    s_waves.lA = s_waves.lB = 0;
    MeasuredPair triplet;
    triplet.S = 1;
    triplet.T = 0;
    folding(7, 3, vmc, s_waves);
    folding(7, 3, hard, StateSelection(), triplet);
    closed_forms();
    other();
    return test_report();
}
