// Test: selections of pair states and the split by shells without the motion of the centre of mass, for a mean field that is not an oscillator (lca::PartsAtRest)
// (1) oscillator functions of another nu, expanded: the exact result of the oscillator, for selections in momentum and coordinate space and for all pairs of shells and single shells;
// (2) Woods-Saxon functions: the parts add up to the whole distribution, norms, momentum distribution of the shells of 12C against manual/checks/woods_saxon_spectral_checks.py;
// (3) size of the error: an oscillator corrected with the reference of a nu that is 7% too large;
// (4) a mean field that underflows at one point.
#include "check.h"
#include "density_iso_ob3.h"
#include "driver.h"
#include "driver_steps.h"
#include "mean_field.h"
#include "oscillator_reference.h"
#include "parts_at_rest.h"
#include "paths.h"
#include "shell.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace {

typedef lca::ObDistribution D;

lca::StateSelection select(int S, int lA = -1, int lB = -1) {
    lca::StateSelection x;
    x.S = S;
    x.lA = lA;
    x.lB = lB;
    return x;
}

/// The functions of the first shells of the oscillator with nu2, expanded in those of nu
std::vector<lca::MeanField::Expansion> scaled(int shells, double nu2, double nu, int quanta) {
    const lca::Nodes rule = lca::gauss_legendre(200, 0., 14. / std::sqrt(std::min(nu, nu2)));
    std::vector<lca::MeanField::Expansion> all;
    for (int i = 0; i < shells; i++) {
        const Shell& s = Shell::shells[i];
        lca::MeanField::Expansion c;
        double sum = 0.;
        for (int n = 0; 2 * n + s.getL() <= quanta; n++) {
            double overlap = 0.;
            for (size_t k = 0; k < rule.x.size(); k++)
                overlap += rule.w[k] * rule.x[k] * rule.x[k] * lca::uncorrelatedradialwf(n, s.getL(), rule.x[k], nu) * lca::uncorrelatedradialwf(s.getN(), s.getL(), rule.x[k], nu2);
            c.push_back(overlap);
            sum += overlap * overlap;
        }
        for (double& x : c) x /= std::sqrt(sum);
        all.push_back(c);
    }
    return all;
}

/// A selected distribution
D selected(NucleusIso& nucleus, const options::Settings& s, const lca::StateSelection& selection, const std::vector<double>& x, bool momentum) {
    density_iso_ob3 density(&nucleus, driver::compute_norms(nucleus, s).total, s);
    density.select(selection);
    return momentum ? density.compute(x) : density.compute_density(x);
}

/// Largest difference relative to a scale per channel
double worst(const D& a, const D& b, const D& scale) {
    double result = 0.;
    for (int channel = 0; channel < D::CHANNELS; channel++)
        for (int column = 0; column < D::COLUMNS; column++)
            for (size_t i = 0; i < a.values[channel][column].size(); i++)
                result = std::max(result, std::fabs(a.values[channel][column][i] - b.values[channel][column][i]) / scale.values[channel][D::TOTAL][0]);
    return result;
}

/// (1)
void other_parameter(int A, int Z) {
    options::Settings s, t;
    t.cm = s.cm = true;
    s.a *= 1.06;
    s.b *= 1.06;
    const std::vector<lca::MeanField::Expansion> f = scaled(2, t.nu(A), s.nu(A), 11);
    NucleusIso a(paths::cache_dir(), paths::cache_dir(), A, Z, std::make_shared<const lca::MeanField>(std::array<std::vector<lca::MeanField::Expansion>, 2>{{f, f}}, s.nu(A), "scaled"), 1e-13);
    NucleusIso b(paths::cache_dir(), paths::cache_dir(), A, Z);
    const std::vector<double> x = {0., 0.7, 1.5, 2.6, 4.};
    for (const bool momentum : {true, false}) {
        const D whole = selected(b, t, {}, x, momentum);
        for (const lca::StateSelection& selection : {select(1), select(-1, 0, A > 4 ? 1 : 0)}) {
            if (momentum && (selection.S == 1) == (A > 4)) continue; // time
            const double w = worst(selected(a, s, selection, x, momentum), selected(b, t, selection, x, momentum), whole);
            std::printf("A = %d,%s, %s: %.1e of the maximum\n", A, selection.describe().c_str(), momentum ? "n(p)" : "rho(r)", w);
            CHECK(w < 1e-5);
        }
    }
    const driver::ShellSplit u = driver::compute_shell_split(a, s, driver::compute_norms(a, s), x, 2.), v = driver::compute_shell_split(b, t, driver::compute_norms(b, t), x, 2.);
    double w = 0., integrals = 0., scale = 0.;
    const auto compare = [&](const lca::ShellPart::Terms& c, const lca::ShellPart::Terms& d, double& largest) {
        largest = std::max(largest, std::fabs(c.mf - d.mf));
        for (int i = 0; i < lca::ShellPart::TERMS; i++) largest = std::max(largest, std::fabs(c.terms[i] - d.terms[i]));
    };
    CHECK(u.pairs.size() == v.pairs.size() && u.shells.size() == v.shells.size());
    for (const lca::ShellPart& part : v.pairs) {
        const auto same = std::find_if(u.pairs.begin(), u.pairs.end(), [&](const lca::ShellPart& y) { return y.channel == part.channel && y.i1 == part.i1 && y.i2 == part.i2; });
        CHECK(same != u.pairs.end());
        if (same == u.pairs.end()) continue;
        scale += part.n[0].mf;
        CHECK_NEAR(same->pairs, part.pairs, 1e-9);
        for (size_t i = 0; i < x.size(); i++) compare(same->n[i], part.n[i], w);
        compare(same->norm, part.norm, integrals);
        compare(same->high, part.high, integrals);
    }
    for (size_t k = 0; k < v.shells.size(); k++) {
        CHECK(u.shells[k].proton == v.shells[k].proton && u.shells[k].shell == v.shells[k].shell);
        for (size_t i = 0; i < x.size(); i++) compare(u.shells[k].n[i], v.shells[k].n[i], w);
        compare(u.shells[k].norm, v.shells[k].norm, integrals);
        compare(u.shells[k].high, v.shells[k].high, integrals);
    }
    std::printf("A = %d, split by shells: %.1e of the maximum, integrals %.1e nucleons\n", A, w / scale, integrals);
    CHECK(w < 1e-3 * scale);
    CHECK(integrals < 1e-3);
}

/// (2)
void woods_saxon_selections(int A, int Z) {
    options::Settings s;
    s.cm = true;
    s.mean_field = options::MeanField::WoodsSaxon;
    const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
    const driver::Norms norms = driver::compute_norms(*nucleus, s);
    options::Settings m = s;
    m.cm = false;
    // selections of S add up, and the correction does not change their integrals
    const lca::Nodes r = lca::gauss_legendre(80, 0., 18.);
    const D whole = selected(*nucleus, s, {}, r.x, false), one = selected(*nucleus, s, select(1), r.x, false), zero = selected(*nucleus, s, select(0), r.x, false), with = selected(*nucleus, m, select(1), r.x, false);
    for (int channel = 0; channel < 4; channel++)
        for (int column = 0; column < D::COLUMNS; column++) {
            double a = 0., b = 0.;
            for (size_t i = 0; i < r.x.size(); i++) {
                CHECK_NEAR(one.values[channel][column][i] + zero.values[channel][column][i], whole.values[channel][column][i], 1e-9 * whole.values[channel][D::TOTAL][0]);
                a += r.w[i] * r.x[i] * r.x[i] * one.values[channel][column][i];
                b += r.w[i] * r.x[i] * r.x[i] * with.values[channel][column][i];
            }
            CHECK_NEAR(a, b, 1e-3 * norms.total.getValue(channel)); // small links of the mean field
        }
}

void woods_saxon_shells(int A, int Z) {
    options::Settings s;
    s.cm = true;
    s.mean_field = options::MeanField::WoodsSaxon;
    const auto nucleus = driver::make_nucleus({A, Z, "x"}, s);
    const driver::Norms norms = driver::compute_norms(*nucleus, s);
    const lca::Nodes rule = lca::gauss_legendre(120, 0., 20.);
    const std::vector<double>& k = rule.x;
    const D n = density_iso_ob3(nucleus.get(), norms.total, s).compute(k);
    const driver::ShellSplit split = driver::compute_shell_split(*nucleus, s, norms, k, 2.);
    double deviation = 0.;
    for (size_t i = 0; i < k.size(); i++) {
        double mf[4] = {}, corr[4] = {}, shells[2] = {};
        for (const lca::ShellPart& part : split.pairs) {
            mf[part.channel] += part.n[i].mf;
            corr[part.channel] += part.n[i].corr();
            CHECK(part.n[i].mf > -1e-6 * n.values[part.channel][D::MF][0]);
        }
        for (const auto& single : split.shells) shells[single.proton ? 0 : 1] += single.n[i].mf;
        for (int channel = 0; channel < 4; channel++) {
            CHECK_NEAR(mf[channel], n.values[channel][D::MF][i], 1e-9 * n.values[channel][D::MF][0]);
            deviation = std::max(deviation, std::fabs(corr[channel] - n.values[channel][D::CORR][i]) / n.values[channel][D::TOTAL][0]);
        }
        for (int t = 0; t < 2; t++) CHECK_NEAR(shells[t], n.values[4 + t][D::MF][i], 1e-9 * n.values[4 + t][D::MF][0]);
    }
    // the norm of a part is the integral over its n(p); the tail above the last node is the only difference
    double tail = 0.;
    for (const lca::ShellPart& part : split.pairs) {
        double mf = 0., corr = 0.;
        for (size_t i = 0; i < k.size(); i++) {
            mf += rule.w[i] * k[i] * k[i] * part.n[i].mf;
            corr += rule.w[i] * k[i] * k[i] * part.n[i].corr();
        }
        CHECK_NEAR(mf, part.norm.mf, 1e-6);
        tail = std::max(tail, std::fabs(corr - part.norm.corr()));
    }
    std::printf("integrals of the correlated parts of the pairs of shells vs their norms: %.1e nucleons\n", tail);
    CHECK(tail < 1e-4);
    double all = 0., single_shells = 0.;
    for (const lca::ShellPart& part : split.pairs) all += part.norm.mf + part.norm.corr();
    for (const auto& single : split.shells) single_shells += single.norm.mf + single.norm.corr();
    std::printf("A = %d, Woods-Saxon: correlated part of the pairs of shells vs obmd %.1e of the maximum, %.5f and %.5f nucleons\n", A, deviation, all, single_shells);
    CHECK(deviation < 2e-3); // pair states of high energy are left out in the split
    CHECK_NEAR(all, A, 2e-3 * A);
    CHECK_NEAR(single_shells, A, 2e-3 * A);
}

/// (4) A mean field that is the smallest double at one node: the exact one is noise there, their ratio overflows (108Ag, found in #256)
void underflow(int A, int Z) {
    const options::Settings s;
    const std::vector<lca::MeanField::Expansion> f = scaled(2, s.nu(A), s.nu(A), 2);
    NucleusIso nucleus(paths::cache_dir(), paths::cache_dir(), A, Z, std::make_shared<const lca::MeanField>(std::array<std::vector<lca::MeanField::Expansion>, 2>{{f, f}}, s.nu(A), "scaled"), 1e-13);
    const lca::OscillatorReference reference(nucleus, s);
    const lca::PartsAtRest at_rest(nucleus, reference, {0., 1.}, lca::Space::Momentum);
    const size_t n = at_rest.points().size(), j = n / 20; // a point where the exact mean field is large, so that the ratio is certainly infinite
    const auto corrected = [&](double value) {
        std::vector<double> v(n);
        for (size_t i = 0; i < n; i++) v[i] = std::exp(-at_rest.points()[i]);
        v[j] = value;
        const lca::PartsAtRest::Part x = {v, at_rest.integral(v)};
        return at_rest.correct_mean_field({lca::Species::Proton, x, x, x}, x, x, x, x);
    };
    const std::vector<double> a = corrected(5e-324), b = corrected(1e-200);
    double largest = 0.;
    for (size_t i = 0; i < n; i++) {
        CHECK(std::isfinite(a[i]));
        CHECK_NEAR(a[i], b[i], 1e-10);
        largest = std::max(largest, std::fabs(b[i]));
    }
    CHECK(largest > 0.1);
    CHECK(lca::OscillatorReference::scale(5e-324, 1., 5e-324) == 1.);
    CHECK(lca::OscillatorReference::scale(-3., 1., 2.) == -1.5);
    CHECK(lca::OscillatorReference::scale(2., 0., 4.) == 2.);
}

/// (3) @param largest [mean field, correlated part] allowed deviation, part of the maximum of the whole distribution
void wrong_reference(int A, int Z, const lca::StateSelection& selection, bool momentum, const std::array<double, 2>& largest) {
    options::Settings s;
    const std::vector<lca::MeanField::Expansion> f = scaled(2, s.nu(A), s.nu(A), 2);
    NucleusIso nucleus(paths::cache_dir(), paths::cache_dir(), A, Z, std::make_shared<const lca::MeanField>(std::array<std::vector<lca::MeanField::Expansion>, 2>{{f, f}}, s.nu(A), "scaled"), 1e-13);
    NucleusIso oscillator(paths::cache_dir(), paths::cache_dir(), A, Z);
    lca::OscillatorReference reference(nucleus, s);
    reference.settings.a *= 1.07;
    std::vector<double> x;
    for (int i = 0; i <= 25; i++) x.push_back(0.2 * i);
    const lca::PartsAtRest at_rest(nucleus, reference, x, momentum ? lca::Space::Momentum : lca::Space::Coordinate);
    const std::vector<double>& all = at_rest.points();
    options::Settings rest = s;
    rest.cm = true;
    const D c = selected(nucleus, s, selection, all, momentum), whole = selected(nucleus, s, {}, all, momentum), exact = selected(oscillator, rest, selection, all, momentum);
    const D h = selected(*reference.nucleus, reference.with(false), selection, all, momentum), h_whole = selected(*reference.nucleus, reference.with(false), {}, all, momentum);
    const D i = selected(*reference.nucleus, reference.with(true), selection, all, momentum), i_whole = selected(*reference.nucleus, reference.with(true), {}, all, momentum);
    double w[2] = {}, change[2] = {};
    for (int channel = 0; channel < 4; channel++) {
        const auto part = [&](const D& d, int column) { return lca::PartsAtRest::Part{d.values[channel][column], at_rest.integral(d.values[channel][column])}; };
        const lca::PartsAtRest::MeanFields mean_field = {lca::Species(channel % 2), part(whole, D::MF), part(h_whole, D::MF), part(i_whole, D::MF)};
        for (int k = 0; k < 2; k++) {
            const int column = k == 0 ? int(D::MF) : int(D::CORR);
            const std::vector<double> y = k == 0 ? at_rest.correct_mean_field(mean_field, mean_field.own, part(c, column), part(h, column), part(i, column))
                                                 : at_rest.correct(mean_field, part(c, column), part(h, column), i.values[channel][column]);
            for (double value : x) {
                const size_t j = at_rest.position(value);
                w[k] = std::max(w[k], std::fabs(y[j] - exact.values[channel][column][j]) / whole.values[channel][D::TOTAL][at_rest.position(0.)]);
                change[k] = std::max(change[k], std::fabs(c.values[channel][column][j] - exact.values[channel][column][j]) / whole.values[channel][D::TOTAL][at_rest.position(0.)]);
            }
        }
    }
    std::printf("A = %d,%s, %s, reference with 1.07 nu: mean field %.4f, correlated part %.4f of the maximum (the correction: %.4f, %.4f)\n", A, selection.describe().c_str(), momentum ? "n(p)" : "rho(r)", w[0], w[1], change[0], change[1]);
    CHECK(w[0] < largest[0]);
    CHECK(w[1] < largest[1]);
}

} // namespace

int main(int argc, char** argv) {
    paths::setup();
    const std::string part = argc > 1 ? argv[1] : "oscillator";
    if (part == "oscillator") {
        underflow(4, 2);
        other_parameter(4, 2);
        other_parameter(7, 3);
    } else if (part == "woods-saxon") {
        woods_saxon_selections(7, 3);
        woods_saxon_shells(7, 3);
    } else {
        for (const bool momentum : {true, false}) {
            wrong_reference(4, 2, select(-1, 0, 0), momentum, {{0.001, 0.03}});
            if (!momentum) wrong_reference(12, 6, select(1), momentum, {{0.01, 0.004}});
            wrong_reference(12, 6, select(-1, 0, 0), momentum, {{0.01, 0.004}});
        }
    }
    return test_report();
}
