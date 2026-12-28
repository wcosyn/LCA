#include "density_iso_ob3.h"

#include "density_at_rest.h"
#include "driver_steps.h"
#include "lca_error.h"
#include "one_body_density.h"
#include "oscillator_reference.h"
#include "projected_links.h"
#include "sphbessel.h"

#include <algorithm>
#include <cmath>

namespace {
/// @param nucleus the nucleus @param s settings @return the settings without cm if the correction is made afterwards
options::Settings without_reference(const NucleusIso& nucleus, options::Settings s) {
    if (lca::OscillatorReference::needed(nucleus, s)) s.cm = false;
    return s;
}
} // namespace

density_iso_ob3::density_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s)
    : distribution_iso_ob(nucleus, norm, without_reference(*nucleus, s)), settings(s), approximate(lca::OscillatorReference::needed(*nucleus, s)) {
}

lca::ObDistribution density_iso_ob3::compute(const std::vector<double>& k, int nA, int lA, int nB, int lB) {
    check_selection(nA, lA, nB, lB);
    lca::ObDistribution result(k);
    lca::StateSelection selected; // the links() have the one of select()
    selected.nA = nA;
    selected.lA = lA;
    selected.nB = nB;
    selected.lB = lB;
    if (approximate && !selected.any()) {
        result.values = at_rest(k, lca::Space::Momentum).values;
        return result;
    }
    one_body(result, k, lca::Space::Momentum, selected);
    return result;
}

lca::ObDistribution density_iso_ob3::compute_density(const std::vector<double>& r) {
    lca::ObDistribution result({}, r);
    if (approximate) result.values = at_rest(r, lca::Space::Coordinate).values;
    else one_body(result, r, lca::Space::Coordinate, lca::StateSelection());
    return result;
}

lca::ObDistribution density_iso_ob3::at_rest(const std::vector<double>& points, lca::Space space) {
    typedef lca::ObDistribution D;
    typedef lca::OscillatorReference Reference;
    const bool momentum = space == lca::Space::Momentum;
    if (A < 3) throw lca::Error("the distributions of the deuteron without the motion of the centre of mass are there for the oscillator mean field only"); // its relative wave function is needed
    // the integrals of the columns are needed too: add the nodes of a rule to the points
    const lca::Nodes rule = lca::gauss_legendre(560, 0., momentum ? options::Grid::K_LIMIT : options::Grid::R_LIMIT);
    std::vector<double> all(points);
    all.insert(all.end(), rule.x.begin(), rule.x.end());
    std::sort(all.begin(), all.end());
    const auto position = [&](double x) { return size_t(std::lower_bound(all.begin(), all.end(), x) - all.begin()); };
    std::vector<size_t> node;
    for (double x : rule.x) node.push_back(position(x));
    const size_t n = all.size();
    const Reference reference(*nucleus, settings);
    const IsoMatrixElement norms = driver::compute_norms(*reference.nucleus, reference.settings).total;
    D own({}, all), moving({}, all), rest({}, all);
    one_body(own, all, space, lca::StateSelection());
    density_iso_ob3(reference.nucleus.get(), norms, reference.with(false)).one_body(moving, all, space, lca::StateSelection());
    density_iso_ob3(reference.nucleus.get(), norms, reference.with(true)).one_body(rest, all, space, lca::StateSelection());
    const lca::DensityAtRest exact(nucleus->mean_field(), A, nucleus->getZ(), nucleus->mean_field().nu(), space);
    const auto integral = [&](const std::vector<double>& values) {
        double sum = 0.;
        for (size_t i = 0; i < node.size(); i++) sum += rule.w[i] * rule.x[i] * rule.x[i] * values[node[i]];
        return sum;
    };
    std::array<std::vector<double>, 2> mean_field;
    for (int t = 0; t < 2; t++)
        for (double x : all) mean_field[t].push_back(exact.density(lca::Species(t), x));
    // Change of the remainder: Fourier transform times (factor - 1), and back. A momentum distribution does not vanish at the end of the rule: smooth cut, the change is tiny there
    const lca::Nodes q = lca::gauss_legendre(560, 0., 40.); // the transform of a Woods-Saxon n(p) falls off as exp(-kappa x) only, a cut at 15 fm spoils n(p) above 7 fm^-1
    const size_t nq = q.x.size();
    const double nu_reference = reference.settings.nu(A), width = 4. * A * (momentum ? 1. / nu_reference : nu_reference);
    std::vector<double> bessel(nq * n), factor(nq), weight(node.size()); // j0(qr)
    for (size_t i = 0; i < node.size(); i++) {
        const double edge = momentum ? std::max(rule.x[i] / options::Grid::K_LIMIT - 0.8, 0.) / 0.2 : 0.;
        weight[i] = rule.w[i] * rule.x[i] * rule.x[i] * std::pow(std::cos(0.5 * M_PI * edge), 2);
    }
#pragma omp parallel for
    for (size_t iq = 0; iq < nq; iq++) {
        const double l = q.x[iq] * q.x[iq] / width;
        factor[iq] = 2. / M_PI * q.w[iq] * q.x[iq] * q.x[iq] * std::expm1(l / (1. + 0.5 * l));
        for (size_t i = 0; i < n; i++) bessel[iq * n + i] = lca::sph_bessel_jl(0, q.x[iq] * all[i]);
    }
    const auto correct = [&](std::vector<double>& remainder) {
        std::vector<double> change(n, 0.);
        for (size_t iq = 0; iq < nq; iq++) {
            double F = 0.;
            for (size_t i = 0; i < node.size(); i++) F += weight[i] * bessel[iq * n + node[i]] * remainder[node[i]];
            F *= factor[iq];
            for (size_t i = 0; i < n; i++) change[i] += F * bessel[iq * n + i];
        }
        for (size_t i = 0; i < n; i++) remainder[i] += change[i];
    };
    std::array<std::vector<std::vector<double>>, 4> x; // pp, nn, np_p, np_n; the other channels are sums of these
    for (int channel = 0; channel < 4; channel++) {
        x[channel].assign(D::COLUMNS, std::vector<double>(n, 0.));
        const auto &c = own.values[channel], &h = moving.values[channel], &h_rest = rest.values[channel];
        const double mf = integral(c[D::MF]), oscillator = integral(h[D::MF]);
        if (mf == 0. || oscillator == 0.) continue; // no such pairs
        for (int column = 0; column < D::COLUMNS; column++) {
            const double w = integral(c[column]), wh = integral(h[column]) / oscillator;
            std::vector<double> remainder(n, 0.);
            if (column != D::MF) {
                for (size_t i = 0; i < n; i++) remainder[i] = c[column][i] - w / mf * c[D::MF][i] - (h[column][i] - wh * h[D::MF][i]);
                correct(remainder);
            }
            for (size_t i = 0; i < n; i++) x[channel][column][i] = w * mean_field[channel % 2][i] + h_rest[column][i] - wh * h_rest[D::MF][i] + remainder[i];
        }
    }
    D result({}, points);
    for (size_t i = 0; i < points.size(); i++) {
        const size_t k = position(points[i]);
        const auto channels = [&](int column) { return IsoMatrixElement(x[0][column][k], x[1][column][k], x[2][column][k], x[3][column][k]); };
        std::array<IsoMatrixElement, 6> parts;
        for (int part = 0; part < 6; part++) parts[part] = channels(D::CENTRAL + part);
        const IsoMatrixElement mf = channels(D::MF), corr = channels(D::CORR);
        result.store(i, mf, corr, mf + corr, parts, 1.);
    }
    return result;
}

void density_iso_ob3::one_body(lca::ObDistribution& result, const std::vector<double>& points, lca::Space space, const lca::StateSelection& selected) {
    const bool cm = settings.cm && !approximate;
    options::Settings s;
    s.central = central_type;
    s.corr = options::Correlations(bcentral, tensor, spinisospin);
    // a selection acts on the relative motion of the pair, the motion of the nucleus is a factor for it too (oscillator only)
    if (approximate && (selected.any() || selection.any())) throw lca::Error("the motion of the centre of mass cannot be removed from a selection of pair states with other functions than those of the oscillator");
    const lca::OneBodyDensity density(links(), s, nu, points, selected, 1., space, cm ? A : 0);
    // The mean field of all states from the occupied functions, if there are links that are left out: they matter where it is very small
    const bool functions = nucleus->mean_field_from_functions() && !selected_links && !selected.any();
    const auto mean_field = [&](size_t i) {
        if (!functions) return density.mean_field(i);
        return nucleus->mean_field().sum_over_pairs(A, nucleus->getZ(), [&](const lca::MeanField::Expansion& c, int l) {
            const double value = space == lca::Space::Momentum ? lca::momentum_function(c, l, nu, points[i]) : lca::radial_function(c, l, nu, points[i]);
            return value * value;
        });
    };
    for (size_t i = 0; i < points.size(); i++) {
        // factor 1/(A-1) because a one-body operator is calculated as a two-body operator; norm: denominator matrix element
        const IsoMatrixElement mf = mean_field(i) / norm * (1. / (A - 1));
        std::array<IsoMatrixElement, 6> parts = density.terms(i);
        IsoMatrixElement corr;
        for (IsoMatrixElement& part : parts) {
            part = part / norm;
            corr += part;
        }
        result.store(i, mf, corr, mf + corr, parts, 1.);
    }
}

void density_iso_ob3::write_density_files(const std::vector<std::string>& files) {
    double mf, corr;
    write_result(files, [&] { return compute_density(grid.density_r()); }, mf, corr, -1, -1, -1, -1);
}

lca::ObDistribution density_iso_ob3::compute_multipoles(const std::vector<double>& k, int nA, int lA, int nB, int lB) {
    check_selection(nA, lA, nB, lB);
    // The order k of the Bessel function with the one-body momentum (l1 in the master formula) is the same on both sides, so the distribution is a
    // sum of independent terms in it. No chi integral is needed in two slices.
    const int largest = lca::largest_order(links(), qmax);
    const double factor = 2. / M_PI * sqrt(8); // 4\sqrt{2}/\pi in the master formula (eq:ob_master in the manual)
    return sum_slices(k, {}, nA, lA, nB, lB, largest, slice_width, factor, true);
}

lca::ObDistribution density_iso_ob3::compute_on_grid(int nA, int lA, int nB, int lB) {
    return compute(grid.k(), nA, lA, nB, lB);
}
