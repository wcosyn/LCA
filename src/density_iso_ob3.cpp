#include "density_iso_ob3.h"

#include "driver_steps.h"
#include "lca_error.h"
#include "one_body_density.h"
#include "oscillator_reference.h"
#include "parts_at_rest.h"
#include "projected_links.h"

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
    if (approximate) {
        result.values = at_rest(k, lca::Space::Momentum, selected).values;
        return result;
    }
    one_body(result, k, lca::Space::Momentum, selected);
    return result;
}

lca::ObDistribution density_iso_ob3::compute_density(const std::vector<double>& r) {
    lca::ObDistribution result({}, r);
    if (approximate) result.values = at_rest(r, lca::Space::Coordinate, lca::StateSelection()).values;
    else one_body(result, r, lca::Space::Coordinate, lca::StateSelection());
    return result;
}

lca::ObDistribution density_iso_ob3::at_rest(const std::vector<double>& points, lca::Space space, const lca::StateSelection& selected) {
    typedef lca::ObDistribution D;
    typedef lca::PartsAtRest::Part Part;
    const lca::OscillatorReference reference(*nucleus, settings);
    const lca::PartsAtRest parts_at_rest(*nucleus, reference, points, space);
    const std::vector<double>& all = parts_at_rest.points();
    const IsoMatrixElement norms = driver::compute_norms(*reference.nucleus, reference.settings).total;
    // the nucleus and the oscillator with the motion and without it
    const auto distribution = [&](int i, bool parts) {
        options::Settings s = i == 0 ? settings : reference.with(i == 2);
        if (i == 0) s.cm = false;
        if (!parts) s.corr = options::Correlations(false, false, false);
        density_iso_ob3 one(i == 0 ? nucleus : reference.nucleus.get(), i == 0 ? norm : norms, s);
        if (parts) one.select(selection);
        else one.selected_links = std::make_shared<const lca::ProjectedLinks>(one.nucleus->projected_links(), lca::StateSelection());
        D result({}, all);
        one.one_body(result, all, space, parts ? selected : lca::StateSelection());
        return result;
    };
    const D c[3] = {distribution(0, true), distribution(1, true), distribution(2, true)};
    std::vector<D> whole; // mean field of all pair states, from the links as the one of a selection
    const bool selects = selected.any() || selection.any();
    if (selects)
        for (int i = 0; i < 3; i++) whole.push_back(distribution(i, false));
    std::array<std::vector<double>, 4> shells; // the same from the functions of the shells
    for (size_t i = 0; i < all.size() && selects; i++) {
        const IsoMatrixElement mf = mean_field_of_shells(all[i], space) / norm * (1. / (A - 1));
        for (int channel = 0; channel < 4; channel++) shells[channel].push_back(mf.getValue(channel));
    }
    std::array<std::vector<std::vector<double>>, 4> x; // pp, nn, np_p, np_n; the other channels are sums of these
    for (int channel = 0; channel < 4; channel++) {
        x[channel].assign(D::COLUMNS, std::vector<double>(all.size(), 0.));
        const auto part = [&](const D& d, int column) { return Part{d.values[channel][column], parts_at_rest.integral(d.values[channel][column])}; };
        const D* const mf = selects ? whole.data() : c;
        const lca::PartsAtRest::MeanFields mean_field = {lca::Species(channel % 2), selects ? Part{shells[channel], parts_at_rest.integral(shells[channel])} : part(c[0], D::MF), part(mf[1], D::MF), part(mf[2], D::MF)};
        const Part sum = part(mf[0], D::MF);
        if (mean_field.own.integral == 0. || mean_field.moving.integral == 0.) continue; // no such pairs
#pragma omp parallel for
        for (int column = 0; column < D::COLUMNS; column++) {
            const Part own = part(c[0], column), moving = part(c[1], column), rest = part(c[2], column);
            x[channel][column] = column == D::MF ? parts_at_rest.correct_mean_field(mean_field, sum, own, moving, rest) : parts_at_rest.correct(mean_field, own, moving, rest.values);
        }
        for (size_t i = 0; i < all.size(); i++) x[channel][D::TOTAL][i] = x[channel][D::MF][i] + x[channel][D::CORR][i];
    }
    D result({}, points);
    for (size_t i = 0; i < points.size(); i++) {
        const size_t k = parts_at_rest.position(points[i]);
        const auto channels = [&](int column) { return IsoMatrixElement(x[0][column][k], x[1][column][k], x[2][column][k], x[3][column][k]); };
        std::array<IsoMatrixElement, 6> parts;
        for (int part = 0; part < 6; part++) parts[part] = channels(D::CENTRAL + part);
        const IsoMatrixElement mf = channels(D::MF), corr = channels(D::CORR);
        result.store(i, mf, corr, mf + corr, parts, 1.);
    }
    return result;
}

IsoMatrixElement density_iso_ob3::mean_field_of_shells(double x, lca::Space space) const {
    return nucleus->mean_field().sum_over_pairs(A, nucleus->getZ(), [&](const lca::MeanField::Expansion& c, int l) {
        const double value = space == lca::Space::Momentum ? lca::momentum_function(c, l, nu, x) : lca::radial_function(c, l, nu, x);
        return value * value;
    });
}

void density_iso_ob3::one_body(lca::ObDistribution& result, const std::vector<double>& points, lca::Space space, const lca::StateSelection& selected) {
    const bool cm = settings.cm && !approximate;
    options::Settings s;
    s.central = central_type;
    s.corr = options::Correlations(bcentral, tensor, spinisospin);
    const lca::OneBodyDensity density(links(), s, nu, points, selected, 1., space, cm ? A : 0);
    // The mean field of all states from the occupied functions, if there are links that are left out: they matter where it is very small
    const bool functions = nucleus->mean_field_from_functions() && !selected_links && !selected.any();
    const auto mean_field = [&](size_t i) {
        if (!functions) return density.mean_field(i);
        return mean_field_of_shells(points[i], space);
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
