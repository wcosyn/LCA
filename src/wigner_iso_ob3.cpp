#include "wigner_iso_ob3.h"

#include "driver_steps.h"
#include "lca_error.h"
#include "one_body_density.h"
#include "oscillator_reference.h"
#include "pair_waves.h"
#include "projected_links.h"
#include "wigner_at_rest.h"
#include "wigner_density.h"

#include <algorithm>
#include <cmath>

namespace {
/// @param nucleus the nucleus @param s settings @return the settings without cm if the correction is made afterwards
options::Settings without_reference(const NucleusIso& nucleus, options::Settings s) {
    if (lca::OscillatorReference::needed(nucleus, s)) s.cm = false;
    return s;
}
} // namespace

wigner_iso_ob3::wigner_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s)
    : distribution_iso_ob(nucleus, norm, without_reference(*nucleus, s)), settings(s), approximate(lca::OscillatorReference::needed(*nucleus, s)) {
    if (s.cm && A < 3) throw lca::Error("the Wigner distribution without the motion of the centre of mass needs A >= 3");
}

int wigner_iso_ob3::automatic_slice(size_t links) {
    // Every slice computes the chi integrals again, which dominates for light nuclei; the strengths of one multipole grow with the number of links
    return 1 + (int)(12000 / std::max<size_t>(links, 1));
}

lca::ObDistribution wigner_iso_ob3::compute(const std::vector<double>& k, const std::vector<double>& r, int nA, int lA, int nB, int lB) {
    check_selection(nA, lA, nB, lB);
    lca::ObDistribution result(k, r);
    options::Settings s;
    s.central = central_type;
    s.corr = options::Correlations(bcentral, tensor, spinisospin);
    lca::StateSelection selected; // the links() have the one of select()
    selected.nA = nA;
    selected.lA = lA;
    selected.nB = nB;
    selected.lB = lB;
    if (approximate) return at_rest(k, r, selected);
    const lca::WignerDensity density(links(), s, nu, k, r, selected, 1., settings.cm ? A : 0);
    for (size_t i = 0; i < k.size(); i++) {
        for (size_t j = 0; j < r.size(); j++) {
            // factor 1/(A-1) because a one-body operator is calculated as a two-body operator; the files have the mean field without the norm of the correlated state
            const IsoMatrixElement mf = density.mean_field(i, j) * (1. / (A - 1));
            std::array<IsoMatrixElement, 6> parts = density.terms(i, j);
            IsoMatrixElement corr;
            for (IsoMatrixElement& part : parts) {
                part = part / norm;
                corr += part;
            }
            result.store(i * r.size() + j, mf, corr, mf / norm + corr, parts, 1.);
        }
    }
    return result;
}

lca::ObDistribution wigner_iso_ob3::at_rest(const std::vector<double>& k, const std::vector<double>& r, const lca::StateSelection& selected) {
    typedef lca::ObDistribution D;
    typedef std::array<IsoMatrixElement, 1 + lca::WignerDensity::TERMS> Columns; // mean field, correlated terms; all divided by the norm
    const lca::OscillatorReference reference(*nucleus, settings);
    const options::Settings& s = settings;
    const double nu_reference = reference.settings.nu(A);
    const IsoMatrixElement norm_reference = driver::compute_norms(*reference.nucleus, reference.settings).total;
    const lca::ProjectedLinks links_reference(reference.nucleus->projected_links(), selection);
    const lca::WignerDensity own(links(), s, nu, k, r, selected, 1., A, nu_reference);
    const lca::WignerDensity changed(links_reference, s, nu_reference, k, r, selected, 1., A, nu_reference), rest(links_reference, s, nu_reference, k, r, selected, 1., A);
    const lca::WignerAtRest shells(nucleus->mean_field(), A, nucleus->getZ(), nu, k, r, nu_reference), oscillator(lca::MeanField(), A, nucleus->getZ(), nu_reference, k, r, nu_reference);

    const auto columns = [&](const IsoMatrixElement& mf, const std::array<IsoMatrixElement, lca::WignerDensity::TERMS>& terms, const IsoMatrixElement& n) {
        Columns c;
        c[0] = mf / n * (1. / (A - 1)); // a one-body operator is calculated as a two-body operator
        for (size_t i = 0; i < terms.size(); i++) c[i + 1] = terms[i] / n;
        return c;
    };
    // The integrals over p and r. They are multiplied with the change of the mean field only, so this rule is much better than needed
    const lca::Nodes rule = lca::gauss_legendre(120, 0., options::Grid::R_LIMIT);
    const auto integrals = [&](const lca::ProjectedLinks& links, double nu, const IsoMatrixElement& n) {
        const lca::OneBodyDensity density(links, s, nu, rule.x, selected, 1., lca::Space::Coordinate);
        Columns sum;
        for (size_t i = 0; i < rule.x.size(); i++) {
            const Columns c = columns(density.mean_field(i), density.terms(i), n);
            for (size_t j = 0; j < c.size(); j++) sum[j] += c[j] * (rule.w[i] * rule.x[i] * rule.x[i]);
        }
        return sum;
    };
    const Columns w = integrals(links(), nu, norm);
    const Columns w_reference = integrals(links_reference, nu_reference, norm_reference);
    const bool whole = !selected.any() && !selection.any();
    const IsoMatrixElement nucleons = nucleus->mean_field().sum_over_pairs(A, nucleus->getZ(), [](const lca::MeanField::Expansion&, int) { return 1.; }) / norm * (1. / (A - 1));

    // One value per species for the channels pp, nn, np_p, np_n
    const auto species = [](double p, double n) { return IsoMatrixElement(p, n, p, n); };
    const lca::Species p = lca::Species::Proton, n = lca::Species::Neutron;
    D result(k, r);
    for (size_t i = 0; i < k.size(); i++)
        for (size_t j = 0; j < r.size(); j++) {
            const Columns a = columns(own.mean_field(i, j), own.terms(i, j), norm), b = columns(changed.mean_field(i, j), changed.terms(i, j), norm_reference), c = columns(rest.mean_field(i, j), rest.terms(i, j), norm_reference);
            const IsoMatrixElement I = species(shells.at_rest(p, i, j), shells.at_rest(n, i, j)), change = species(shells.at_rest(p, i, j) - shells.bounded(p, i, j), shells.at_rest(n, i, j) - shells.bounded(n, i, j)),
                                   change_reference = species(oscillator.at_rest(p, i, j) - oscillator.bounded(p, i, j), oscillator.at_rest(n, i, j) - oscillator.bounded(n, i, j));
            const auto corrected = [&](size_t column) { return a[column] + w[column] * change + c[column] + (b[column] + w_reference[column] * change_reference) * -1.; };
            const IsoMatrixElement mf = whole ? nucleons * I : corrected(0);
            std::array<IsoMatrixElement, 6> parts;
            IsoMatrixElement corr;
            for (size_t term = 0; term < parts.size(); term++) {
                parts[term] = corrected(term + 1);
                corr += parts[term];
            }
            // the files have the mean field without the norm of the correlated state
            result.store(i * r.size() + j, mf * norm, corr, mf + corr, parts, 1.);
        }
    return result;
}

lca::ObDistribution wigner_iso_ob3::compute_multipoles(const std::vector<double>& k, const std::vector<double>& r, int nA, int lA, int nB, int lB) {
    if (settings.cm) throw lca::Error("compute_multipoles() has the motion of the centre of mass");
    check_selection(nA, lA, nB, lB);
    // The multipole q is the order of the Bessel function with r, the same on both sides, so the distribution is a sum of independent terms in it
    const int width = slice_width > 0 ? slice_width : automatic_slice(links().links().size());
    const double factor = 32. / M_PI / M_PI;
    return sum_slices(k, r, nA, lA, nB, lB, qmax, width, factor, false); // the files have the mean field without the norm of the correlated state
}

lca::ObDistribution wigner_iso_ob3::compute_on_grid(int nA, int lA, int nB, int lB) {
    return compute(grid.k(), grid.r(nucleus->getA()), nA, lA, nB, lB);
}
