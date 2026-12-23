#include "density_iso_ob3.h"

#include "one_body_density.h"
#include "projected_links.h"

#include <cmath>

density_iso_ob3::density_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s)
    : distribution_iso_ob(nucleus, norm, s) {
}

lca::ObDistribution density_iso_ob3::compute(const std::vector<double>& k, int nA, int lA, int nB, int lB) {
    check_selection(nA, lA, nB, lB);
    lca::ObDistribution result(k);
    options::Settings s;
    s.central = central_type;
    s.corr = options::Correlations(bcentral, tensor, spinisospin);
    lca::StateSelection selected; // the links() have the one of select()
    selected.nA = nA;
    selected.lA = lA;
    selected.nB = nB;
    selected.lB = lB;
    const lca::OneBodyDensity density(links(), s, nu, k, selected);
    for (size_t i = 0; i < k.size(); i++) {
        // factor 1/(A-1) because a one-body operator is calculated as a two-body operator; norm: denominator matrix element
        const IsoMatrixElement mf = density.mean_field(i) / norm * (1. / (A - 1));
        std::array<IsoMatrixElement, 6> parts = density.terms(i);
        IsoMatrixElement corr;
        for (IsoMatrixElement& part : parts) {
            part = part / norm;
            corr += part;
        }
        result.store(i, mf, corr, mf + corr, parts, 1.);
    }
    return result;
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
