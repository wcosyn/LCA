#include "density_iso_ob3.h"

#include "projected_links.h"

#include <cmath>

density_iso_ob3::density_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s)
    : distribution_iso_ob(nucleus, norm, s) {
}

lca::ObDistribution density_iso_ob3::compute(const std::vector<double>& k, int nA, int lA, int nB, int lB) {
    // The order k of the Bessel function with the one-body momentum (l1 in the master formula) is the same on both sides, so the distribution is a
    // sum of independent terms in it. No chi integral is needed in two slices.
    const int largest = lca::largest_order(nucleus->projected_links(), qmax);
    const double factor = 2. / M_PI * sqrt(8); // 4\sqrt{2}/\pi in the master formula (eq:ob_master in the manual)
    return sum_slices(k, {}, nA, lA, nB, lB, largest, slice_width, factor, true);
}

lca::ObDistribution density_iso_ob3::compute_on_grid(int nA, int lA, int nB, int lB) {
    return compute(grid.k(), nA, lA, nB, lB);
}
