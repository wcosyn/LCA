#include "wigner_iso_ob3.h"

#include "projected_links.h"

#include <algorithm>
#include <cmath>

wigner_iso_ob3::wigner_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s)
    : distribution_iso_ob(nucleus, norm, s) {
}

int wigner_iso_ob3::automatic_slice(size_t links) {
    // Every slice computes the chi integrals again, which dominates for light nuclei; the strengths of one multipole grow with the number of links
    return 1 + (int)(12000 / std::max<size_t>(links, 1));
}

lca::ObDistribution wigner_iso_ob3::compute(const std::vector<double>& k, const std::vector<double>& r, int nA, int lA, int nB, int lB) {
    check_selection(nA, lA, nB, lB);
    // The multipole q is the order of the Bessel function with r, the same on both sides, so the distribution is a sum of independent terms in it
    const int width = slice_width > 0 ? slice_width : automatic_slice(links().links().size());
    const double factor = 32. / M_PI / M_PI;
    return sum_slices(k, r, nA, lA, nB, lB, qmax, width, factor, false); // the files have the mean field without the norm of the correlated state
}

lca::ObDistribution wigner_iso_ob3::compute_on_grid(int nA, int lA, int nB, int lB) {
    return compute(grid.k(), grid.r(nucleus->getA()), nA, lA, nB, lB);
}
