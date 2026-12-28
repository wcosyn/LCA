#include "wigner_iso_ob3.h"

#include "lca_error.h"
#include "projected_links.h"
#include "wigner_density.h"

#include <algorithm>
#include <cmath>

wigner_iso_ob3::wigner_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s)
    : distribution_iso_ob(nucleus, norm, s), cm(s.cm) {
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
    const lca::WignerDensity density(links(), s, nu, k, r, selected, 1., cm ? A : 0);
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

lca::ObDistribution wigner_iso_ob3::compute_multipoles(const std::vector<double>& k, const std::vector<double>& r, int nA, int lA, int nB, int lB) {
    if (cm) throw lca::Error("compute_multipoles() has the motion of the centre of mass");
    check_selection(nA, lA, nB, lB);
    // The multipole q is the order of the Bessel function with r, the same on both sides, so the distribution is a sum of independent terms in it
    const int width = slice_width > 0 ? slice_width : automatic_slice(links().links().size());
    const double factor = 32. / M_PI / M_PI;
    return sum_slices(k, r, nA, lA, nB, lB, qmax, width, factor, false); // the files have the mean field without the norm of the correlated state
}

lca::ObDistribution wigner_iso_ob3::compute_on_grid(int nA, int lA, int nB, int lB) {
    return compute(grid.k(), grid.r(nucleus->getA()), nA, lA, nB, lB);
}
