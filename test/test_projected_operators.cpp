// Unit test: the sums over the projected links (operator_virtual_iso_ob::sum_me_coefs / sum_me_corr of the norm, rms and kinetic energy
// operators, one matrix element per pair of states without projections) equal the direct sums over all linked pair states
// (sum_me_*_direct), per isospin channel, for closed and open shells, N = Z and N != Z, for all correlations, single ones and a
// selection of the relative quantum numbers. The np_p and np_n channels contain the T = 0 <-> 1 terms (R.r, P.p).
#include "check.h"
#include "isomatrixelement.h"
#include "kinenergy_iso_ob.h"
#include "norm_iso_ob.h"
#include "nucleus_iso.h"
#include "projected_links.h"
#include "rms_iso_ob.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

namespace {
double worst = 0.;

/// compares one operator; Params is its selection struct {nA, lA, nB, lB}
template <class Operator, class Params>
void compare(const std::string& what, NucleusIso& nuc, const options::Settings& s, Params p) {
    Operator op(&nuc, IsoMatrixElement(1., 1., 1., 1.), s);
    const IsoMatrixElement res[2] = {op.sum_me_coefs(&p), op.sum_me_corr(&p)}, ref[2] = {op.sum_me_coefs_direct(&p), op.sum_me_corr_direct(&p)};
    for (int part = 0; part < 2; part++) {
        double scale = 0.;
        for (int ch = 0; ch < 4; ch++) scale = std::max(scale, std::fabs(ref[part].getValue(ch)));
        for (int ch = 0; ch < 4; ch++) {
            const double dev = std::fabs(res[part].getValue(ch) - ref[part].getValue(ch));
            if (scale > 0.) worst = std::max(worst, dev / scale);
            CHECK_NEAR(res[part].getValue(ch), ref[part].getValue(ch), 1e-11 * scale + 1e-15);
            if (dev > 1e-11 * scale + 1e-15) std::cout << "[test] in " << what << (part ? " correlated" : " mean field") << " channel " << ch << std::endl;
        }
    }
}

void all_operators(const std::string& what, NucleusIso& nuc, const options::Settings& s, int nA = -1, int lA = -1, int nB = -1, int lB = -1) {
    compare<norm_iso_ob>(what + " norm", nuc, s, norm_iso_ob::norm_ob_params{nA, lA, nB, lB});
    compare<rms_iso_ob>(what + " rms", nuc, s, rms_iso_ob::rms_ob_params{nA, lA, nB, lB});
    compare<kinenergy_iso_ob>(what + " kinetic energy", nuc, s, kinenergy_iso_ob::kin_ob_params{nA, lA, nB, lB});
}
} // namespace

int main() {
    // the dependence on J of a scalar product of two vectors: <T1.T1> is proportional to J(J+1) - j(j+1) - L(L+1) for j = j', L = L'
    for (int j = 1; j <= 3; j++) {
        for (int L = 1; L <= 3; L++) {
            const lca::VectorCoupling v(j, L, j, L);
            CHECK(!v.vanishes());
            const auto cosine = [&](int J) { return double(J * (J + 1) - j * (j + 1) - L * (L + 1)); };
            for (int J = std::abs(j - L); J <= j + L; J++) CHECK_NEAR(v.ratio(J) * cosine(j + L), v.ratio(j + L) * cosine(J), 1e-12 * std::fabs(cosine(j + L)) * 10);
        }
    }
    CHECK(lca::VectorCoupling(0, 1, 0, 2).vanishes());
    CHECK(lca::VectorCoupling(1, 1, 3, 2).vanishes());

    const int nuclei[][2] = {{2, 1}, {4, 2}, {9, 4}, {12, 6}, {18, 8}, {27, 13}};
    for (const auto& nz : nuclei) {
        const std::string name = "A=" + std::to_string(nz[0]);
        NucleusIso nuc(DATA_MOSH_DIR, "/tmp", nz[0], nz[1]);
        options::Settings s;
        all_operators(name, nuc, s);
        if (nz[0] != 9 && nz[0] != 18) continue;
        s.central = options::Central::VMC;
        all_operators(name + " vmc", nuc, s);
        for (int c = 0; c < 3; c++) {
            s.corr = options::Correlations(c == 0, c == 1, c == 2);
            all_operators(name + " correlation " + std::to_string(c), nuc, s);
        }
        s.corr = options::Correlations(true, true, true);
        all_operators(name + " n=0 l=1 bra", nuc, s, 0, 1, -1, -1);
        all_operators(name + " l=0 -> l=1", nuc, s, -1, 0, -1, 1);
        all_operators(name + " l=1 -> n=1", nuc, s, -1, 1, 1, -1);
    }
    std::cout << "[test] largest deviation projected - direct, relative to the largest channel: " << worst << std::endl;
    return test_report();
}
