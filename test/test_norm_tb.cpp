// Unit test of the two-body norm operator lca::TwoBodyNorm with two exact relations, for every combination of the correlation operators:
//  - the two-body correlated part equals the correlated norm of the one-body operator (norm_iso_ob) divided by A-1;
//  - the three-body part is 2(A-2) times the two-body part (the correlated pair is one of the three pairs of a triplet).
// The tensor/spin-isospin interference is also checked on its own: it vanishes for relative s waves, so 4He cannot see an error in it, the
// open p shell nuclei can (lca::TwoBodyNorm used to add one ordering of this term and to subtract the other, which cancelled it).
#include "check.h"
#include "driver.h"
#include "norm_iso_ob.h"
#include "two_body_norm.h"
#include "nucleus_iso.h"
#include "nucleusall.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace {
/// Correlated norms of one combination of correlation operators
struct Norms {
    double ob;    ///< norm_iso_ob, all channels, / (A-1)
    double coefs; ///< lca::TwoBodyNorm, sum over the pair coefficients
    double pairs; ///< lca::TwoBodyNorm, sum over the pairs
    double three; ///< lca::TwoBodyNorm, three-body part, sum over the triplet coefficients (0 if not asked for)
    double three_triplets; ///< same, sum over the triplets
};

Norms norms(Nucleusall& nucleus, NucleusIso& iso, int A, bool central, bool tensor, bool spinisospin, bool threebody, options::Settings s) {
    s.corr = {central, tensor, spinisospin};
    lca::TwoBodyNorm tb(&nucleus, s);
    lca::TwoBodyNormParams p = {-1, -1, -1, -1, -1, -1};
    norm_iso_ob ob(&iso, IsoMatrixElement(1., 1., 1., 1.), s);
    lca::RelativeSelection q = {-1, -1, -1, -1};
    const IsoMatrixElement c = ob.sum_me_corr(q);
    return {(c.getValue(0) + c.getValue(1) + c.getValue(2) + c.getValue(3)) / (A - 1.), tb.sum_me_corr_coefs(p), tb.sum_me_corr(p), threebody ? tb.sum_me_3b_corr_coefs(p) : 0., threebody ? tb.sum_me_3b_corr(p) : 0.};
}

/// first_three: three-body part for the sets >= this one (bits: 1 central, 2 tensor, 4 spin-isospin; 8 = never, it is slow);
/// interference_visible: the tensor/spin-isospin term must not vanish
void check(int A, int Z, const std::string& cache, int first_three, bool interference_visible, const options::Settings& s = options::Settings()) {
    Nucleusall nucleus(DATA_MOSH_DIR, cache, A, Z);
    NucleusIso iso(DATA_MOSH_DIR, cache, A, Z);
    Norms n[8];
    for (int set = 1; set < 8; set++) {
        const bool threebody = set >= first_three;
        n[set] = norms(nucleus, iso, A, set & 1, set & 2, set & 4, threebody, s);
        if (threebody) { // the norm by which the distributions are divided
            options::Settings with = s;
            with.corr = {bool(set & 1), bool(set & 2), bool(set & 4)};
            CHECK_NEAR(driver::pair_norm({A, Z, ""}, with), 1. + n[set].coefs + n[set].three, 1e-8);
        }
        std::printf("A=%d central %d tensor %d spin-isospin %d: norm_iso_ob/(A-1) %.10f lca::TwoBodyNorm %.10f", A, set & 1, (set >> 1) & 1, (set >> 2) & 1, n[set].ob, n[set].coefs);
        if (threebody) std::printf(" three-body/(2(A-2)) %.10f", n[set].three / (2. * (A - 2)));
        std::printf("\n");
        CHECK(std::fabs(n[set].ob) > 1e-3); // negative for the VMC central correlation alone, which only suppresses the wave function
        CHECK_NEAR(n[set].coefs, n[set].ob, 1e-10);
        CHECK_NEAR(n[set].pairs, n[set].ob, 1e-10);
        if (threebody) {
            CHECK_NEAR(n[set].three / (2. * (A - 2)), n[set].ob, 1e-9);
            CHECK_NEAR(n[set].three_triplets / (2. * (A - 2)), n[set].ob, 1e-9);
        }
    }
    const double ob = n[6].ob - n[2].ob - n[4].ob, tb = n[6].coefs - n[2].coefs - n[4].coefs;
    std::printf("A=%d tensor/spin-isospin interference: norm_iso_ob/(A-1) %.4e lca::TwoBodyNorm %.4e\n", A, ob, tb);
    CHECK_NEAR(tb, ob, 1e-12);
    CHECK((std::fabs(ob) > 1e-7) == interference_visible);
}
}

int main() {
    char tmpl[] = "/tmp/test_norm_tb_XXXXXX";
    const std::string cache = mkdtemp(tmpl);
    check(4, 2, cache, 1, false);
    check(6, 3, cache, 6, true);
    options::Settings vmc;
    vmc.central = options::Central::VMC;
    vmc.a = 40.;
    vmc.b = 10.;
    check(4, 2, cache, 1, false, vmc);
    check(6, 3, cache, 8, true, vmc);
    check(7, 3, cache, 8, true);
    check(9, 4, cache, 8, true);
    check(18, 8, cache, 8, true);
    return test_report();
}
