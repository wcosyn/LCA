// Unit tests: link strengths between pair coefficients.
//  1. arithmetic/bookkeeping of the small value classes (Isolinkstrength, IsoMatrixElement,
//     Paircoef::add, IsoPaircoef::add{pp,nn,np}),
//  2. Nucleus::paircoefs (diagonal value + links) against an independent recomputation from the
//     Pair/Newcoef lists,
//  3. NucleusIso::isopaircoefs (pp/nn/np resolved, MT summed out) against the same recomputation
//     from NucleusPP/NN/NP.
// Links are stored once per (unordered) pair of coefficients, so comparisons use unordered keys.
#include "check.h"
#include "nucleuspp.h"
#include "nucleusnn.h"
#include "nucleusnp.h"
#include "nucleusall.h"
#include "nucleus_iso.h"
#include "isolinkstrength.h"
#include "isomatrixelement.h"
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <iostream>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

typedef std::pair<std::string, std::string> LinkKey;

static LinkKey unordered(const std::string& a, const std::string& b) { return a < b ? LinkKey(a, b) : LinkKey(b, a); }

// mt < -1: leave MT out of the key (isospin-projected coefficients have no MT)
template <class C> static std::string key(const C& c, int mt) {
    std::ostringstream s;
    s << c.getn() << ' ' << c.getl() << ' ' << c.getS() << ' ' << c.getj() << ' ' << c.getmj() << ' '
      << c.getN() << ' ' << c.getL() << ' ' << c.getML() << ' ' << c.getT();
    if (mt >= -1) s << ' ' << mt;
    return s.str();
}

struct Expected {
    std::map<std::string, double> diag;
    std::map<LinkKey, double> link;
};

// independent recomputation of "link strengths" from the pair lists (same definition as
// Nucleus::makepaircoefs: diag += c^2 f, link(i<j) += c_i c_j f)
static Expected recompute(Nucleus& nuc, bool withMT) {
    Expected e;
    for (int p = 0; p < nuc.get_number_of_pairs(); p++) {
        Pair* pair = nuc.getPair(p);
        const double f = pair->getfnorm();
        const int nc = pair->get_number_of_coeff();
        for (int i = 0; i < nc; i++) {
            const Newcoef& ci = pair->getCoeff(i);
            const std::string ki = key(ci, withMT ? ci.getMT() : -9);
            e.diag[ki] += ci.getCoef() * ci.getCoef() * f;
            for (int j = i + 1; j < nc; j++) {
                const Newcoef& cj = pair->getCoeff(j);
                e.link[unordered(ki, key(cj, withMT ? cj.getMT() : -9))] += ci.getCoef() * cj.getCoef() * f;
            }
        }
    }
    return e;
}

static const double LINKTOL = 5e-5; // links with |strength| < 1e-5 are dropped on the fly in add()

static void test_value_classes() {
    Isolinkstrength a(1., 2., 3.), b(.5, .25, .125);
    Isolinkstrength s = a + b, m = a * 2.;
    CHECK_NEAR(s.get_pplink(), 1.5, 1e-15); CHECK_NEAR(s.get_nnlink(), 2.25, 1e-15); CHECK_NEAR(s.get_nplink(), 3.125, 1e-15);
    CHECK_NEAR(m.get_pplink(), 2., 1e-15); CHECK_NEAR(m.get_nnlink(), 4., 1e-15); CHECK_NEAR(m.get_nplink(), 6., 1e-15);
    a += b;
    CHECK_NEAR(a.get_pplink(), 1.5, 1e-15); CHECK_NEAR(a.get_nplink(), 3.125, 1e-15);
    Isolinkstrength z;
    CHECK(z.get_pplink() == 0. && z.get_nnlink() == 0. && z.get_nplink() == 0.);

    IsoMatrixElement x(1., 2., 3., 4.), y(.5, .5, .5, .5);
    CHECK_NEAR((x + y).pp_res, 1.5, 1e-15); CHECK_NEAR((x * 2.).np_n_res, 8., 1e-15); CHECK_NEAR((x / 2.).nn_res, 1., 1e-15);
    CHECK_NEAR((x * y).np_p_res, 1.5, 1e-15); CHECK_NEAR((x / y).pp_res, 2., 1e-15);
    x += y;
    CHECK_NEAR(x.nn_res, 2.5, 1e-15);
    IsoMatrixElement v(1., 2., 3., 4.);
    const double expect[7] = {1., 2., 3., 4., 1. + 3., 2. + 4., 10.};
    for (int i = 0; i < 7; i++) CHECK_NEAR(v.getValue(i), expect[i], 1e-15);
    CHECK_NEAR(v.norm(), 10., 1e-15);
    // norm(A,Z): (pp Z(Z-1) + nn N(N-1) + (np_p+np_n) N Z) / (A(A-1)); A=4, Z=2, N=2
    CHECK_NEAR(v.norm(4, 2), (1. * 2 + 2. * 2 + 7. * 4) / 12., 1e-15);
    CHECK_NEAR(v.norm_p(4, 2), (1. * 2 + 3. * 4) / 12., 1e-15);
    CHECK_NEAR(v.norm_n(4, 2), (2. * 2 + 4. * 4) / 12., 1e-15);
    CHECK_NEAR(v.norm_p(4, 2) + v.norm_n(4, 2), v.norm(4, 2), 1e-15);
    // Z=1: no pp pairs, the Z(Z-1) term must vanish even if pp_res is nonzero
    CHECK_NEAR(IsoMatrixElement(5., 0., 0., 0.).norm(3, 1), 0., 1e-15);

    // Paircoef::add: accumulates, and removes a link that cancels below 1e-5
    Paircoef p1(0, 0, 0, 0, 0, 0, 0, 0, 1, 1), p2(0, 0, 1, 1, 1, 0, 0, 0, 1, 1);
    p1.add(&p2, 0.3);
    p1.add(&p2, 0.2);
    CHECK(p1.get_number_of_links() == 1);
    CHECK_NEAR(p1.getLinksmap().at(&p2), 0.5, 1e-15);
    p1.add(&p2, -0.5);
    CHECK(p1.get_number_of_links() == 0);
    p1.add(0.25); p1.add(0.5);
    CHECK_NEAR(p1.get_value(), 0.75, 1e-15);

    // IsoPaircoef: pp/nn/np parts are kept separately
    IsoPaircoef q1(0, 0, 0, 0, 0, 0, 0, 0, 1), q2(0, 0, 1, 1, 1, 0, 0, 0, 1);
    q1.addpp(&q2, 0.1); q1.addnn(&q2, 0.2); q1.addnp(&q2, 0.4); q1.addpp(&q2, 0.1);
    CHECK(q1.get_number_of_links() == 1);
    const Isolinkstrength& l = q1.getLinksmap().at(&q2);
    CHECK_NEAR(l.get_pplink(), 0.2, 1e-15); CHECK_NEAR(l.get_nnlink(), 0.2, 1e-15); CHECK_NEAR(l.get_nplink(), 0.4, 1e-15);
    q1.addpp(0.3); q1.addnn(0.2); q1.addnp(0.1);
    CHECK_NEAR(q1.get_ppvalue(), 0.3, 1e-15); CHECK_NEAR(q1.get_nnvalue(), 0.2, 1e-15); CHECK_NEAR(q1.get_npvalue(), 0.1, 1e-15);
}

// non-iso: Nucleus::paircoefs vs independent recomputation
static void check_paircoefs(Nucleus& nuc, const std::string& label) {
    Expected e = recompute(nuc, true);
    nuc.get_number_of_paircoefs();
    std::map<const Paircoef*, std::string> keyof;
    for (auto& kv : nuc.getPaircoefs()) keyof[&kv.second] = key(kv.second, kv.second.getMT());

    CHECK(nuc.getPaircoefs().size() == e.diag.size());
    std::map<LinkKey, double> got;
    std::set<std::string> seen;
    for (auto& kv : nuc.getPaircoefs()) {
        const std::string k = key(kv.second, kv.second.getMT());
        CHECK(seen.insert(k).second); // keys unique
        CHECK(e.diag.count(k) == 1);
        if (e.diag.count(k)) CHECK_NEAR(kv.second.get_value(), e.diag[k], 1e-9);
        for (auto& lk : kv.second.getLinksmap()) got[unordered(k, keyof.at(lk.first))] += lk.second;
    }
    // every link equals the recomputed one; links missing on either side must be negligible
    int nl = 0;
    for (auto& kv : e.link) {
        auto it = got.find(kv.first);
        CHECK_NEAR(it == got.end() ? 0. : it->second, kv.second, LINKTOL);
        if (it != got.end()) nl++;
    }
    for (auto& kv : got) CHECK(e.link.count(kv.first) == 1 || std::fabs(kv.second) < LINKTOL);
    std::cout << "[test] " << label << ": " << e.diag.size() << " paircoefs, " << nl << " links compared" << std::endl;
}

// iso: NucleusIso vs recomputation from the pp / nn / np nuclei (T kept, MT summed out)
static void check_iso(int A, int Z) {
    const std::string in = DATA_MOSH_DIR, out = "/tmp";
    const int N = A - Z;
    NucleusPP pp(in, out, A, Z);
    NucleusNN nn(in, out, A, Z);
    NucleusNP np(in, out, A, Z);
    NucleusIso iso(in, out, A, Z);
    Expected e[3] = {recompute(pp, false), recompute(nn, false), recompute(np, false)};

    // total diagonal strength = number of pairs of each type
    double d[3] = {0, 0, 0};
    std::map<const IsoPaircoef*, std::string> keyof;
    for (auto& kv : iso.getIsoPaircoefs()) {
        keyof[&kv.second] = key(kv.second, -9);
        d[0] += kv.second.get_ppvalue(); d[1] += kv.second.get_nnvalue(); d[2] += kv.second.get_npvalue();
    }
    CHECK_NEAR(d[0], Z * (Z - 1) / 2., 1e-4);
    CHECK_NEAR(d[1], N * (N - 1) / 2., 1e-4);
    CHECK_NEAR(d[2], double(N) * Z, 1e-4);
    CHECK(iso.get_number_of_iso_paircoefs() == (int)iso.getIsoPaircoefs().size());

    std::set<std::string> allkeys;
    for (int t = 0; t < 3; t++) for (auto& kv : e[t].diag) allkeys.insert(kv.first);
    CHECK(allkeys.size() == iso.getIsoPaircoefs().size());

    std::map<LinkKey, double> got[3];
    for (auto& kv : iso.getIsoPaircoefs()) {
        const std::string k = key(kv.second, -9);
        const double v[3] = {kv.second.get_ppvalue(), kv.second.get_nnvalue(), kv.second.get_npvalue()};
        for (int t = 0; t < 3; t++) {
            auto it = e[t].diag.find(k);
            CHECK_NEAR(v[t], it == e[t].diag.end() ? 0. : it->second, 1e-9);
        }
        for (auto& lk : kv.second.getLinksmap()) {
            const LinkKey uk = unordered(k, keyof.at(lk.first));
            got[0][uk] += lk.second.get_pplink(); got[1][uk] += lk.second.get_nnlink(); got[2][uk] += lk.second.get_nplink();
        }
    }
    int nl = 0;
    for (int t = 0; t < 3; t++) {
        for (auto& kv : e[t].link) {
            auto it = got[t].find(kv.first);
            CHECK_NEAR(it == got[t].end() ? 0. : it->second, kv.second, LINKTOL);
            nl++;
        }
        for (auto& kv : got[t]) CHECK(e[t].link.count(kv.first) == 1 || std::fabs(kv.second) < LINKTOL);
    }
    std::cout << "[test] iso A=" << A << " Z=" << Z << ": " << allkeys.size() << " isopaircoefs, " << nl << " links compared" << std::endl;
}

int main() {
    test_value_classes();
    const std::string in = DATA_MOSH_DIR, out = "/tmp";
    const int cases[][2] = {{2, 1}, {3, 1}, {3, 2}, {4, 2}, {6, 3}, {9, 4}, {12, 6}, {13, 6}};
    for (auto& c : cases) {
        const int A = c[0], Z = c[1];
        Nucleusall all(in, out, A, Z);
        check_paircoefs(all, "paircoef A=" + std::to_string(A) + " Z=" + std::to_string(Z));
        check_iso(A, Z);
    }
    return test_report();
}
