// Unit test: the projected link strengths computed from the shell pairs (lca::ProjectedLinks(shell_pairs(A, Z))).
//  - they equal those summed from the pair states with projections and their links (light nuclei, where that setup drops no coefficients),
//  - exact values without any cutoff: mean-field norm of every isospin channel and the mean-field p and n radii (closed form), up to 208Pb,
//  - the split by shell pair: the strengths of the single shell pairs give the number of nucleon pairs in these shells (with the occupation
//    weights of an open shell), and norm, radius and kinetic energy of the parts add up to those of the nucleus.
#include "driver_steps.h"
#include "check.h"
#include "isomatrixelement.h"
#include "kinenergy_iso_ob.h"
#include "norm_iso_ob.h"
#include "nucleus_iso.h"
#include "projected_links.h"
#include "rms_iso_ob.h"
#include "shell.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <vector>

namespace {
typedef std::map<std::array<int, 15>, IsoMatrixElement> Strengths; // quantum numbers of a and b, J

Strengths table(const lca::ProjectedLinks& links) {
    Strengths m;
    for (const auto& link : links.links()) {
        const auto &a = links.states()[link.a], &b = links.states()[link.b];
        std::array<int, 7> x = {{a.n, a.l, a.S, a.j, a.T, a.N, a.L}}, y = {{b.n, b.l, b.S, b.j, b.T, b.N, b.L}};
        if (y < x) std::swap(x, y); // the strengths are symmetric, the order of the states differs between the two constructions
        for (size_t i = 0; i < link.s.size(); i++) {
            std::array<int, 15> key;
            std::copy(x.begin(), x.end(), key.begin());
            std::copy(y.begin(), y.end(), key.begin() + 7);
            key[14] = link.Jmin + (int)i;
            m[key] = link.s[i];
        }
    }
    return m;
}

void compare(int A, int Z) {
    NucleusIso nuc(DATA_MOSH_DIR, "/tmp", A, Z);
    const Strengths res = table(nuc.projected_links()), ref = table(lca::ProjectedLinks(nuc));
    Strengths all = res;
    all.insert(ref.begin(), ref.end());
    double largest = 0., worst = 0.;
    for (const auto& e : all) {
        const auto r = res.find(e.first), f = ref.find(e.first);
        for (int ch = 0; ch < 4; ch++) {
            const double x = r == res.end() ? 0. : r->second.getValue(ch), y = f == ref.end() ? 0. : f->second.getValue(ch);
            largest = std::max(largest, std::fabs(y));
            worst = std::max(worst, std::fabs(x - y));
        }
    }
    std::cout << "[test] A=" << A << " " << all.size() << " strengths, largest " << largest << ", largest difference " << worst << std::endl;
    CHECK(largest > 1.);
    CHECK_NEAR(worst, 0., 1e-12 * largest);
}

IsoMatrixElement weights(int A, int Z) {
    const int N = A - Z;
    const double d = double(A) * (A - 1);
    return IsoMatrixElement(Z * (Z - 1.) / d, N * (N - 1.) / d, double(N) * Z / d, double(N) * Z / d);
}

/// closed-form <r^2> of the lowest `nucleons` oscillator states of one species
double ho_r2(int nucleons, double nu) {
    double sum = 0.;
    int left = nucleons;
    for (const Shell& s : Shell::shells) {
        const int n = std::min(left, s.getTwo_j() + 1);
        sum += n * (2 * s.getN() + s.getL() + 1.5);
        left -= n;
    }
    return sum / nucleons / nu;
}

void exact(int A, int Z) {
    const int N = A - Z;
    NucleusIso nuc(DATA_MOSH_DIR, "/tmp", A, Z);
    const options::Settings s;
    const IsoMatrixElement w = weights(A, Z);
    lca::RelativeSelection np = {-1, -1, -1, -1};
    lca::RelativeSelection rp = {-1, -1, -1, -1};
    const IsoMatrixElement norm = norm_iso_ob(&nuc, w, s).sum_me_coefs(np), r2 = rms_iso_ob(&nuc, w, s).sum_me_coefs(rp) * w;
    for (int ch = 0; ch < 4; ch++) CHECK_NEAR(norm.getValue(ch), 1., 1e-12);
    CHECK_NEAR(std::sqrt(r2.getValue(4) * A / Z), std::sqrt(ho_r2(Z, s.nu(A))), 1e-12);
    CHECK_NEAR(std::sqrt(r2.getValue(5) * A / N), std::sqrt(ho_r2(N, s.nu(A))), 1e-12);
}

/// d, 3H, 3He: a species with one nucleon has no pp (nn) pairs, this channel must not contribute; all nucleons are in the 0s shell
void few_nucleons(int A, int Z) {
    NucleusIso nuc(DATA_MOSH_DIR, "/tmp", A, Z);
    const options::Settings s;
    const driver::Norms norms = driver::compute_norms(nuc, s);
    const driver::Radii radii = driver::compute_radii(nuc, s, norms);
    const auto kinetic = driver::compute_kinenergy(nuc, s, norms);
    const double r = std::sqrt(1.5 / s.nu(A)), T = 1.5 * s.nu(A) * 20.7498;
    for (const driver::Radii::Species* x : {&radii.all, &radii.p, &radii.n}) {
        CHECK_NEAR(x->ipm, r, 1e-12);
        CHECK(x->lca < r && x->lca > 0.9 * r); // the correlations of 0s pairs make the nucleus smaller, 4He: 4%
    }
    for (int i = 4; i < 7; i++) CHECK_NEAR(kinetic[i].ipm, T, 1e-10); // all_p, all_n, all
    if (Z == 1) CHECK(kinetic[0].ipm == 0. && kinetic[0].lca == 0.);
    if (A - Z == 1) CHECK(kinetic[1].ipm == 0. && kinetic[1].lca == 0.);
}

/// norm, r^2, kinetic energy: mean field and correlated, not normalised
std::vector<IsoMatrixElement> observables(NucleusIso& nuc) {
    const options::Settings s;
    const IsoMatrixElement one(1., 1., 1., 1.);
    norm_iso_ob no(&nuc, one, s);
    rms_iso_ob rms(&nuc, one, s);
    kinenergy_iso_ob kin(&nuc, one, s);
    lca::RelativeSelection np = {-1, -1, -1, -1};
    lca::RelativeSelection rp = {-1, -1, -1, -1};
    lca::RelativeSelection kp = {-1, -1, -1, -1};
    return {no.sum_me_coefs(np), no.sum_me_corr(np), rms.sum_me_coefs(rp), rms.sum_me_corr(rp), kin.sum_me_coefs(kp), kin.sum_me_corr(kp)};
}

void split(int A, int Z) {
    const int N = A - Z;
    NucleusIso nuc(DATA_MOSH_DIR, "/tmp", A, Z);
    const std::vector<IsoMatrixElement> whole = observables(nuc);
    std::vector<IsoMatrixElement> sum(whole.size());
    const std::vector<lca::ShellPair> shell_pairs = lca::shell_pairs(A, Z);
    for (const lca::ShellPair& p : shell_pairs) {
        nuc.set_projected_links(std::make_shared<const lca::ProjectedLinks>(std::vector<lca::ShellPair>(1, p), DATA_MOSH_DIR));
        const std::vector<IsoMatrixElement> part = observables(nuc);
        // number of pairs in these shells, with whole[0] ~ Z(Z-1)/2, N(N-1)/2, NZ pairs
        // (like nucleons in the same shell: q(q-1) states, the weight contains the 1/2)
        const double q1 = Shell::shells[p.i1].getTwo_j() + 1., q2 = Shell::shells[p.i2].getTwo_j() + 1.;
        const double q = q1 * (p.i1 == p.i2 ? q2 - 1. : q2);
        CHECK_NEAR(part[0].pp_res / whole[0].pp_res, p.pp * q / (0.5 * Z * (Z - 1)), 1e-12);
        CHECK_NEAR(part[0].nn_res / whole[0].nn_res, p.nn * q / (0.5 * N * (N - 1)), 1e-12);
        CHECK_NEAR(part[0].np_p_res / whole[0].np_p_res, p.np * q1 * q2 / (N * Z), 1e-12);
        for (size_t i = 0; i < sum.size(); i++) sum[i] += part[i];
    }
    for (size_t i = 0; i < sum.size(); i++)
        for (int ch = 0; ch < 4; ch++) CHECK_NEAR(sum[i].getValue(ch), whole[i].getValue(ch), 1e-12 * std::fabs(whole[i].getValue(ch)) + 1e-12);
    std::cout << "[test] A=" << A << " " << shell_pairs.size() << " shell pairs add up" << std::endl;
}
} // namespace

int main() {
    few_nucleons(2, 1);
    few_nucleons(3, 1);
    few_nucleons(3, 2);
    const int light[][2] = {{4, 2}, {9, 4}, {12, 6}, {18, 8}, {27, 13}};
    for (const auto& nz : light) compare(nz[0], nz[1]);
    const int all[][2] = {{4, 2}, {9, 4}, {18, 8}, {40, 20}, {48, 20}, {56, 26}, {108, 47}, {184, 74}, {208, 82}};
    for (const auto& nz : all) exact(nz[0], nz[1]);
    split(18, 8);
    split(27, 13);
    return test_report();
}
