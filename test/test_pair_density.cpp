// Test of the two-nucleon momentum distribution n2(k, P, theta) (lca::PairDensity, multipoles in the angle between k and P):
//  - K = 0 is the distribution of lca::PairSumDensity (sum over the pairs for every point), for every pair type,
//  - the sum of all multipoles is the density at a point: sum over the pair states with projections of |amplitude|^2 at given directions of k and P,
//    with spherical harmonics and Clebsch-Gordan coefficients, no recoupling; open and closed shells, single correlations,
//  - mean field of 16O and 40Ca: closed form (manual, section "Two-body momentum distributions of closed-shell nuclei"), per pair type,
//  - without correlations 4He does not depend on the angle; multipoles above largest_multipole() vanish and that one does not.
//  - the same for np pairs with k = (k_n - k_p)/2 and all K: the amplitude of a neutron at k_n and a proton at k_p, T = 0 and 1 coherently.
// The correlated part is compared with a calculation from Cartesian orbitals in test_tbmd_threebody.
#include "check.h"
#include "pair_sum_density.h"
#include "lca_error.h"
#include "nucleus_iso.h"
#include "nucleusall.h"
#include "nucleusnn.h"
#include "nucleusnp.h"
#include "nucleuspp.h"
#include "pair_density.h"
#include "projected_links.h"
#include "tensor_me.h"
#include "wavefunctionp.h"
#include <gsl/gsl_sf_legendre.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

using lca::PairDensity;

static const std::vector<double> ks = {0., 0.3, 0.8, 1.7, 3.1}, Ps = {0., 0.4, 1.1, 2.};
static std::string cache;

static std::unique_ptr<Nucleus> pair_nucleus(int type, int A, int Z) {
    if (type == PairDensity::PP) return std::make_unique<NucleusPP>(DATA_MOSH_DIR, cache, A, Z);
    if (type == PairDensity::NN) return std::make_unique<NucleusNN>(DATA_MOSH_DIR, cache, A, Z);
    if (type == PairDensity::NP) return std::make_unique<NucleusNP>(DATA_MOSH_DIR, cache, A, Z);
    return std::make_unique<Nucleusall>(DATA_MOSH_DIR, cache, A, Z);
}

/// Y_lm in the xz plane (real)
static double harmonic(int l, int m, double costheta) {
    if (std::abs(m) > l) return 0.;
    return (m < 0 && m % 2 ? -1. : 1.) * gsl_sf_legendre_sphPlm(l, std::abs(m), costheta);
}

/// Pairs per k^2 dk P^2 dP dcos(theta) from the pair states: k along a direction at the angle `tilt` to the z axis, P in the same plane at tilt + theta.
/// ordered (np pairs): k = (k_n - k_p)/2 instead of the sum over both orders
static double pointwise(Nucleus& nucleus, const options::Settings& s, bool correlated, double k, double P, double theta, double tilt, bool ordered = false) {
    const WavefunctionP wf(s.central, s.nu(nucleus.getA()));
    const double p = std::sqrt(2.) * k, Q = P / std::sqrt(2.);
    // angles in 0..pi and the side of the z axis: Y_lm gets (-1)^m on the other side
    const auto direction = [](int l, int m, double angle) { return (angle > M_PI && m % 2 ? -1. : 1.) * harmonic(l, m, std::cos(angle)); };
    double density = 0.;
    for (int i = 0; i < nucleus.get_number_of_pairs(); i++) {
        Pair* pair = nucleus.getPair(i);
        std::map<std::array<int, 3>, std::complex<double>> amplitude; // S, MS, T
        for (int c = 0; c < pair->get_number_of_coeff(); c++) {
            const Newcoef& a = pair->getCoeff(c);
            const int l = a.getl(), S = a.getS(), j = a.getj(), T = a.getT(), L = a.getL();
            const double cm = wf.bare.get(a.getN(), L, L, Q) * direction(L, a.getML(), tilt + theta) * a.getCoef();
            for (int lp = l < 2 ? l : l - 2; lp <= l + 2; lp += 2) {
                double relative = 0., tensor = 0.;
                if (lp == l) {
                    relative = wf.bare.get(a.getn(), l, l, p);
                    if (correlated && s.corr.central) relative += wf.central.get(a.getn(), l, l, p);
                    if (correlated && s.corr.spinisospin) relative += (4 * S - 3) * (4 * T - 3) * wf.spinisospin.get(a.getn(), l, l, p);
                }
                if (correlated && s.corr.tensor && lca::tensor_me(lp, l, S, j, T, tensor)) relative += tensor * wf.tensor.get(a.getn(), l, lp, p);
                if (relative == 0.) continue;
                static const std::complex<double> phase[4] = {1., {0., -1.}, -1., {0., 1.}}; // (-i)^(lp + L)
                for (int MS = -S; MS <= S; MS++) {
                    const int ml = a.getmj() - MS;
                    amplitude[{{S, MS, T}}] += phase[(lp + L) % 4] * relative * cm * lca::clebsch(lp, ml, S, MS, j, a.getmj()) * direction(lp, ml, tilt);
                }
            }
        }
        if (!ordered) {
            for (const auto& entry : amplitude) density += pair->getfnorm() * std::norm(entry.second);
            continue;
        }
        for (int S = 0; S < 2; S++)
            for (int MS = -S; MS <= S; MS++) // <1/2 n 1/2 p|T 0> = 1/sqrt(2) for T = 1, -1/sqrt(2) for T = 0; the two orders of the nucleons give the factor 2
                density += pair->getfnorm() * std::norm(amplitude[{{S, MS, 1}}] - amplitude[{{S, MS, 0}}]);
    }
    return 4. * M_PI * 2. * M_PI * density;
}

static void check(const std::string& name, int A, int Z, const options::Settings& s, bool per_type) {
    NucleusIso iso(DATA_MOSH_DIR, cache, A, Z);
    const int largest = PairDensity::largest_multipole(iso, s.corr.tensor);
    const PairDensity density(iso, s, ks, Ps, largest + 2);
    for (int type = 0; type < (per_type ? 4 : 1); type++) {
        const std::unique_ptr<Nucleus> nucleus = pair_nucleus(type, A, Z);
        lca::PairSumDensity td(nucleus.get(), s, 1.);
        double worst0 = 0., worst = 0., anisotropy = 0., maximum[2] = {0., 0.}, last = 0., beyond = 0.;
        const auto ALL_PARTS = {PairDensity::MF, PairDensity::TWO_BODY};
        for (const PairDensity::Part part : ALL_PARTS)
            for (size_t iP = 0; iP < Ps.size(); iP++)
                for (size_t ik = 0; ik < ks.size(); ik++) maximum[part] = std::max(maximum[part], std::fabs(density.get(PairDensity::Type(type), part, 0, iP, ik)));
        for (size_t iP = 0; iP < Ps.size(); iP++)
            for (size_t ik = 0; ik < ks.size(); ik++) {
                const lca::PairSumParams params = {ks[ik] * std::sqrt(2.), Ps[iP] / std::sqrt(2.)};
                const double reference[2] = {td.sum_me(params), td.sum_me_corr(params)};
                for (const PairDensity::Part part : ALL_PARTS) {
                    worst0 = std::max(worst0, std::fabs(density.get(PairDensity::Type(type), part, 0, iP, ik) - reference[part]) / maximum[part]);
                    last = std::max(last, std::fabs(density.get(PairDensity::Type(type), part, largest, iP, ik)) / maximum[part]);
                    beyond = std::max(beyond, std::fabs(density.get(PairDensity::Type(type), part, largest + 2, iP, ik)) / maximum[part]);
                }
                for (double theta : {0.4, 1.3, 2.2}) {
                    const double tilt = 0.7; // the result does not depend on it
                    const double mf = pointwise(*nucleus, s, false, ks[ik], Ps[iP], theta, tilt), full = pointwise(*nucleus, s, true, ks[ik], Ps[iP], theta, tilt);
                    const double value[2] = {density.at_angle(PairDensity::Type(type), PairDensity::MF, std::cos(theta), iP, ik), density.at_angle(PairDensity::Type(type), PairDensity::TWO_BODY, std::cos(theta), iP, ik)};
                    worst = std::max(worst, std::max(std::fabs(value[0] - mf) / maximum[0], std::fabs(value[1] - (full - mf)) / maximum[1]));
                    for (int part = 0; part < 2; part++) anisotropy = std::max(anisotropy, std::fabs(value[part] - 0.5 * density.get(PairDensity::Type(type), PairDensity::Part(part), 0, iP, ik)) / maximum[part]);
                }
            }
        std::cout << "[test] " << name << " " << PairDensity::names()[type] << ": largest K " << largest << " (" << last << "), K = 0 against lca::PairSumDensity " << worst0 << ", density at a point " << worst << ", dependence on the angle " << anisotropy << std::endl;
        CHECK(maximum[0] > 0. && maximum[1] > 0.);
        CHECK(worst0 < 1e-7);
        CHECK(worst < 1e-7);
        CHECK(beyond == 0.);
        if (type == 0) CHECK(last > 1e-6);
        CHECK((anisotropy > 1e-3) == (type != PairDensity::PP)); // the pp pairs of 7Li are 0s0s and 0s0p: either l = 0 or L = 0
    }
}

/// np pairs with all K, k = (k_n - k_p)/2
static void check_odd(const std::string& name, int A, int Z, const options::Settings& s) {
    NucleusIso iso(DATA_MOSH_DIR, cache, A, Z);
    const int largest = PairDensity::largest_multipole(iso, s.corr.tensor, true);
    const PairDensity density(iso, s, ks, Ps, largest + 1, lca::StateSelection(), true), even(iso, s, ks, Ps, (largest + 1) / 2 * 2);
    const std::unique_ptr<Nucleus> nucleus = pair_nucleus(PairDensity::NP, A, Z);
    double maximum[2] = {0., 0.}, worst = 0., worst_even = 0., odd = 0., others = 0., beyond = 0.;
    for (size_t iP = 0; iP < Ps.size(); iP++)
        for (size_t ik = 0; ik < ks.size(); ik++)
            for (const PairDensity::Part part : {PairDensity::MF, PairDensity::TWO_BODY}) maximum[part] = std::max(maximum[part], std::fabs(density.get(PairDensity::NP, part, 0, iP, ik)));
    for (size_t iP = 0; iP < Ps.size(); iP++)
        for (size_t ik = 0; ik < ks.size(); ik++) {
            for (double theta : {0.4, 1.3, 2.2, M_PI - 0.4}) {
                const double mf = pointwise(*nucleus, s, false, ks[ik], Ps[iP], theta, 0.7, true), full = pointwise(*nucleus, s, true, ks[ik], Ps[iP], theta, 0.7, true);
                worst = std::max(worst, std::fabs(density.at_angle(PairDensity::NP, PairDensity::MF, std::cos(theta), iP, ik) - mf) / maximum[0]);
                worst = std::max(worst, std::fabs(density.at_angle(PairDensity::NP, PairDensity::TWO_BODY, std::cos(theta), iP, ik) - (full - mf)) / maximum[1]);
            }
            for (const PairDensity::Part part : {PairDensity::MF, PairDensity::TWO_BODY}) {
                beyond = std::max(beyond, std::fabs(density.get(PairDensity::NP, part, largest + 1, iP, ik)));
                for (int K = 0; K <= largest; K++) {
                    if (K % 2 == 0) worst_even = std::max(worst_even, std::fabs(density.get(PairDensity::NP, part, K, iP, ik) - even.get(PairDensity::NP, part, K, iP, ik)) / maximum[part]);
                    else {
                        odd = std::max(odd, std::fabs(density.get(PairDensity::NP, part, K, iP, ik)) / maximum[part]);
                        others = std::max(others, std::max(std::fabs(density.get(PairDensity::PP, part, K, iP, ik)), std::fabs(density.get(PairDensity::NN, part, K, iP, ik))));
                    }
                }
            }
        }
    std::cout << "[test] " << name << " np with odd K: largest K " << largest << ", density at a point " << worst << ", even K " << worst_even << ", size of the odd K " << odd << std::endl;
    CHECK(worst < 1e-7);
    CHECK(worst_even < 1e-14);
    CHECK(others == 0. && beyond == 0.);
    if (2 * Z == A) CHECK(odd < 1e-12); // protons and neutrons in the same shells
    else CHECK(odd > 1e-3);
}

/// Mean field at an angle: pp, nn: 2 rho rho - |rho|^2, np: 4 rho rho, with rho of the filled l shells
static void closed_form(int A) {
    NucleusIso iso(DATA_MOSH_DIR, cache, A, A / 2);
    const options::Settings s;
    const double nu = s.nu(A);
    const PairDensity density(iso, s, ks, Ps, PairDensity::largest_multipole(iso, false));
    double maximum = 0., worst = 0.;
    for (size_t iP = 0; iP < Ps.size(); iP++)
        for (size_t ik = 0; ik < ks.size(); ik++)
            for (double x : {-0.9, 0., 0.3, 1.}) {
                const double y = 2. * ks[ik] * ks[ik] / nu, Y = Ps[iP] * Ps[iP] / 2. / nu, y1 = 0.5 * (y + Y) + std::sqrt(y * Y) * x, y2 = y + Y - y1, c = 0.5 * (Y - y);
                const auto F = [&](double q1, double q2, double dot) { return A == 16 ? 1. + 2. * dot : 2.5 + 2. * dot - (q1 + q2) + 2. * dot * dot; };
                const double factor = 0.5 * 16. / (M_PI * nu * nu * nu) * std::exp(-y - Y), direct = F(y1, y1, y1) * F(y2, y2, y2), exchange = F(y1, y2, c) * F(y1, y2, c);
                const double expected[4] = {8. * direct - 2. * exchange, 2. * direct - exchange, 2. * direct - exchange, 4. * direct};
                for (int type = 0; type < 4; type++) {
                    maximum = std::max(maximum, factor * expected[type]);
                    worst = std::max(worst, std::fabs(density.at_angle(PairDensity::Type(type), PairDensity::MF, x, iP, ik) - factor * expected[type]));
                }
            }
    std::cout << "[test] A = " << A << ": mean field at an angle against the closed form " << worst / maximum << " of the maximum" << std::endl;
    CHECK(worst < 1e-7 * maximum);
}

int main() {
    char tmpl[] = "/tmp/test_pair_density_XXXXXX";
    cache = mkdtemp(tmpl);
    options::Settings all, central, tensor, vmc;
    central.corr = {true, false, false};
    tensor.corr = {false, true, false};
    vmc.central = options::Central::VMC;
    vmc.a = 40.;
    vmc.b = 10.;
    check("7Li", 7, 3, all, true);
    check("7Li central", 7, 3, central, false);
    check("7Li tensor", 7, 3, tensor, false);
    check("9Be VMC", 9, 4, vmc, false);
    check_odd("7Li", 7, 3, all);
    check_odd("9Be VMC", 9, 4, vmc);
    check_odd("12C", 12, 6, all);
    closed_form(16);
    closed_form(40);
    { // 4He: no angle in the mean field; the tensor correlation gives l = 2 but L = 0
        NucleusIso iso(DATA_MOSH_DIR, cache, 4, 2);
        CHECK(PairDensity::largest_multipole(iso, true) == 0);
        bool threw = false;
        try { PairDensity(iso, all, ks, Ps, 3); } catch (const lca::Error&) { threw = true; }
        CHECK(threw);
    }
    return test_report();
}
