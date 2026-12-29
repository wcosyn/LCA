// Test of the radial integrals of the three-body part of lca::TripletRelativeDensity (lca::TripletRelativeIntegral):
//  - fixed rule (integration::com_fixed, chi at its nodes) against an adaptive integration with chi calculated at every point it asks for,
//    for quantum numbers up to the sd shell and every pair of correlation functions,
//  - get() before prepare() is an error, strengths of equal keys add up, parallel and serial add() agree.
#include "check.h"
#include "correlation_functions.h"
#include "triplet_relative_integral.h"
#include "lca_error.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>

struct Q { int nA, lA, NA, LA, nB, lB, NB, LB, l, la, k; };

int main() {
    // l + LB and la + LA even or both odd, as in the sums over the multipoles
    const std::vector<Q> qs = {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}, {0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 0}, {0, 2, 0, 0, 0, 0, 1, 0, 2, 2, 2},
                               {1, 0, 0, 2, 0, 1, 1, 1, 3, 1, 1}, {0, 3, 1, 2, 1, 2, 0, 3, 5, 3, 4}, {1, 1, 2, 0, 0, 4, 0, 1, 8, 9, 6}};
    double (*const f[4])(double) = {lca::no_correlation, lca::min_central_fit_Hard, lca::tensor_fit, lca::spinisospin_fit};
    for (int A : {4, 16, 40}) {
        const double nu = 938. * (45. * std::pow(A, -1. / 3.) - 25. * std::pow(A, -2. / 3.)) / 197.327 / 197.327;
        std::vector<std::array<double, 2>> values(qs.size() * 5 * 16);
        #pragma omp parallel for schedule(dynamic, 1) collapse(2)
        for (int ik = 0; ik < 5; ik++)
            for (int iq = 0; iq < (int)qs.size(); iq++) {
                const double k = std::vector<double>{0., 0.7, 2.1, 4.9, 10.}[ik];
                const Q& q = qs[iq];
                lca::TripletRelativeIntegral integral(nu);
                integral.add(q.nA, q.lA, q.NA, q.LA, q.nB, q.lB, q.NB, q.LB, q.l, q.la, q.k, 1.);
                integral.prepare();
                for (int a = 0; a < 4; a++)
                    for (int b = 0; b < 4; b++) {
                        density_ob_integrand_cf cA(A, 2 * k, f[a], nu), cB(A, 2 * k, f[b], nu);
                        values[((ik * qs.size() + iq) * 4 + a) * 4 + b] = {integral.get(cA, cB), integral.get_adaptive(cA, cB)};
                    }
            }
        // relative to the largest integral of the same functions
        double worst = 0.;
        for (int ab = 0; ab < 16; ab++) {
            double maximum = 0., deviation = 0.;
            for (size_t i = ab; i < values.size(); i += 16) {
                maximum = std::max(maximum, std::fabs(values[i][1]));
                deviation = std::max(deviation, std::fabs(values[i][0] - values[i][1]));
            }
            CHECK(maximum > 0.);
            worst = std::max(worst, deviation / maximum);
        }
        std::cout << "[test] A = " << A << ": fixed rule against adaptive integration, worst deviation " << worst << " of the maximum" << std::endl;
        CHECK(worst < 1e-7);
    }
    { // a rule that is too coarse is seen by this comparison
        const integration::FixedGL standard = integration::com_fixed;
        integration::com_fixed = {9., 3., 4};
        density_ob_integrand_cf cA(16, 1.4, f[1], 0.4), cB(16, 1.4, f[0], 0.4);
        integration::com_fixed = standard;
        lca::TripletRelativeIntegral integral(0.4);
        integral.add(0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 0, 1.);
        integral.prepare();
        const double exact = integral.get_adaptive(cA, cB);
        CHECK(std::fabs(integral.get(cA, cB) - exact) > 1e-6 * std::fabs(exact));
    }

    const double nu = 0.4;
    density_ob_integrand_cf c0(12, 1.4, f[0], nu), ct(12, 1.4, f[2], nu);
    lca::TripletRelativeIntegral serial(nu), parallel(nu);
    const int repeat = 400;
    double expected = 0.;
    for (const Q& q : qs) {
        lca::TripletRelativeIntegral one(nu);
        one.add(q.nA, q.lA, q.NA, q.LA, q.nB, q.lB, q.NB, q.LB, q.l, q.la, q.k, 1.);
        one.prepare();
        expected += repeat * one.get(c0, ct);
    }
    for (int i = 0; i < repeat * (int)qs.size(); i++) { const Q& q = qs[i % qs.size()]; serial.add(q.nA, q.lA, q.NA, q.LA, q.nB, q.lB, q.NB, q.LB, q.l, q.la, q.k, 1.); }
    #pragma omp parallel for num_threads(8)
    for (int i = 0; i < repeat * (int)qs.size(); i++) { const Q& q = qs[i % qs.size()]; parallel.add(q.nA, q.lA, q.NA, q.LA, q.nB, q.lB, q.NB, q.LB, q.l, q.la, q.k, 1.); }
    bool threw = false;
    try { serial.get(c0, ct); } catch (const lca::Error&) { threw = true; }
    CHECK(threw);
    serial.prepare();
    parallel.prepare();
    CHECK(std::fabs(expected) > 1e-3);
    CHECK_NEAR(serial.get(c0, ct), expected, 1e-10 * std::fabs(expected));
    CHECK_NEAR(parallel.get(c0, ct), expected, 1e-10 * std::fabs(expected));
    return test_report();
}
