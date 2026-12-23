// Test of the momentum-space wave functions (MapWavefunctionP):
//  - lca::Error for a wrong nu, for a Bessel order out of range and for a function without closed form,
//  - the values are exact at any momentum: compared with a numerical Hankel transform for every correlation function (they used to be
//    interpolated linearly on a grid of 0.05 fm^-1),
//  - the table of stored values is keyed on everything the value depends on (another nucleus, another function, colliding places),
//  - concurrent use from several threads gives the serial values.
#include "check.h"
#include "correlation_functions.h"
#include "lca_error.h"
#include "wavefunctionp.h"
#include <gsl/gsl_sf_bessel.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <omp.h>
#include <vector>

static double some_function(double r) { return r; }

/// sqrt(2/pi) int dr r^2 f(r) R_nl(r) j_k(p r), Simpson rule
static double numerical(double (*f)(double), double nu, int n, int l, int k, double p) {
    const int steps = 6000;
    const double h = 20. / steps;
    double sum = 0.;
    for (int i = 1; i < steps; i++) {
        const double r = i * h;
        sum += (i % 2 ? 4. : 2.) * r * r * f(r) * lca::uncorrelatedradialwf(n, l, r, nu) * gsl_sf_bessel_jl(k, p * r);
    }
    return sum * h / 3. * std::sqrt(2. / M_PI);
}

template <class F>
static bool throws(F f) {
    try { f(); } catch (const lca::Error&) { return true; }
    return false;
}

int main() {
    const double nu = options::Settings().nu(12), nu4 = options::Settings().nu(4);
    CHECK(throws([] { MapWavefunctionP other(lca::no_correlation, 0.); }));
    CHECK(throws([] { MapWavefunctionP other(some_function, 0.4); }));
    CHECK(throws([&] { MapWavefunctionP(lca::no_correlation, nu).get(0, 0, 3, 0.5); }));

    const WavefunctionP hard(options::Central::HardCore, nu), vmc(options::Central::VMC, nu);
    struct Case { const MapWavefunctionP* map; double (*f)(double); };
    const std::vector<Case> cases = {{&hard.bare, lca::no_correlation}, {&hard.central, lca::min_central_fit_Hard}, {&vmc.central, lca::min_central_fit_VMC}, {&hard.tensor, lca::tensor_fit}, {&hard.spinisospin, lca::spinisospin_fit}};
    for (const Case& c : cases) {
        double maximum = 0., worst = 0.;
        for (int n = 0; n <= 2; n++)
            for (int l = 0; l <= 3; l++)
                for (int k = std::max(0, l - 2); k <= l + 2; k++) {
                    if (c.f == lca::no_correlation && k != l) continue;
                    for (double p : {0., 0.01, 0.975, 2.333, 4.4, 6.93, 20.7, 28.28}) { // not on a grid; largest: sqrt(2) times the limit of the grids
                        const double ref = numerical(c.f, c.map->getNu(), n, l, k, p);
                        maximum = std::max(maximum, std::fabs(ref));
                        worst = std::max(worst, std::fabs(c.map->get(n, l, k, p) - ref));
                    }
                }
        std::cout << "[test] worst deviation " << worst << ", maximum " << maximum << std::endl;
        CHECK(maximum > 0.005);
        CHECK(worst < 1e-8 * maximum);
    }

    // another nucleus: a stored value of A = 12 must not be returned
    const WavefunctionP other(options::Central::HardCore, nu4);
    const double w12 = hard.bare.get(0, 0, 0, 2.), w4 = other.bare.get(0, 0, 0, 2.);
    CHECK(std::fabs(w12 - w4) > 0.05 * std::fabs(w4));
    CHECK(w4 == other.bare.calculate(0, 0, 0, 2.));
    CHECK(hard.bare.get(0, 0, 0, 2.) == w12);
    // and the two central correlation functions must not be mixed up
    const double h = hard.central.get(0, 0, 0, 1.), v = vmc.central.get(0, 0, 0, 1.);
    CHECK(h == hard.central.calculate(0, 0, 0, 1.) && v == vmc.central.calculate(0, 0, 0, 1.) && std::fabs(h - v) > 1e-3 * std::fabs(h));

    // more keys than places in the table, several threads, every value asked twice
    struct Q { int n, l, k; double p; };
    std::vector<Q> qs;
    for (int i = 0; i < 100; i++)
        for (int n = 0; n <= 2; n++)
            for (int l = 0; l <= 3; l++)
                for (int k = std::max(0, l - 2); k <= l + 2; k++) qs.push_back({n, l, k, 0.05 * i});
    std::vector<double> tensor(2 * qs.size()), central(2 * qs.size());
    CHECK(2 * qs.size() > 8192);
    #pragma omp parallel for schedule(dynamic, 16) num_threads(8)
    for (int i = 0; i < (int)tensor.size(); i++) {
        const Q& q = qs[i % qs.size()];
        tensor[i] = hard.tensor.get(q.n, q.l, q.k, q.p);
        central[i] = hard.central.get(q.n, q.l, q.k, q.p);
    }
    int wrong = 0;
    for (size_t i = 0; i < tensor.size(); i++) {
        const Q& q = qs[i % qs.size()];
        wrong += tensor[i] != hard.tensor.calculate(q.n, q.l, q.k, q.p);
        wrong += central[i] != hard.central.calculate(q.n, q.l, q.k, q.p);
    }
    CHECK(wrong == 0);
    return test_report();
}
