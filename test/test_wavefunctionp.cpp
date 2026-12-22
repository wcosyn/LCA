// Test of the momentum-space wave function maps (WavefunctionP / MapWavefunctionP, TODO #43, #45):
//  - a map used before setA throws lca::Error (the members used to be uninitialised),
//  - the grid contains the point p = 10 fm^-1, so the interpolation in the last cell does not run towards 0,
//  - setA with another nucleus and setpstep with another step discard the cached grids (stale values used to be returned),
//  - concurrent first use of many (n, l, k, p) from several threads gives the serial values (the lookups and the growth
//    of the nested containers are synchronised).
#include "check.h"
#include "correlation_functions.h"
#include "lca_error.h"
#include "wavefunctionp.h"
#include <cmath>
#include <omp.h>
#include <vector>

int main() {
    // 1. before setA
    {
        MapWavefunctionP fresh(lca::no_correlation);
        bool threw = false;
        try { fresh.get(0, 0, 0, 0.5); } catch (const lca::Error&) { threw = true; }
        CHECK(threw);
        threw = false;
        try { fresh.setA(0, 45., 25.); } catch (const lca::Error&) { threw = true; }
        CHECK(threw);
        threw = false;
        try { fresh.setpstep(-1.); } catch (const lca::Error&) { threw = true; }
        CHECK(threw);
    }

    // 2. the last grid cell (p in [9.95, 10]) interpolates between two real grid points
    WavefunctionP::mapwfcentralp_Hard.setA(4, 45., 25.);
    WavefunctionP::mapwfcentralp_Hard.setpstep(0.05);
    int tested = 0;
    for (int l = 0; l <= 1; l++)
        for (double p : {9.96, 9.98, 9.995}) {
            const double ref = WavefunctionP::wf_central_Hard_p3(0, l, l, p); // closed form, no grid
            const double map = WavefunctionP::wf_central_Hard_p(0, l, l, p);
            CHECK(std::fabs(ref) > 1e-4); // the tail is not negligible for the correlated wave function: the test is not vacuous
            CHECK_NEAR(map, ref, 0.02 * std::fabs(ref));
            tested++;
        }
    CHECK(tested == 6);

    // 3. a different nucleus: the cached grid of A = 4 must not be reused
    WavefunctionP::mapwfp.setA(4, 45., 25.);
    WavefunctionP::mapwfp.setpstep(0.05);
    const double nu4 = WavefunctionP::mapwfp.getNu();
    const double w4 = WavefunctionP::wf_p(0, 0, 0, 2.0); // fills the cache
    CHECK_NEAR(w4, WavefunctionP::wf_p3(0, 0, 0, 2.0), 1e-3 * std::fabs(w4));
    WavefunctionP::mapwfp.setA(16, 45., 25.);
    const double nu16 = WavefunctionP::mapwfp.getNu();
    CHECK(nu16 < 0.8 * nu4);
    const double w16 = WavefunctionP::wf_p(0, 0, 0, 2.0);
    CHECK(std::fabs(w16 - w4) > 0.05 * std::fabs(w4)); // different nu, different value
    CHECK_NEAR(w16, WavefunctionP::wf_p3(0, 0, 0, 2.0), 1e-3 * std::fabs(w16));
    // the same nucleus again keeps the cache (same result, nothing recomputed differently)
    WavefunctionP::mapwfp.setA(16, 45., 25.);
    CHECK(WavefunctionP::wf_p(0, 0, 0, 2.0) == w16);

    // 4. a different step: the grid is rebuilt (before: the new step was ignored)
    (void)WavefunctionP::wf_p(1, 1, 1, 1.23); // object (1,1) with the step 0.05 is now cached
    CHECK(WavefunctionP::mapwfp.setpstep(0.05) == 0); // unchanged
    CHECK(WavefunctionP::mapwfp.setpstep(0.1) == 1);
    CHECK(WavefunctionP::mapwfp.getpstep() == 0.1);
    for (double p : {0.35, 1.23, 2.9})
        CHECK_NEAR(WavefunctionP::wf_p(1, 1, 1, p), WavefunctionP::wf_p3(1, 1, 1, p), 0.02 * std::fabs(WavefunctionP::wf_p3(1, 1, 1, p)) + 1e-6);
    WavefunctionP::mapwfp.setpstep(0.05);

    // 5. concurrent first use: serial reference from the closed form, then a fresh map hit by 8 threads
    WavefunctionP::mapwftensorp.setA(12, 45., 25.);
    WavefunctionP::mapwftensorp.setpstep(0.05);
    struct Q { int n, l, k; double p; };
    std::vector<Q> qs;
    for (int n = 0; n <= 3; n++)
        for (int l = 0; l <= 3; l++)
            for (int k = std::max(0, l - 2); k <= l + 2; k++)
                for (double p : {0.1, 0.55, 1.37, 2.2, 4.1, 7.3}) qs.push_back({n, l, k, p});
    std::vector<double> par(qs.size(), 0.);
    omp_set_num_threads(8);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < (int)qs.size(); i++) par[i] = WavefunctionP::wf_tensor_p(qs[i].n, qs[i].l, qs[i].k, qs[i].p);
    for (size_t i = 0; i < qs.size(); i++) {
        const double ref = WavefunctionP::wf_tensor_p3(qs[i].n, qs[i].l, qs[i].k, qs[i].p);
        CHECK_NEAR(par[i], ref, 0.02 * std::fabs(ref) + 1e-6);
    }
    return test_report();
}
