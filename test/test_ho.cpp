// Unit test: harmonic-oscillator helpers of correlation_functions.h.
//  - hiGamma / binomial against GSL,
//  - generalised Laguerre coefficients against gsl_sf_laguerre_n,
//  - radial HO wave functions: orthonormality (nu = 1), shape for nu != 1,
//  - the closed-form momentum-space expansion used by the integrands against a numerical Hankel transform,
//  - properties of the fitted correlation functions.
//
// (lca::ho_norm(nu,n,l) used to carry nu^(l/2+3) instead of nu^(l/2+3/4), so that uncorrelatedradialwf and
// WavefunctionP::wf_p were normalised to nu^(9/2); fixed together with the tbmd_rel migration, pinned here for nu != 1.)
#include "check.h"
#include <algorithm>
#include "lca_error.h"
#include "sphbessel.h"
#include "speedy.h"
#include <omp.h>
#include <gsl/gsl_sf_bessel.h>
#include "correlation_functions.h"
#include "wavefunctionp.h"
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_gamma.h>
#include <gsl/gsl_sf_laguerre.h>
#include <cmath>

struct Params {
    int n, l, n2;
    double nu, k;
};

static double integrate(double (*f)(double, void*), Params& p, double upper) {
    gsl_integration_workspace* w = gsl_integration_workspace_alloc(2000);
    gsl_function F;
    F.function = f;
    F.params = &p;
    double res, err;
    gsl_integration_qag(&F, 0, upper, 1e-12, 1e-12, 2000, 6, w, &res, &err);
    gsl_integration_workspace_free(w);
    return res;
}

// r^2 R_{n,l}(r;nu)^2
static double norm_integrand(double r, void* q) {
    const Params* p = static_cast<Params*>(q);
    const double w = lca::uncorrelatedradialwf(p->n, p->l, r, p->nu);
    return r * r * w * w;
}

// p^2 wf_p(n,l,l,p)^2 for the nu of WavefunctionP::mapwfp
static double wfp_integrand(double pp, void* q) {
    const Params* p = static_cast<Params*>(q);
    const double w = WavefunctionP::wf_p(p->n, p->l, p->l, pp);
    return pp * pp * w * w;
}

// r^2 R_{n,l}(r) R_{n2,l}(r) at nu = 1
static double overlap_integrand(double r, void* q) {
    const Params* p = static_cast<Params*>(q);
    return r * r * lca::uncorrelatedradialwf(p->n, p->l, r, 1.) * lca::uncorrelatedradialwf(p->n2, p->l, r, 1.);
}

// properly normalised radial wf for arbitrary nu, built from the nu = 1 function by scaling:
// R(r; nu) = nu^(3/4) R(sqrt(nu) r; 1)
static double scaled_wf(int n, int l, double r, double nu) {
    return std::pow(nu, 0.75) * lca::uncorrelatedradialwf(n, l, std::sqrt(nu) * r, 1.);
}

// r^2 j_l(k r) R(r; nu)
static double hankel_integrand(double r, void* q) {
    const Params* p = static_cast<Params*>(q);
    return r * r * gsl_sf_bessel_jl(p->l, p->k * r) * scaled_wf(p->n, p->l, r, p->nu);
}

// r^2 j_k(p r) R_{n,l}(r; nu) f(r) with f the central correlation fit minus one (the integrand behind thesis Eq. C.3)
struct CentralParams { int n, l, k; double nu, p; bool hard; };
static double central_integrand(double r, void* q) {
    const CentralParams* c = static_cast<CentralParams*>(q);
    const double f = c->hard ? lca::min_central_fit_Hard(r) : lca::min_central_fit_VMC(r);
    return r * r * gsl_sf_bessel_jl(c->k, c->p * r) * lca::uncorrelatedradialwf(c->n, c->l, r, c->nu) * f;
}

// Maarten's expression for the power expansion of the momentum-space wave function (D.37 form);
// returns coefficients of k^(l+2i) times 1/(sqrt(nu^(l+3/2))) etc., see manual "hoft".
static double ft_closed_form(int n, int l, double nu, double k) {
    double s = 0;
    for (int i = 0; i <= n; i++) s += lca::laguerre_coeff(n, l, i) * std::pow(nu, -i) * std::pow(k, l + 2 * i);
    return std::pow(-1., n) * lca::ho_norm(n, l) * s / std::sqrt(std::pow(nu, l + 1.5)) * std::exp(-k * k / 2. / nu);
}

// the form used originally ("codeMaarten"), summed over the same powers
static double ft_maarten(int n, int l, double nu, double k) {
    const double norm = lca::ho_norm(n, l), pownu = std::sqrt(std::pow(nu, l + 1.5));
    double s = 0;
    for (int i = 0; i <= n; i++) {
        const double anli = lca::laguerre_coeff(n, l, i), f = std::pow(2., i) * anli;
        for (int hfi = 0; hfi <= i; hfi++) {
            const double poch = (hfi == i) ? 1. : gsl_sf_poch(l + 1.5 + hfi, i - hfi);
            const double res = gsl_sf_choose(i, hfi) * poch * f * norm / std::pow(-2 * nu, hfi) / pownu;
            s += res * std::pow(k, l + 2 * hfi);
        }
    }
    return s * std::exp(-k * k / 2. / nu);
}

int main() {
    // lca::hiGamma(two_n) = Gamma(two_n/2)
    for (int two_n = 1; two_n <= 30; two_n++)
        CHECK_NEAR(lca::hiGamma(two_n) / gsl_sf_gamma(two_n / 2.), 1., 1e-12);
    for (int two_n : {0, -1, -2}) { // used to recurse without end
        bool thrown = false;
        try {
            lca::hiGamma(two_n);
        } catch (const lca::Error&) {
            thrown = true;
        }
        CHECK(thrown);
    }

    // lca::binomial: integer upper argument against GSL, half-integer against Gamma functions
    for (int n = 0; n <= 12; n++)
        for (int k = 0; k <= n; k++) CHECK_NEAR(lca::binomial(n, k) / gsl_sf_choose(n, k), 1., 1e-12);
    for (int n = 0; n <= 6; n++)
        for (int k = 0; k <= n; k++) {
            const double x = n + 0.5;
            const double exact = gsl_sf_gamma(x + 1) / (gsl_sf_gamma(k + 1.) * gsl_sf_gamma(x - k + 1));
            CHECK_NEAR(lca::binomial(x, k) / exact, 1., 1e-11);
        }

    // generalised Laguerre polynomial L_n^{l+1/2}(x) = sum_i lca::laguerre_coeff(n,l,i) x^i (dimensionless),
    // and the dimensionful version is the same with x -> nu x
    for (int n = 0; n <= 5; n++)
        for (int l = 0; l <= 4; l++)
            for (double x : {0.0, 0.3, 1.0, 2.7, 6.0}) {
                double s = 0, s_nu = 0;
                const double nu = 0.37;
                for (int i = 0; i <= n; i++) {
                    s += lca::laguerre_coeff(n, l, i) * std::pow(x, i);
                    s_nu += lca::laguerre_coeff(nu, n, l, i) * std::pow(x, i);
                }
                const double ref = gsl_sf_laguerre_n(n, l + 0.5, x);
                CHECK_NEAR(s, ref, 1e-10 * (1. + std::fabs(ref)));
                CHECK_NEAR(s_nu, gsl_sf_laguerre_n(n, l + 0.5, nu * x), 1e-10 * (1. + std::fabs(ref)));
            }

    // radial wf at nu = 1: orthonormal in n for each l
    for (int l = 0; l <= 3; l++)
        for (int n = 0; n <= 3; n++)
            for (int n2 = 0; n2 <= 3; n2++) {
                Params p = {n, l, n2, 1., 0.};
                CHECK_NEAR(integrate(overlap_integrand, p, 30.), n == n2 ? 1. : 0., 1e-9);
            }
    // the node structure: R_{n,l} has n nodes on (0, inf) (check the sign changes)
    for (int n = 0; n <= 3; n++) {
        int changes = 0;
        double prev = lca::uncorrelatedradialwf(n, 1, 1e-3, 1.);
        for (double r = 0.01; r < 8.; r += 0.01) {
            const double v = lca::uncorrelatedradialwf(n, 1, r, 1.);
            if (v * prev < 0) changes++;
            if (v != 0) prev = v;
        }
        CHECK(changes == n);
    }
    // nu != 1: uncorrelatedradialwf is the nu = 1 function scaled, hence normalised
    for (double nu : {0.4, 0.9, 1.8})
        for (int n = 0; n <= 2; n++)
            for (int l = 0; l <= 2; l++) {
                for (double r : {0.4, 1.1, 2.3})
                    CHECK_NEAR(lca::uncorrelatedradialwf(n, l, r, nu), scaled_wf(n, l, r, nu), 1e-12);
                Params p = {n, l, n, nu, 0.};
                CHECK_NEAR(integrate(norm_integrand, p, 40. / std::sqrt(nu)), 1., 1e-9);
            }
    // momentum-space wave functions of WavefunctionP (tabulated with step 0.05 and interpolated, hence 5e-3):
    // int p^2 wf_p^2 dp = 1
    WavefunctionP::mapwfp.setA(12, 45., 25.);
    WavefunctionP::mapwfp.setpstep(0.05);
    for (int n = 0; n <= 1; n++)
        for (int l = 0; l <= 2; l++) {
            Params p = {n, l, n, 0., 0.};
            CHECK_NEAR(integrate(wfp_integrand, p, 12.), 1., 5e-3);
        }

    // momentum space: sqrt(2/pi) int r^2 j_l(kr) R_{nl}(r;nu) dr = (-1)^n N_{nl} (sum_i a_{nli} k^{l+2i} / nu^i)
    //   / nu^{(l+3/2)/2} exp(-k^2/2nu)  (the closed form used in the integrands)
    for (double nu : {0.36, 1.0, 1.7})
        for (int n = 0; n <= 2; n++)
            for (int l = 0; l <= 3; l++)
                for (double k : {0.3, 1.2, 2.5}) {
                    Params p = {n, l, n, nu, k};
                    const double num = std::sqrt(2. / M_PI) * integrate(hankel_integrand, p, 40. / std::sqrt(nu));
                    CHECK_NEAR(num, ft_closed_form(n, l, nu, k), 1e-9);
                    // equivalence of the two analytic forms
                    CHECK_NEAR(ft_maarten(n, l, nu, k), ft_closed_form(n, l, nu, k), 1e-10 * (1. + std::fabs(ft_closed_form(n, l, nu, k))));
                }

    // correlation functions. f_central = 1 + min_central_fit (the "min_" function is f - 1).
    CHECK_NEAR(1. + lca::min_central_fit_Hard(0.), 0., 1e-12);            // hard core: f(0) = 0
    CHECK_NEAR(1. + lca::min_central_fit_VMC(0.), 1. - 0.73544129011098514, 1e-12);
    for (double r : {5., 7.}) {
        CHECK_NEAR(lca::min_central_fit_Hard(r), 0., 1e-10);
        CHECK_NEAR(lca::min_central_fit_VMC(r), 0., 1e-7);
        CHECK_NEAR(lca::tensor_fit(r), 0., 1e-10);
        CHECK_NEAR(lca::spinisospin_fit(r), 0., 1e-10);
    }
    CHECK_NEAR(lca::tensor_fit(0.), 0., 1e-15);
    CHECK_NEAR(lca::spinisospin_fit(0.), 0.010367640, 1e-12);
    // hard core: strongly suppressed below 0.4 fm, then rises towards 1
    CHECK(1. + lca::min_central_fit_Hard(0.2) < 0.15);
    CHECK(1. + lca::min_central_fit_Hard(1.0) > 0.7);
    // the fits are expansions with the tabulated coefficients: spot-check against get_*_pow
    for (int hard = 0; hard <= 1; hard++)
        for (double r : {0.3, 0.9, 1.7}) {
            const options::Central central = hard ? options::Central::HardCore : options::Central::VMC;
            double s = 0, pw = 1;
            for (int i = 0; i < 11; i++) { s += lca::get_central_pow(i, central) * pw; pw *= r; }
            const double fit = hard ? lca::min_central_fit_Hard(r) : lca::min_central_fit_VMC(r);
            CHECK_NEAR(fit, -s * std::exp(-lca::get_central_exp(central) * r * r), 1e-12);
        }
    for (double r : {0.3, 0.9, 1.7}) {
        double st = 0, ss = 0, pw = 1;
        for (int i = 0; i < 11; i++) { st += lca::get_tensor_pow(i) * pw; ss += lca::get_spinisospin_pow(i) * pw; pw *= r; }
        CHECK_NEAR(lca::tensor_fit(r), st * std::exp(-lca::get_tensor_exp() * r * r), 1e-12);
        CHECK_NEAR(lca::spinisospin_fit(r), ss * std::exp(-lca::get_spinisospin_exp() * r * r), 1e-12);
    }
    // regression pins (values of the current fits)
    CHECK_NEAR(lca::min_central_fit_Hard(0.5), -0.199634, 1e-6);
    CHECK_NEAR(lca::tensor_fit(1.0), -0.038155, 1e-6);

    // fast spherical Bessel functions vs GSL: error <= 1e-12 |j| + 1e-13 min(1, 1/x) (orders 0..12, x in 0..300) and the GSL fallback beyond
    {
        double worst_rel = 0, worst_env = 0;
        for (int l = 0; l <= 14; l++) {
            for (double x = 1e-5; x < 300.; x *= 1.002) {
                const double g = gsl_sf_bessel_jl(l, x), f = lca::sph_bessel_jl(l, x);
                const double env = std::min(1., 1. / x);
                worst_rel = std::max(worst_rel, std::fabs(f - g) / (std::fabs(g) + 1e-300) * (std::fabs(g) > 1e-6 * env ? 1. : 0.));
                worst_env = std::max(worst_env, std::fabs(f - g) / env);
            }
        }
        std::cout << "[test] sph_bessel_jl vs GSL: worst relative " << worst_rel << ", worst envelope-relative " << worst_env << std::endl;
        CHECK(worst_rel < 1e-9);
        CHECK(worst_env < 1e-12);
        CHECK_NEAR(lca::sph_bessel_jl(0, 0.), 1., 1e-15);
        CHECK_NEAR(lca::sph_bessel_jl(3, 0.), 0., 1e-15);
    }
    {
        // speedy: the bessel grid is built lazily on the first get_bessel(), also when several threads ask at the same time
        double worst = 0.;
        #pragma omp parallel for num_threads(8) reduction(max:worst)
        for (int i = 0; i < 400; i++) {
            const int l = i % 12;
            const double r = 0.05 + 0.37 * (i % 97);
            worst = std::max(worst, std::fabs(speedy::speedies.get_bessel(l, r) - gsl_sf_bessel_jl(l, r)));
        }
        std::cout << "[test] speedy get_bessel vs GSL (parallel first use): worst abs " << worst << std::endl;
        CHECK(worst < 1e-6); // linear interpolation on a grid of 0.0015
        CHECK_NEAR(speedy::speedies.get_neg_exp(1.), std::exp(-1.), 1e-6);
    }
    // thesis Eq. C.6 (TODO #44): the analytic momentum-space form of the central-correlated radial wave function,
    //   sqrt(2/pi) int r^2 j_k(pr) R_nl(r) f_c(r) dr  with f_c = -sum_lambda a_lambda r^lambda exp(-a r^2),
    // is a sum of 1F1((3+2i+k+l+lambda)/2; k+3/2; -p^2/(4 e)) terms (e = nu/2 + a; implemented in wf_central_*_p3, not
    // used by the drivers). Compare with a direct numerical integral: this fixes the argument k + 3/2 of the 1F1 and the
    // overall factor sqrt(2/pi) (= 1 / sqrt(pi/2)); the printed thesis form agrees with it (manual/checks/c6_checks.py).
    WavefunctionP::mapwfcentralp_Hard.setA(12, 45., 25.);
    WavefunctionP::mapwfcentralp_VMC.setA(12, 45., 25.);
    for (int hard = 0; hard <= 1; hard++) {
        const double nu = hard ? WavefunctionP::mapwfcentralp_Hard.getNu() : WavefunctionP::mapwfcentralp_VMC.getNu();
        for (int n = 0; n <= 2; n++)
            for (int l = 0; l <= 3; l++)
                for (int k = std::max(0, l - 2); k <= l + 2; k += 1)
                    for (double pp : {0.2, 1.1, 2.7}) {
                        CentralParams c = {n, l, k, nu, pp, hard == 1};
                        gsl_integration_workspace* w = gsl_integration_workspace_alloc(4000);
                        gsl_function F;
                        F.function = &central_integrand;
                        F.params = &c;
                        double num, err;
                        gsl_integration_qag(&F, 0, 40. / std::sqrt(nu), 1e-13, 1e-12, 4000, 6, w, &num, &err);
                        gsl_integration_workspace_free(w);
                        num *= std::sqrt(2. / M_PI);
                        const double ana = hard ? WavefunctionP::wf_central_Hard_p3(n, l, k, pp) : WavefunctionP::wf_central_VMC_p3(n, l, k, pp);
                        CHECK_NEAR(ana, num, 1e-8 + 1e-7 * std::fabs(num));
                    }
    }
    return test_report();
}
