/**
 * @file fitcode.cpp
 * @brief Fit of the oscillator parameters a, b of hbar omega = a A^(-1/3) - b A^(-2/3) [MeV] to measured charge radii of 11 nuclei.
 *
 * Six parameter sets, the ones used by rms_calc: proton radius of the mean field (MF), of the LCA with the hard-core (hard) and with the VMC (soft)
 * central correlation function, each compared with the charge radius directly (`MFfit`, `hardfit`, `softfit`) or after the corrections for the
 * finite size of the nucleons, r_ch^2 = r_p^2 + 0.769 - 0.116 N/Z + 0.033 fm^2 (`MFfitcorr`, `hardfitcorr`, `softfitcorr`). The LCA radius is
 * the one normalised per isospin channel (LCA3), all correlations on.
 *
 * The measured errors (0.001-0.012 fm) are much smaller than the accuracy of a two-parameter model (chi^2 per degree of freedom ~ 10^3), so
 * they act as weights; the quoted errors of a and b are scaled with sqrt(chi^2/dof).
 */
#include "cliargs.h"
#include "driver.h"
#include "norm_iso_ob.h"
#include "nucleus_iso.h"
#include "options.h"
#include "paths.h"
#include "provenance.h"
#include "rms_iso_ob.h"
#include <cmath>
#include <cstdio>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_multifit_nlinear.h>
#include <gsl/gsl_vector.h>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace {

/// Measured rms charge radius [fm]: Angeli and Marinova, At. Data Nucl. Data Tables 99, 69 (2013). All values and errors compared with the file
/// charge_radii.csv of the IAEA database (www-nds.iaea.org/radii, December 2026)
struct Radius {
    int A, Z;
    double value, error;
};

/// 108Ag is not stable: value of 109Ag. (It was entered as 4.6538 until #122, two digits interchanged; 107Ag: 4.545.)
const std::vector<Radius> measured = {
    {4, 2, 1.6755, 0.0028}, {9, 4, 2.5190, 0.0120}, {12, 6, 2.4702, 0.0022}, {16, 8, 2.6991, 0.0052},
    {27, 13, 3.0610, 0.0031}, {40, 20, 3.4776, 0.0019}, {48, 20, 3.4771, 0.0020}, {56, 26, 3.7377, 0.0016},
    {108, 47, 4.5638, 0.0025}, {197, 79, 5.4371, 0.0038}, {208, 82, 5.5012, 0.0013}};

/// One fit: the calculated proton radius and the way it is compared with the data
struct Set {
    const char* name;
    bool correlated;          ///< LCA radius (false: mean field)
    options::Central central; ///< central correlation function (not used for the mean field)
    bool nucleon_size;        ///< correct for the finite size of the nucleons
};

const std::vector<Set> sets = {
    {"MFfit", false, options::Central::HardCore, false}, {"MFfitcorr", false, options::Central::HardCore, true},
    {"hardfit", true, options::Central::HardCore, false}, {"hardfitcorr", true, options::Central::HardCore, true},
    {"softfit", true, options::Central::VMC, false}, {"softfitcorr", true, options::Central::VMC, true}};

/// What the fit functions need
struct Problem {
    const Set* set;
    const std::vector<std::unique_ptr<NucleusIso>>* nuclei;
};

/// Calculated charge radius [fm] of nucleus i for the parameters a, b [MeV]
double charge_radius(const Problem& problem, size_t i, double a, double b) {
    const int A = measured[i].A, Z = measured[i].Z;
    NucleusIso* nucleus = (*problem.nuclei)[i].get();
    options::Settings s;
    s.central = problem.set->central;
    s.a = a;
    s.b = b;
    const IsoMatrixElement weights = driver::pair_weights(A, Z);
    lca::RelativeSelection all = {-1, -1, -1, -1};
    double r2;
    if (problem.set->correlated) {
        norm_iso_ob norm_operator(nucleus, weights, s);
        lca::RelativeSelection q = {-1, -1, -1, -1};
        const IsoMatrixElement norm = norm_operator.sum_me_coefs(q) + norm_operator.sum_me_corr(q);
        rms_iso_ob rms(nucleus, norm, s);
        r2 = (rms.sum_me_coefs(all) + rms.sum_me_corr(all)).getValue(4) * A / Z;
    } else {
        r2 = (rms_iso_ob(nucleus, weights, s).sum_me_coefs(all) * weights).getValue(4) * A / Z;
    }
    if (problem.set->nucleon_size) r2 += 0.769 - 0.116 * double(A - Z) / Z + 0.033;
    return std::sqrt(r2);
}

/// Residuals (calculated - measured radius)
int residuals(const gsl_vector* x, void* params, gsl_vector* f) {
    const Problem& problem = *static_cast<Problem*>(params);
    for (size_t i = 0; i < measured.size(); i++) {
        const double a = gsl_vector_get(x, 0), b = gsl_vector_get(x, 1), A = measured[i].A;
        if (a * std::cbrt(A) <= b) return GSL_EDOM; // hbar omega must be positive, the solver tries a smaller step
        gsl_vector_set(f, i, charge_radius(problem, i, a, b) - measured[i].value);
    }
    return GSL_SUCCESS;
}

/**
 * Jacobian. The radius depends on a and b only through hbar omega, so one central difference in hbar omega gives both columns. (The
 * finite differences of GSL use a step proportional to the parameter, which is only rounding noise if b is close to 0, as it is for `softfitcorr`.)
 */
int jacobian(const gsl_vector* x, void* params, gsl_matrix* J) {
    const Problem& problem = *static_cast<Problem*>(params);
    const double a = gsl_vector_get(x, 0), b = gsl_vector_get(x, 1), step = 0.05; // [MeV]
    for (size_t i = 0; i < measured.size(); i++) {
        const double third = std::cbrt(double(measured[i].A));
        const double derivative = (charge_radius(problem, i, a + step * third, b) - charge_radius(problem, i, a - step * third, b)) / (2. * step);
        gsl_matrix_set(J, i, 0, derivative / third);
        gsl_matrix_set(J, i, 1, -derivative / (third * third));
    }
    return GSL_SUCCESS;
}

void report(const size_t iteration, void* /*params*/, const gsl_multifit_nlinear_workspace* w) {
    const gsl_vector* x = gsl_multifit_nlinear_position(w);
    std::printf("iter %2zu: a = %.4f, b = %.4f, |f| = %.4f\n", iteration, gsl_vector_get(x, 0), gsl_vector_get(x, 1), gsl_blas_dnrm2(gsl_multifit_nlinear_residual(w)));
    std::fflush(stdout);
}

/// Fits one set and prints the result; false if the solver did not converge
bool fit(const Set& set, const std::vector<std::unique_ptr<NucleusIso>>& nuclei) {
    std::printf("\n%s: %s, %s\n", set.name, set.correlated ? ("LCA, central correlation " + std::string(options::name(set.central))).c_str() : "mean field",
                set.nucleon_size ? "charge radius with nucleon size corrections" : "proton radius compared with the charge radius directly");
    Problem problem = {&set, &nuclei};
    const size_t n = measured.size(), p = 2;
    gsl_multifit_nlinear_fdf functions;
    functions.f = residuals;
    functions.df = jacobian;
    functions.fvv = nullptr;
    functions.n = n;
    functions.p = p;
    functions.params = &problem;
    const gsl_multifit_nlinear_parameters settings = gsl_multifit_nlinear_default_parameters();
    gsl_multifit_nlinear_workspace* w = gsl_multifit_nlinear_alloc(gsl_multifit_nlinear_trust, &settings, n, p);
    double start[2] = {40., 10.};
    std::vector<double> weights;
    weights.reserve(measured.size());
    for (const Radius& r : measured) weights.push_back(1. / (r.error * r.error));
    const gsl_vector_const_view x = gsl_vector_const_view_array(start, p), wts = gsl_vector_const_view_array(weights.data(), n);
    gsl_multifit_nlinear_winit(&x.vector, &wts.vector, &functions, w);
    int info = 0;
    const int status = gsl_multifit_nlinear_driver(30, 1e-6, 1e-8, 0., report, nullptr, &info, w);

    double chi2;
    const gsl_vector* f = gsl_multifit_nlinear_residual(w);
    gsl_blas_ddot(f, f, &chi2);
    gsl_matrix* covariance = gsl_matrix_alloc(p, p);
    gsl_multifit_nlinear_covar(gsl_multifit_nlinear_jac(w), 0., covariance);
    const double dof = double(n - p), scale = std::max(1., std::sqrt(chi2 / dof));
    std::printf("status: %s, chi^2/dof = %.2f\n", gsl_strerror(status), chi2 / dof);
    for (size_t i = 0; i < n; i++)
        std::printf("   A = %3d Z = %2d   measured %.4f   fit - measured %+.4f fm\n", measured[i].A, measured[i].Z, measured[i].value, gsl_vector_get(f, i) * measured[i].error);
    std::printf("%s a = %.4f +/- %.4f b = %.4f +/- %.4f\n", set.name, gsl_vector_get(w->x, 0), scale * std::sqrt(gsl_matrix_get(covariance, 0, 0)),
                gsl_vector_get(w->x, 1), scale * std::sqrt(gsl_matrix_get(covariance, 1, 1)));
    std::fflush(stdout);
    gsl_matrix_free(covariance);
    gsl_multifit_nlinear_free(w);
    return status == GSL_SUCCESS;
}

} // namespace

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    std::vector<std::string> names = {"all"};
    for (const Set& s : sets) names.emplace_back(s.name);
    int choice = 0;
    driver::parse_or_fail("fitcode [set=all|MFfit|MFfitcorr|hardfit|hardfitcorr|softfit|softfitcorr]\n"
                          "        fits a, b of hbar omega = a A^(-1/3) - b A^(-2/3) to the charge radii listed in the source; the LCA sets take 1/2 to 1 minute each", [&] {
        cli::check_argc(argc, 0, 1);
        std::map<std::string, std::string> options = cli::parse_keyvalues(argv, 1, argc, {"set"});
        if (options.count("set")) choice = cli::parse_choice(options["set"], "set", names);
        cli::check_data_dir();
    });
    paths::setup();
    provenance::init(argc, argv);
    std::cout << provenance::header() << std::flush; // stdout only: the lines start with '# ', so the output can be piped to a file

    std::vector<std::unique_ptr<NucleusIso>> nuclei;
    nuclei.reserve(measured.size());
    for (const Radius& r : measured) nuclei.push_back(std::make_unique<NucleusIso>(paths::cache_dir(), paths::cache_dir(), r.A, r.Z));
    bool converged = true;
    for (size_t i = 0; i < sets.size(); i++)
        if (choice == 0 || choice == int(i) + 1) converged = fit(sets[i], nuclei) && converged;
    return converged ? 0 : 1;
}
