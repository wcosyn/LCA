/**
 * @file fitcode.cpp
 * @brief Fit of the oscillator parameters a, b of hbar omega = a A^(-1/3) - b A^(-2/3) [MeV] to measured charge radii.
 *
 * Six parameter sets, the ones used by rms_calc: proton radius of the mean field (MF), of the LCA with the hard-core (hard) and with the VMC (soft)
 * central correlation function, each compared with the charge radius directly (`MFfit`, `hardfit`, `softfit`) or after the corrections for the
 * finite size of the nucleons, r_ch^2 = r_p^2 + 0.769 - 0.116 N/Z + 0.033 fm^2 (`MFfitcorr`, `hardfitcorr`, `softfitcorr`). The LCA radius is
 * the one normalised per isospin channel (LCA3), all correlations on.
 *
 * Nuclei (`nuclei=`): the 11 nuclei of the published fits (default), or those of a table of radii: all, A <= 40 (light), A > 40 (heavy), or the most
 * abundant isotope of every element (elements); several groups, e.g. `nuclei=all,light`, are fitted one after the other with the same calculated radii. `cm=yes` removes the motion of the centre of mass from the calculated radii; the parameters are then those
 * for calculations with `cm=yes`. `nz=yes` adds a third term, c (N-Z)/A, `nz=both` fits without and with it.
 *
 * The measured errors (0.001-0.012 fm) are much smaller than the accuracy of such a model (chi^2 per degree of freedom ~ 10^3). For the 11 nuclei
 * they act as weights, for the others all nuclei have the same weight (`weights=`); the quoted errors of the parameters are scaled with sqrt(chi^2/dof).
 *
 * The radius of a nucleus depends on the parameters through hbar omega only. It is calculated once at a few values of hbar omega, the fits use the
 * polynomial through these values.
 */
#include "cliargs.h"
#include "driver.h"
#include "driver_steps.h"
#include "lca_error.h"
#include "nucleus_iso.h"
#include "options.h"
#include "paths.h"
#include "provenance.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_multifit_nlinear.h>
#include <gsl/gsl_vector.h>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

/// Measured rms charge radius [fm]. Values of the 11 nuclei: Angeli and Marinova, At. Data Nucl. Data Tables 99, 69 (2013). All values and errors compared with the file
/// charge_radii.csv of the IAEA database (www-nds.iaea.org/radii, December 2026)
struct Radius {
    int A, Z;
    double value, error;
};

/// 108Ag is not stable: value of 109Ag. (It was entered as 4.6538 until #122, two digits interchanged; 107Ag: 4.545.)
const std::vector<Radius> eleven = {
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

/// Most abundant isotope of the elements Z = 2 to 83 (Tc and Pm have no stable one)
const std::map<int, int> abundant = {
    {2, 4}, {3, 7}, {4, 9}, {5, 11}, {6, 12}, {7, 14}, {8, 16}, {9, 19}, {10, 20}, {11, 23}, {12, 24}, {13, 27}, {14, 28}, {15, 31}, {16, 32}, {17, 35},
    {18, 40}, {19, 39}, {20, 40}, {21, 45}, {22, 48}, {23, 51}, {24, 52}, {25, 55}, {26, 56}, {27, 59}, {28, 58}, {29, 63}, {30, 64}, {31, 69}, {32, 74},
    {33, 75}, {34, 80}, {35, 79}, {36, 84}, {37, 85}, {38, 88}, {39, 89}, {40, 90}, {41, 93}, {42, 98}, {44, 102}, {45, 103}, {46, 106}, {47, 107},
    {48, 114}, {49, 115}, {50, 120}, {51, 121}, {52, 130}, {53, 127}, {54, 132}, {55, 133}, {56, 138}, {57, 139}, {58, 140}, {59, 141}, {60, 142},
    {62, 152}, {63, 153}, {64, 158}, {65, 159}, {66, 164}, {67, 165}, {68, 166}, {69, 169}, {70, 174}, {71, 175}, {72, 180}, {73, 181}, {74, 184},
    {75, 187}, {76, 192}, {77, 193}, {78, 195}, {79, 197}, {80, 202}, {81, 205}, {82, 208}, {83, 209}};

constexpr int LIGHT = 40;         ///< largest mass number of the light nuclei
constexpr int MOST_NUCLEONS = 126; ///< the shells of the code have room for this number of protons or neutrons

/// Choice of the nuclei and of the model
struct Options {
    std::vector<std::string> nuclei = {"eleven"}; ///< groups of nuclei: eleven, or one or more of all, light, heavy, elements
    int Amin = 3, Amax = 1000;     ///< range of mass numbers
    bool cm = false;               ///< without the motion of the centre of mass
    std::vector<bool> nz = {false}; ///< fits without and/or with the third term c (N-Z)/A
    bool equal = false;            ///< the same weight for all nuclei
    bool list = false;             ///< print the deviation of every nucleus
};

/**
 * @brief Table of measured radii: rows `Z A radius error`, '#' starts a comment; or the file charge_radii.csv of the IAEA (first line starts with "z,symbol").
 * @param name file name
 * @return all rows (of the IAEA file: those with a value that is not preliminary)
 * @throws lca::Error if the file cannot be read or a row is not valid
 */
std::vector<Radius> read_radii(const std::string& name) {
    std::ifstream file(name);
    if (!file) throw lca::Error("cannot open the table of radii '" + name + "' (radii=<file>)");
    std::vector<Radius> radii;
    std::string line;
    bool csv = false;
    for (int number = 1; std::getline(file, line); number++) {
        if (number == 1 && line.compare(0, 9, "z,symbol,") == 0) {
            csv = true;
            continue;
        }
        if (csv) { // z,symbol,n,a,radius_val,radius_unc,preliminary values
            std::vector<std::string> cells;
            std::istringstream row(line);
            for (std::string cell; std::getline(row, cell, ',');) cells.push_back(cell);
            if (cells.size() >= 5 && (cells[4].empty() || cells[0] == "0")) continue; // no value, or the neutron
            line = cells.size() < 6 ? "?" : cells[0] + " " + cells[3] + " " + cells[4] + " " + cells[5];
        }
        line = line.substr(0, line.find('#'));
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
        std::istringstream row(line);
        Radius r;
        std::string rest;
        if (!(row >> r.Z >> r.A >> r.value >> r.error) || row >> rest || r.Z < 1 || r.A < r.Z || !(r.value > 0.) || !(r.error > 0.))
            throw lca::Error(name + ", line " + std::to_string(number) + ": expected 'Z A radius error'");
        radii.push_back(r);
    }
    return radii;
}

/// Whether a nucleus belongs to a group. @param r the nucleus @param group eleven, all, light, heavy, elements @return true if it does
bool belongs(const Radius& r, const std::string& group) {
    if (group == "light") return r.A <= LIGHT;
    if (group == "heavy") return r.A > LIGHT;
    if (group != "elements") return true;
    const auto isotope = abundant.find(r.Z);
    return isotope != abundant.end() && isotope->second == r.A;
}

/// The nuclei of all fits. @param table all measured radii @param o the choice @return those that are in one of the groups and that the code can calculate
std::vector<Radius> choose(const std::vector<Radius>& table, const Options& o) {
    std::vector<Radius> chosen;
    int beyond = 0;
    for (const Radius& r : table) {
        if (r.A < o.Amin || r.A > o.Amax || std::none_of(o.nuclei.begin(), o.nuclei.end(), [&](const std::string& group) { return belongs(r, group); })) continue;
        if (r.A - r.Z > MOST_NUCLEONS || r.Z > MOST_NUCLEONS)
            beyond++;
        else
            chosen.push_back(r);
    }
    if (beyond) std::printf("%d nuclei left out: more than %d neutrons\n", beyond, MOST_NUCLEONS);
    return chosen;
}

/**
 * @brief Calculated proton radii of the nuclei as functions of hbar omega.
 *
 * With f = hbar omega A^(1/3), r_p sqrt(f) is constant for the mean field and changes slowly for the LCA; it is stored at Chebyshev nodes in f. The range is
 * larger for light nuclei, where the term with b is important.
 */
class RadiusTable {
public:
    /**
     * @brief Calculates all values, one nucleus per thread.
     * @param nuclei the nuclei @param correlated LCA or mean field @param central central correlation function @param cm without the motion of the centre of mass
     * @throws lca::Error if a calculation fails
     */
    RadiusTable(const std::vector<Radius>& nuclei, bool correlated, options::Central central, bool cm) : rows(nuclei.size()) {
        std::string error;
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t reverse = 0; reverse < nuclei.size(); reverse++) { // heavy nuclei first
            const size_t i = nuclei.size() - 1 - reverse;
            try {
                const int A = nuclei[i].A;
                NucleusIso nucleus(paths::cache_dir(), paths::cache_dir(), A, nuclei[i].Z);
                Row& row = rows[i];
                row.low = A > LIGHT ? 28. : 12.;
                row.high = A > LIGHT ? 54. : 62.;
                const int n = !correlated ? 1 : A > LIGHT ? 4 : 10;
                for (int k = 0; k < n; k++) {
                    options::Settings s;
                    s.central = central;
                    s.cm = cm;
                    s.a = 0.5 * (row.low + row.high) + 0.5 * (row.high - row.low) * std::cos(M_PI * (k + 0.5) / n);
                    s.b = 0.;
                    const driver::Radii radii = driver::compute_radii(nucleus, s, driver::compute_norms(nucleus, s));
                    row.f.push_back(s.a);
                    row.value.push_back((correlated ? radii.p.lca : radii.p.ipm) * std::sqrt(s.a));
                }
            } catch (std::exception& e) {
                #pragma omp critical(fitcode_error)
                error = "A = " + std::to_string(nuclei[i].A) + ", Z = " + std::to_string(nuclei[i].Z) + ": " + e.what();
            }
        }
        if (!error.empty()) throw lca::Error(error);
    }
    /// Radius. @param i number of the nucleus @param f hbar omega A^(1/3) [MeV] @return [fm]
    double operator()(size_t i, double f) const {
        const Row& row = rows[i];
        double sum = 0.;
        for (size_t k = 0; k < row.f.size(); k++) {
            double term = row.value[k];
            for (size_t m = 0; m < row.f.size(); m++)
                if (m != k) term *= (f - row.f[m]) / (row.f[k] - row.f[m]);
            sum += term;
        }
        return sum / std::sqrt(f);
    }
    /// Whether f is in the range of the calculated values; the mean field is exact everywhere. @param i number of the nucleus @param f hbar omega A^(1/3) [MeV] @return true if it is
    bool covers(size_t i, double f) const { return rows[i].f.size() == 1 ? f > 0. : f >= rows[i].low && f <= rows[i].high; }

private:
    struct Row {
        double low, high;             ///< range of f
        std::vector<double> f, value; ///< nodes and r_p sqrt(f)
    };
    std::vector<Row> rows;
};

/// What the fit functions need
struct Problem {
    const Set* set;
    const std::vector<Radius>* measured; ///< the nuclei of this fit
    const std::vector<size_t>* rows;     ///< their numbers in the table
    const RadiusTable* table;
};

/// hbar omega A^(1/3) of a nucleus. @param r the nucleus @param x parameters a, b and, if there are three, c [MeV] @return [MeV]
double scaled_energy(const Radius& r, const gsl_vector* x) {
    const double third = std::cbrt(double(r.A));
    return gsl_vector_get(x, 0) - gsl_vector_get(x, 1) / third + (x->size > 2 ? gsl_vector_get(x, 2) * third * (r.A - 2 * r.Z) / r.A : 0.);
}

/// Calculated charge radius [fm] of nucleus i. @param problem the fit @param i number of the nucleus @param f hbar omega A^(1/3) [MeV] @return [fm]
double charge_radius(const Problem& problem, size_t i, double f) {
    const Radius& r = (*problem.measured)[i];
    const double rp = (*problem.table)((*problem.rows)[i], std::max(f, 1.)); // the solver may try values far away
    return std::sqrt(rp * rp + (problem.set->nucleon_size ? 0.769 - 0.116 * double(r.A - r.Z) / r.Z + 0.033 : 0.));
}

/// Residuals (calculated - measured radius)
int residuals(const gsl_vector* x, void* params, gsl_vector* f) {
    const Problem& problem = *static_cast<Problem*>(params);
    for (size_t i = 0; i < f->size; i++) gsl_vector_set(f, i, charge_radius(problem, i, scaled_energy((*problem.measured)[i], x)) - (*problem.measured)[i].value);
    return GSL_SUCCESS;
}

/// Jacobian: the radius depends on the parameters through hbar omega only, so one central difference gives all columns
int jacobian(const gsl_vector* x, void* params, gsl_matrix* J) {
    const Problem& problem = *static_cast<Problem*>(params);
    const double step = 0.01; // [MeV]
    for (size_t i = 0; i < J->size1; i++) {
        const Radius& r = (*problem.measured)[i];
        const double third = std::cbrt(double(r.A)), f = scaled_energy(r, x);
        const double derivative = (charge_radius(problem, i, f + step) - charge_radius(problem, i, f - step)) / (2. * step);
        gsl_matrix_set(J, i, 0, derivative);
        gsl_matrix_set(J, i, 1, -derivative / third);
        if (J->size2 > 2) gsl_matrix_set(J, i, 2, derivative * third * (r.A - 2 * r.Z) / r.A);
    }
    return GSL_SUCCESS;
}

/// Prints the deviation of one nucleus
void print_nucleus(const Radius& r, double deviation) {
    std::printf("   A = %3d Z = %2d   measured %.4f   fit - measured %+.4f fm\n", r.A, r.Z, r.value, deviation);
}

/// Prints root mean square and mean deviation of the nuclei in a range of A
void print_group(const char* name, const std::vector<Radius>& nuclei, const std::vector<double>& deviation, int Amin, int Amax) {
    double sum = 0., squares = 0.;
    int n = 0;
    for (size_t i = 0; i < nuclei.size(); i++)
        if (nuclei[i].A >= Amin && nuclei[i].A <= Amax) {
            n++;
            sum += deviation[i];
            squares += deviation[i] * deviation[i];
        }
    if (n) std::printf("   %-8s %3d nuclei: root mean square deviation %.4f fm, mean %+.4f fm\n", name, n, std::sqrt(squares / n), sum / n);
}

/**
 * @brief Fits one set and prints the result.
 * @param set the set @param group the nuclei of the fit @param nz with the term c (N-Z)/A @param all measured radii of all groups @param table calculated radii of these nuclei
 * @param options choice of weights and output
 * @return false if the solver did not converge
 * @throws lca::Error if there are not enough nuclei, or the result needs radii outside the range of the table
 */
bool fit(const Set& set, const std::string& group, bool nz, const std::vector<Radius>& all, const RadiusTable& table, const Options& options) {
    std::vector<Radius> nuclei;
    std::vector<size_t> rows;
    for (size_t i = 0; i < all.size(); i++)
        if (belongs(all[i], group)) {
            nuclei.push_back(all[i]);
            rows.push_back(i);
        }
    if (nuclei.size() < 5) throw lca::Error("nuclei=" + group + ": only " + std::to_string(nuclei.size()) + " nuclei, a fit needs at least 5");
    std::printf("\n%s, nuclei=%s, nz=%s: %s, %s\n", set.name, group.c_str(), nz ? "yes" : "no", set.correlated ? ("LCA, central correlation " + std::string(options::name(set.central))).c_str() : "mean field",
                set.nucleon_size ? "charge radius with nucleon size corrections" : "proton radius compared with the charge radius directly");
    Problem problem = {&set, &nuclei, &rows, &table};
    const size_t n = nuclei.size(), p = nz ? 3 : 2;
    gsl_multifit_nlinear_fdf functions;
    functions.f = residuals;
    functions.df = jacobian;
    functions.fvv = nullptr;
    functions.n = n;
    functions.p = p;
    functions.params = &problem;
    const gsl_multifit_nlinear_parameters settings = gsl_multifit_nlinear_default_parameters();
    gsl_multifit_nlinear_workspace* w = gsl_multifit_nlinear_alloc(gsl_multifit_nlinear_trust, &settings, n, p);
    double start[3] = {40., 10., 0.};
    std::vector<double> weights;
    weights.reserve(n);
    for (const Radius& r : nuclei) weights.push_back(options.equal ? 1. : 1. / (r.error * r.error));
    const gsl_vector_const_view x = gsl_vector_const_view_array(start, p), wts = gsl_vector_const_view_array(weights.data(), n);
    gsl_multifit_nlinear_winit(&x.vector, &wts.vector, &functions, w);
    int info = 0;
    const int status = gsl_multifit_nlinear_driver(100, 1e-8, 1e-10, 0., nullptr, nullptr, &info, w);

    double chi2;
    const gsl_vector* f = gsl_multifit_nlinear_residual(w);
    gsl_blas_ddot(f, f, &chi2);
    gsl_matrix* covariance = gsl_matrix_alloc(p, p);
    gsl_multifit_nlinear_covar(gsl_multifit_nlinear_jac(w), 0., covariance);
    const double dof = double(n - p), scale = options.equal ? std::sqrt(chi2 / dof) : std::max(1., std::sqrt(chi2 / dof));
    std::vector<double> deviation;
    bool covered = true;
    for (size_t i = 0; i < n; i++) {
        deviation.push_back(gsl_vector_get(f, i) / std::sqrt(weights[i]));
        covered = covered && table.covers(rows[i], scaled_energy(nuclei[i], w->x));
    }
    std::printf("status: %s", gsl_strerror(status));
    if (!options.equal) std::printf(", chi^2/dof = %.2f", chi2 / dof);
    std::printf("\n");
    print_group("all", nuclei, deviation, 0, 1000);
    print_group("A <= 40", nuclei, deviation, 0, LIGHT);
    print_group("A > 40", nuclei, deviation, LIGHT + 1, 1000);
    std::vector<size_t> order;
    for (size_t i = 0; i < n; i++) order.push_back(i);
    if (n > 20 && !options.list) {
        std::sort(order.begin(), order.end(), [&](size_t i, size_t j) { return std::fabs(deviation[i]) > std::fabs(deviation[j]); });
        order.resize(10);
        std::printf("   largest deviations (list=yes: all):\n");
    }
    for (const size_t i : order) print_nucleus(nuclei[i], deviation[i]);
    auto error = [&](size_t i) { return scale * std::sqrt(gsl_matrix_get(covariance, i, i)); };
    auto correlation = [&](size_t i, size_t j) { return gsl_matrix_get(covariance, i, j) / std::sqrt(gsl_matrix_get(covariance, i, i) * gsl_matrix_get(covariance, j, j)); };
    std::printf("correlation of a and b: %.3f", correlation(0, 1));
    if (p > 2) std::printf(", of a and c: %.3f, of b and c: %.3f", correlation(0, 2), correlation(1, 2));
    std::printf("\n%s a = %.4f +/- %.4f b = %.4f +/- %.4f", set.name, gsl_vector_get(w->x, 0), error(0), gsl_vector_get(w->x, 1), error(1));
    if (p > 2) std::printf(" c = %.4f +/- %.4f", gsl_vector_get(w->x, 2), error(2));
    std::printf("\n");
    std::fflush(stdout);
    gsl_matrix_free(covariance);
    gsl_multifit_nlinear_free(w);
    if (!covered) throw lca::Error(std::string(set.name) + ": hbar omega of a nucleus is outside the range of the calculated radii, the result is not reliable");
    return status == GSL_SUCCESS;
}

/// yes or no. @param s the text @param what name of the option @return true for yes @throws cli::Error for anything else
bool parse_yes(const std::string& s, const std::string& what) { return cli::parse_choice(s, what, {"no", "yes"}) == 1; }

} // namespace

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    std::vector<std::string> names = {"all"};
    for (const Set& s : sets) names.emplace_back(s.name);
    int choice = 0;
    Options options;
    std::string file;
    driver::parse_or_fail("fitcode [set=all|MFfit|MFfitcorr|hardfit|hardfitcorr|softfit|softfitcorr] [nuclei=eleven|all|light|heavy|elements] [cm=no|yes] [nz=no|yes|both]\n"
                          "        [weights=measured|equal] [Amin=3] [Amax=] [radii=<file>] [list=no|yes]\n"
                          "        fits a, b of hbar omega = a A^(-1/3) - b A^(-2/3) (nz=yes: + c (N-Z)/A) to charge radii: of 11 nuclei (default, weights = measured errors), or of a table\n"
                          "        (default data/radii/charge_radii.txt, equal weights): all, A <= 40, A > 40, or the most abundant isotope of every element, also several (all,light); cm=yes: without the motion of the c.m.", [&] {
        std::map<std::string, std::string> given = cli::parse_keyvalues(argv, 1, argc, {"set", "nuclei", "cm", "nz", "weights", "Amin", "Amax", "radii", "list"});
        if (given.count("set")) choice = cli::parse_choice(given["set"], "set", names);
        const std::vector<std::string> groups = {"eleven", "all", "light", "heavy", "elements"};
        if (given.count("nuclei")) {
            options.nuclei.clear();
            std::istringstream list(given["nuclei"] + ",");
            for (std::string group; std::getline(list, group, ',');) options.nuclei.push_back(groups[cli::parse_choice(group, "nuclei", groups)]);
        }
        const bool eleven = std::count(options.nuclei.begin(), options.nuclei.end(), "eleven") > 0;
        if (eleven && options.nuclei.size() > 1) throw cli::Error("nuclei=eleven cannot be combined with other groups");
        if (given.count("cm")) options.cm = parse_yes(given["cm"], "cm");
        if (given.count("nz")) options.nz = std::vector<std::vector<bool>>{{false}, {true}, {false, true}}[cli::parse_choice(given["nz"], "nz", {"no", "yes", "both"})];
        if (given.count("list")) options.list = parse_yes(given["list"], "list");
        options.equal = !eleven;
        if (given.count("weights")) options.equal = cli::parse_choice(given["weights"], "weights", {"measured", "equal"}) == 1;
        if (given.count("Amin")) options.Amin = cli::parse_int(given["Amin"], "Amin", 3, 300);
        if (given.count("Amax")) options.Amax = cli::parse_int(given["Amax"], "Amax", options.Amin, 300);
        if (given.count("radii")) file = given["radii"];
        if (eleven && given.count("radii")) throw cli::Error("radii= needs nuclei=all, light, heavy or elements");
        cli::check_data_dir();
    });
    paths::setup();
    provenance::init(argc, argv);
    std::cout << provenance::header() << std::flush; // stdout only: the lines start with '# ', so the output can be piped to a file

    if (file.empty()) file = paths::mosh_dir() + "/../radii/charge_radii.txt";
    const std::vector<Radius> nuclei = choose(options.nuclei[0] == "eleven" ? eleven : read_radii(file), options);
    std::printf("%zu nuclei, %s weights, %s the motion of the centre of mass\n", nuclei.size(), options.equal ? "equal" : "measured errors as", options.cm ? "without" : "with");
    std::fflush(stdout);
    bool converged = true;
    std::map<std::pair<bool, options::Central>, RadiusTable> tables; // two sets use the same radii
    for (size_t i = 0; i < sets.size(); i++) {
        if (choice != 0 && choice != int(i) + 1) continue;
        const auto key = std::make_pair(sets[i].correlated, sets[i].central);
        auto table = tables.find(key);
        if (table == tables.end()) table = tables.emplace(key, RadiusTable(nuclei, sets[i].correlated, sets[i].central, options.cm)).first;
        for (const std::string& group : options.nuclei)
            for (const bool nz : options.nz) converged = fit(sets[i], group, nz, nuclei, table->second, options) && converged;
    }
    return converged ? 0 : 1;
}
