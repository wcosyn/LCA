// Unit test: fill_projected() of density_iso_ob3 and wigner_iso_ob3 (sums over the projections done first) gives the same integrand tables
// as fill_direct() (term by term over all linked pair states), entry by entry for each of the ten tables, for closed and open shells, N = Z
// and N != Z, all correlations, a subset of them and a selection of the relative quantum numbers.
#include "check.h"
#include "density_iso_ob3.h"
#include "isomatrixelement.h"
#include "nucleus_iso.h"
#include "projected_links.h"
#include "wigner_iso_ob3.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace {
typedef std::map<unsigned long long, std::vector<IsoMatrixElement>> Table;
const char* const names[10] = {"mf", "c", "t", "s", "cc", "ct", "tt", "ss", "cs", "st"};

/// new integrand table of the momentum / Wigner distribution
void make(std::unique_ptr<density_iso_ob_integrand3>& p, int, double nu) { p.reset(new density_iso_ob_integrand3(nu)); }
void make(std::unique_ptr<wigner_iso_ob_integrand3>& p, int A, double nu) { p.reset(new wigner_iso_ob_integrand3(A, nu)); }

/// gives access to the two fill functions of Operator = density_iso_ob3 or wigner_iso_ob3
template <class Operator, class Integrand, class Params>
class Access : public Operator {
public:
    Access(NucleusIso* nuc, bool c, bool t, bool s, int qmax) : Operator(nuc, IsoMatrixElement(1., 1., 1., 1.), options::Settings{options::Central::HardCore, {c, t, s}, 45., 25., qmax}) {}
    /// the ten tables, in the order of the parameter struct
    std::vector<Table> tables(bool projected, const int (&sel)[4], const std::vector<int>& cuts = {}) {
        std::vector<std::unique_ptr<Integrand>> d(10);
        for (auto& p : d) make(p, this->A, this->nu);
        Params dop = {0., sel[0], sel[1], sel[2], sel[3], d[0].get(), d[1].get(), d[2].get(), d[3].get(), d[4].get(), d[5].get(), d[6].get(), d[7].get(), d[8].get(), d[9].get()};
        // the multipoles q (Wigner) or the orders k (momentum distribution) in ranges, which start at the numbers in cuts
        const int end = std::is_same<Operator, wigner_iso_ob3>::value ? this->get_qmax() : 100; // 100: larger than every order
        for (size_t i = 0; i < cuts.size(); i++) this->fill_projected(dop, cuts[i], i + 1 < cuts.size() ? cuts[i + 1] - 1 : end);
        if (projected && cuts.empty()) this->fill_projected(dop);
        else if (!projected) this->fill_direct(dop);
        std::vector<Table> result;
        for (auto& p : d) result.push_back(p->strengths());
        return result;
    }
};

typedef Access<density_iso_ob3, density_iso_ob_integrand3, dens_ob_params> Density;
typedef Access<wigner_iso_ob3, wigner_iso_ob_integrand3, wigner_ob_params> Wigner;

/// strength number i of key k, 0 if the table does not have it
IsoMatrixElement at(const Table& t, unsigned long long k, size_t i) {
    const Table::const_iterator it = t.find(k);
    return it == t.end() || i >= it->second.size() ? IsoMatrixElement() : it->second[i];
}

template <class Distribution>
void compare(const std::string& what, int A, int Z, const std::string& cache, bool c, bool t, bool s, int qmax, const int (&sel)[4], bool pure_s = false) {
    NucleusIso nuc(DATA_MOSH_DIR, cache, A, Z);
    Distribution d(&nuc, c, t, s, qmax);
    const std::vector<Table> ref = d.tables(false, sel), res = d.tables(true, sel);
    const bool mixed = t && !pure_s; // one tensor operator between relative s waves gives 0
    const bool expected[10] = {true, c, mixed, s, c, c && mixed, t, s, c && s, mixed && s};
    double scale = 0.; // largest strength of all tables
    for (const Table& tab : ref)
        for (const auto& e : tab)
            for (const IsoMatrixElement& x : e.second)
                for (int ch = 0; ch < 4; ch++) scale = std::max(scale, std::fabs(x.getValue(ch)));
    for (int i = 0; i < 10; i++) {
        double largest = 0., worst = 0.;
        std::map<unsigned long long, size_t> keys;
        for (const Table* tab : {&ref[i], &res[i]})
            for (const auto& e : *tab) keys[e.first] = std::max(keys[e.first], e.second.size());
        for (const auto& key : keys)
            for (size_t p = 0; p < key.second; p++) {
                const IsoMatrixElement x = at(ref[i], key.first, p), y = at(res[i], key.first, p);
                for (int ch = 0; ch < 4; ch++) {
                    largest = std::max(largest, std::fabs(x.getValue(ch)));
                    worst = std::max(worst, std::fabs(x.getValue(ch) - y.getValue(ch)));
                }
            }
        std::printf("%-22s %-2s  keys %6zu -> %6zu  largest %.2e  worst difference %.1e\n", what.c_str(), names[i], ref[i].size(), res[i].size(), largest, worst);
        CHECK((largest > 1e-10 * scale) == expected[i]);
        CHECK(worst <= 1e-13 * scale);
        // the numbers of keys are not compared: an entry that cancels is exactly zero, and missing, or not, depending on the order of the threads
    }
}

lca::ObDistribution distribution(Density& d) { return d.compute_multipoles({0., 0.7, 2.3}); }
lca::ObDistribution distribution(Wigner& w) { return w.compute_multipoles({0., 0.7, 2.3}, {0., 0.9, 2.5}); }

/// The strengths of ranges of multipoles q (Wigner) or orders k (momentum distribution) add up to those of all at once, and compute() gives the
/// same distribution for every slice width; standard: the default width
template <class Distribution>
void slices(const std::string& what, int A, int Z, const std::string& cache, int standard) {
    const int all[4] = {-1, -1, -1, -1};
    NucleusIso nuc(DATA_MOSH_DIR, cache, A, Z);
    Distribution w(&nuc, true, true, true, 7);
    const std::vector<Table> whole = w.tables(true, all), parts = w.tables(true, all, {0, 1, 4});
    for (int i = 0; i < 10; i++) {
        double largest = 0., worst = 0.;
        // the entries of both tables: one that cancels may be exactly zero, and missing, in one of them, depending on the order of the threads
        for (const Table* tab : {&whole[i], &parts[i]})
            for (const auto& e : *tab)
                for (size_t p = 0; p < e.second.size(); p++)
                    for (int ch = 0; ch < 4; ch++) {
                        largest = std::max(largest, std::fabs(e.second[p].getValue(ch)));
                        worst = std::max(worst, std::fabs(at(whole[i], e.first, p).getValue(ch) - at(parts[i], e.first, p).getValue(ch)));
                    }
        std::printf("%-22s %-2s  ranges: worst difference %.1e of %.1e\n", what.c_str(), names[i], worst, largest);
        CHECK(largest > 0. && worst <= 1e-12 * largest);
    }
    w.set_slice(1000); // all at once
    const lca::ObDistribution once = distribution(w);
    for (int width : {standard, 1, 3}) {
        w.set_slice(width);
        const lca::ObDistribution sliced = distribution(w);
        double worst = 0.;
        for (int ch = 0; ch < lca::ObDistribution::CHANNELS; ch++)
            for (int c = 0; c < lca::ObDistribution::COLUMNS; c++) {
                double largest = 0., difference = 0.;
                for (size_t i = 0; i < once.values[ch][c].size(); i++) {
                    largest = std::max(largest, std::fabs(once.values[ch][c][i]));
                    difference = std::max(difference, std::fabs(once.values[ch][c][i] - sliced.values[ch][c][i]));
                }
                CHECK(largest > 0.);
                worst = std::max(worst, difference / largest);
            }
        std::printf("%-22s slice width %d: worst difference %.1e of the column\n", what.c_str(), width, worst);
        CHECK(worst < 1e-10);
    }
}
}

int main() {
    char tmpl[] = "/tmp/test_projected_XXXXXX";
    const std::string cache = mkdtemp(tmpl);
    const int all[4] = {-1, -1, -1, -1}, same[4] = {0, 1, 0, 1}, bra[4] = {0, 0, -1, -1}, different[4] = {0, 0, 1, 0};
    compare<Density>("He4", 4, 2, cache, true, true, true, 10, all, true);
    compare<Density>("Li7", 7, 3, cache, true, true, true, 10, all);
    compare<Density>("Be9", 9, 4, cache, true, true, true, 10, all);
    compare<Density>("C12", 12, 6, cache, true, true, true, 10, all);
    compare<Density>("Al27", 27, 13, cache, true, true, true, 4, all);
    compare<Density>("Be9 central", 9, 4, cache, true, false, false, 7, all);
    compare<Density>("Be9 tensor", 9, 4, cache, false, true, false, 7, all);
    compare<Density>("Be9 spin-isospin", 9, 4, cache, false, false, true, 7, all);
    compare<Density>("Be9 select 0p-0p", 9, 4, cache, true, true, true, 7, same);
    compare<Density>("Be9 select 0s-all", 9, 4, cache, true, true, true, 7, bra);
    compare<Density>("O17 select 0s-1s", 17, 8, cache, true, true, true, 7, different, true);
    compare<Wigner>("W He4", 4, 2, cache, true, true, true, 10, all, true);
    compare<Wigner>("W Li7", 7, 3, cache, true, true, true, 10, all);
    compare<Wigner>("W Be9", 9, 4, cache, true, true, true, 10, all);
    compare<Wigner>("W C12", 12, 6, cache, true, true, true, 10, all);
    compare<Wigner>("W Al27", 27, 13, cache, true, true, true, 4, all);
    compare<Wigner>("W Be9 central", 9, 4, cache, true, false, false, 7, all);
    compare<Wigner>("W Be9 tensor", 9, 4, cache, false, true, false, 7, all);
    compare<Wigner>("W Be9 spin-isospin", 9, 4, cache, false, false, true, 7, all);
    compare<Wigner>("W Be9 select 0p-0p", 9, 4, cache, true, true, true, 7, same);
    compare<Wigner>("W Be9 select 0s-all", 9, 4, cache, true, true, true, 7, bra);
    compare<Wigner>("W O17 select 0s-1s", 17, 8, cache, true, true, true, 7, different, true);
    slices<Density>("Li7", 7, 3, cache, 4);
    slices<Density>("Al27", 27, 13, cache, 4);
    slices<Wigner>("W Li7", 7, 3, cache, 0);
    slices<Wigner>("W Al27", 27, 13, cache, 0);
    CHECK(wigner_iso_ob3::automatic_slice(0) > 18 && wigner_iso_ob3::automatic_slice(500) > 18 && wigner_iso_ob3::automatic_slice(13500) == 1);
    return test_report();
}
