// Unit test: density_iso_ob3::fill_projected() (sums over the projections done first, scalar operator) gives the same integrand tables
// as fill_direct() (term by term over all linked pair states), entry by entry for each of the ten tables, for closed and open shells, N = Z
// and N != Z, all correlations, a subset of them and a selection of the relative quantum numbers.
#include "check.h"
#include "density_iso_ob3.h"
#include "isomatrixelement.h"
#include "nucleus_iso.h"
#include "projected_links.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace {
typedef std::map<unsigned long long, std::vector<IsoMatrixElement>> Table;
const char* const names[10] = {"mf", "c", "t", "s", "cc", "ct", "tt", "ss", "cs", "st"};

/// gives access to the two fill functions
class Density : public density_iso_ob3 {
public:
    Density(NucleusIso* nuc, bool c, bool t, bool s, int qmax) : density_iso_ob3(nuc, IsoMatrixElement(1., 1., 1., 1.), 45., 25., true, c, t, s, qmax) {}
    /// the ten tables, in the order of dens_ob_params
    std::vector<Table> tables(bool projected, const int (&sel)[4]) {
        std::vector<std::unique_ptr<density_iso_ob_integrand3>> d;
        for (int i = 0; i < 10; i++) d.emplace_back(new density_iso_ob_integrand3(nu));
        dens_ob_params dop = {0., sel[0], sel[1], sel[2], sel[3], d[0].get(), d[1].get(), d[2].get(), d[3].get(), d[4].get(), d[5].get(), d[6].get(), d[7].get(), d[8].get(), d[9].get()};
        if (projected) fill_projected(dop);
        else fill_direct(dop);
        std::vector<Table> result;
        for (auto& p : d) result.push_back(p->strengths());
        return result;
    }
};

/// strength number i of key k, 0 if the table does not have it
IsoMatrixElement at(const Table& t, unsigned long long k, size_t i) {
    const Table::const_iterator it = t.find(k);
    return it == t.end() || i >= it->second.size() ? IsoMatrixElement() : it->second[i];
}

void compare(const std::string& what, int A, int Z, const std::string& cache, bool c, bool t, bool s, int qmax, const int (&sel)[4], bool pure_s = false) {
    NucleusIso nuc(DATA_MOSH_DIR, cache, A, Z);
    Density d(&nuc, c, t, s, qmax);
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
        CHECK(res[i].size() <= ref[i].size());
    }
}
}

int main() {
    char tmpl[] = "/tmp/test_projected_XXXXXX";
    const std::string cache = mkdtemp(tmpl);
    const int all[4] = {-1, -1, -1, -1}, same[4] = {0, 1, 0, 1}, bra[4] = {0, 0, -1, -1}, different[4] = {0, 0, 1, 0};
    compare("He4", 4, 2, cache, true, true, true, 10, all, true);
    compare("Li7", 7, 3, cache, true, true, true, 10, all);
    compare("Be9", 9, 4, cache, true, true, true, 10, all);
    compare("C12", 12, 6, cache, true, true, true, 10, all);
    compare("Al27", 27, 13, cache, true, true, true, 4, all);
    compare("Be9 central", 9, 4, cache, true, false, false, 7, all);
    compare("Be9 tensor", 9, 4, cache, false, true, false, 7, all);
    compare("Be9 spin-isospin", 9, 4, cache, false, false, true, 7, all);
    compare("Be9 select 0p-0p", 9, 4, cache, true, true, true, 7, same);
    compare("Be9 select 0s-all", 9, 4, cache, true, true, true, 7, bra);
    compare("O17 select 0s-1s", 17, 8, cache, true, true, true, 7, different, true);
    return test_report();
}
