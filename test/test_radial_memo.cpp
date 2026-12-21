// Test: lca::RadialMemo (include/radial_memo.h), the per-r memo of the radial integrals of the Wigner integrand.
#include "check.h"
#include "radial_memo.h"
#include <cstdint>
#include <map>
#include <random>

int main() {
    lca::RadialMemo m;
    CHECK(m.find(42) == 0 && m.size() == 0);
    m.insert(42, 1.5);
    CHECK(m.find(42) && *m.find(42) == 1.5 && m.size() == 1);
    CHECK(m.find(43) == 0);

    // many keys: growth keeps every entry (also keys 0 and ones that differ only in high bits)
    std::mt19937_64 gen(7);
    std::map<uint64_t, double> ref;
    for (int i = 0; i < 20000; i++) {
        uint64_t key = (i % 3 == 0) ? (uint64_t)i << 40 : gen() % 5000000;
        if (ref.count(key) || key == 42) continue;
        ref[key] = 0.001 * i;
        m.insert(key, ref[key]);
    }
    ref[42] = 1.5;
    CHECK(m.size() == ref.size());
    int bad = 0;
    for (const auto& kv : ref) { const double* v = m.find(kv.first); if (!v || *v != kv.second) bad++; }
    CHECK(bad == 0);
    CHECK(m.find(0xDEADBEEFull) == 0);

    // reset forgets everything at once and the table is reusable, repeatedly
    for (int round = 0; round < 5; round++) {
        m.reset();
        CHECK(m.size() == 0);
        int stale = 0;
        for (const auto& kv : ref) if (m.find(kv.first)) stale++;
        CHECK(stale == 0);
        for (const auto& kv : ref) m.insert(kv.first, kv.second + round);
        int wrong = 0;
        for (const auto& kv : ref) { const double* v = m.find(kv.first); if (!v || *v != kv.second + round) wrong++; }
        CHECK(wrong == 0);
    }
    return test_report();
}
