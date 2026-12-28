// Test of the selection of the states of the correlated pair (lca::StateSelection) in the two-body momentum distributions: lca::PairDensity (mean field, two-body
// part) and lca::SpectatorDensity (three-body part), and of lca::RelativeDensity, their integral over P and the angle (tbmd_rel).
//
//  - Against lca::TripletRelativeDensity, the method with three-nucleon states: n, l of the correlated pair and S, T of the measured pair (lca::MeasuredPair) for all parts of 7Li and the terms per
//    correlation function, added over the pair types.
//  - The integrals of the three-body part per channel are those of driver::selected_integrals.
//  - The selections add up: in l of bra and ket, S and T; the T = 0/1 interference of the correlated np pairs is left over in the three-body part, and has no integral.
//  - The selections of the measured pair add up without any interference left over; S of the correlated and of the measured pair together, contradictions.
//
//   test_state_selection reference | measured | sums   (reference: n, l of the correlated pair, measured: S, T of the measured pair)
#include "check.h"
#include "triplet_relative_density.h"
#include "driver.h"
#include "nucleus_iso.h"
#include "nucleusall.h"
#include "pair_density.h"
#include "paths.h"
#include "provenance.h"
#include "relative_density.h"
#include "spectator_density.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using lca::MeasuredPair;
using lca::PairDensity;
using lca::SpectatorDensity;
using lca::StateSelection;

static std::string cache;

/// The rows of the file that lca::TripletRelativeDensity writes
static std::vector<std::vector<double>> three_nucleon_states(Nucleus& nucleus, options::Settings s, const StateSelection& sel, bool three_body) {
    const std::string dir = cache + "/rel" + sel.tag();
    std::filesystem::create_directory(dir);
    s.qmax = lca::TripletRelativeDensity::QMAX;
    s.grid.kmax = 3.;
    s.grid.kstep = 0.75;
    lca::TripletRelativeDensity(&nucleus, s, 1.).write(dir.c_str(), "test", sel.nA, sel.lA, sel.nB, sel.lB, sel.S, sel.T, nullptr, nullptr, nullptr, true, three_body);
    std::vector<std::vector<double>> rows;
    for (const auto& entry : std::filesystem::directory_iterator(dir)) {
        std::ifstream file(entry.path());
        for (std::string line; std::getline(file, line);) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream numbers(line);
            rows.push_back(std::vector<double>(11));
            for (double& x : rows.back()) numbers >> x;
        }
    }
    CHECK(rows.size() == 5);
    return rows;
}

/// @param sel n, l of the correlated pair and S, T of the measured pair, as in lca::TripletRelativeDensity
static void against_three_nucleon_states(Nucleus& pairs, const StateSelection& sel) {
    const options::Settings s;
    const bool three_body = true;
    const std::vector<std::vector<double>> rows = three_nucleon_states(pairs, s, sel, three_body);
    std::vector<double> ks;
    for (const auto& row : rows) ks.push_back(row[0]);
    NucleusIso nucleus(DATA_MOSH_DIR, cache, 7, 3);
    const lca::RelativeDensity density(nucleus, s, ks, three_body, {sel.nA, sel.lA, sel.nB, sel.lB, -1, -1}, true, {sel.S, sel.T});
    std::array<double, 4 + lca::RelativeDensity::TERMS> largest = {}, worst = {}; // mf, corr, 3b, total and the terms, all pairs
    for (size_t ik = 0; ik < ks.size(); ik++) {
        const auto ALL = PairDensity::ALL;
        std::vector<double> value = {density.get(ALL, PairDensity::MF, ik), density.get(ALL, PairDensity::TWO_BODY, ik), density.three_body(ALL, ik)};
        value.push_back(value[0] + value[1] + value[2]);
        double sum = 0.;
        for (int t = 0; t < lca::RelativeDensity::TERMS; t++) {
            value.push_back(0.);
            for (const auto type : {PairDensity::PP, PairDensity::NN, PairDensity::NP}) value.back() += density.term(type, t, ik);
            sum += value.back();
        }
        CHECK_NEAR(sum, value[1] + value[2], 1e-9 * std::fabs(density.get(ALL, PairDensity::TWO_BODY, 0) + density.three_body(ALL, 0)));
        for (size_t c = 0; c < value.size(); c++) {
            largest[c] = std::max(largest[c], std::fabs(value[c]));
            worst[c] = std::max(worst[c], std::fabs(value[c] - rows[ik][c + 1]));
        }
    }
    std::cout << "[test] 7Li" << sel.describe() << ", maximum and deviation of mf, corr, 3b, total, central ... te/si:";
    for (size_t c = 0; c < worst.size(); c++) std::cout << " " << largest[c] << " " << worst[c] << (c + 1 < worst.size() ? "," : "\n");
    CHECK(largest[2] > 1e-3 && (largest[1] > 1e-3 || (sel.lA == 0 && sel.S == sel.T))); // l = 0 with S = T is not antisymmetric
    for (size_t c = 0; c < worst.size(); c++) CHECK(worst[c] <= 6e-4 * largest[c] + 2e-6); // 4 printed digits; the small terms are cancellations there
}

/// Values of all parts at some points and their integrals, [part or channel]
struct Values {
    std::vector<double> points[3]; ///< pp, nn, np
    std::vector<double> mean_field;
    driver::PairNorms integrals;
};

static Values values(int A, int Z, const options::Settings& s, const StateSelection& sel, const MeasuredPair& measured) {
    NucleusIso nucleus(DATA_MOSH_DIR, cache, A, Z);
    const std::vector<double> ks = {0.3, 1.1, 2.4}, Ps = {0.2, 1.6};
    const PairDensity density(nucleus, s, ks, Ps, 2, sel.with(measured));
    const SpectatorDensity spectator(nucleus, s, 4., sel, false, measured);
    Values v;
    v.integrals = driver::selected_integrals({A, Z, "test"}, s, sel.with(measured));
    double scale = 0.;
    for (double x : v.integrals.channels) scale = std::max(scale, std::fabs(x));
    const SpectatorDensity::Channels norms = spectator.channel_norms();
    if (measured.any()) { // not known from the number of spectators
        v.integrals.three_body.fill(0.);
        for (size_t c = 0; c < norms.size(); c++) v.integrals.three_body[lca::SpectatorChannel::at(int(c)).type()] += norms[c];
    } else for (size_t c = 0; c < norms.size(); c++) CHECK_NEAR(norms[c], v.integrals.channels[c], 2e-6 * scale + 1e-12);
    for (size_t iP = 0; iP < Ps.size(); iP++)
        for (size_t ik = 0; ik < ks.size(); ik++)
            for (int type = 0; type < 3; type++) {
                const PairDensity::Type t = PairDensity::Type(PairDensity::PP + type);
                for (int K = 0; K <= 2; K += 2)
                    for (const auto part : {PairDensity::MF, PairDensity::TWO_BODY}) v.mean_field.push_back(density.get(t, part, K, iP, ik));
                for (double u : {0.1, 0.8}) v.points[type].push_back(spectator.at_angle(t, ks[ik], Ps[iP], u));
            }
    return v;
}

/// The largest deviation of the sum of the selections from the first, relative to the largest value
static double deviation(const std::vector<double>& full, const std::vector<const std::vector<double>*>& parts) {
    double worst = 0., largest = 0.;
    for (size_t i = 0; i < full.size(); i++) {
        double sum = 0.;
        for (const auto* part : parts) sum += (*part)[i];
        largest = std::max(largest, std::fabs(full[i]));
        worst = std::max(worst, std::fabs(sum - full[i]));
    }
    return worst / largest;
}

static void add_up(const std::string& what, const Values& full, const std::vector<Values>& parts, bool interference) {
    const auto compare = [&](auto member) {
        std::vector<const std::vector<double>*> list;
        for (const Values& part : parts) list.push_back(member(part));
        return deviation(*member(full), list);
    };
    const double two = compare([](const Values& v) { return &v.mean_field; });
    double three[3], sum[4] = {};
    for (int type = 0; type < 3; type++) three[type] = compare([type](const Values& v) { return &v.points[type]; });
    for (const Values& part : parts)
        for (int type = 0; type < 3; type++) {
            sum[0] += part.integrals.pairs[type];
            sum[1] += part.integrals.two_body[type];
            sum[2] += part.integrals.three_body[type];
        }
    std::cout << "[test] " << what << ": sum of the selections, deviation mf and corr " << two << ", 3b pp " << three[0] << " nn " << three[1] << " np " << three[2] << std::endl;
    CHECK(two < 1e-12);
    for (double x : three) CHECK(interference ? x > 1e-3 : x < 1e-10);
    const driver::PairNorms& n = full.integrals;
    CHECK_NEAR(sum[0], n.pairs[0] + n.pairs[1] + n.pairs[2], 1e-10 * sum[0]);
    CHECK_NEAR(sum[1], n.two_body[0] + n.two_body[1] + n.two_body[2], 1e-10 * sum[1]);
    CHECK_NEAR(sum[2], n.three_body[0] + n.three_body[1] + n.three_body[2], 2e-6 * sum[2]);
}

int main(int argc, char** argv) {
    const std::string which = argc == 2 ? argv[1] : "";
    if (which != "reference" && which != "measured" && which != "sums") { std::cerr << "usage: test_state_selection reference|measured|sums" << std::endl; return 2; }
    char tmpl[] = "/tmp/lca_selection_XXXXXX";
    cache = mkdtemp(tmpl);
    setenv("LCA_MOSH_DIR", DATA_MOSH_DIR, 1);
    setenv("LCA_CACHE_DIR", cache.c_str(), 1);
    paths::setup();
    provenance::init(argc, argv);

    if (which != "sums") {
        Nucleusall lithium(DATA_MOSH_DIR, cache, 7, 3); // most of the time goes into its three-nucleon states
        // the sets nA lA nB lB S T
        const std::vector<StateSelection> states = {{-1, -1, -1, -1, -1, -1}, {0, 0, 0, 0, -1, -1}, {-1, 1, -1, 1, -1, -1}, {0, -1, 1, 0, -1, -1}};
        // S = 1 for all l is much slower and was checked once (2026-12-24, S,T = 1,0; 1,1 and T = 1); the sums below have it
        const std::vector<StateSelection> measured = {{-1, -1, -1, -1, 0, 0}, {-1, -1, -1, -1, 0, -1}, {-1, 0, -1, 0, 1, 0}, {-1, 0, -1, -1, 0, 0}, {0, 0, -1, -1, 0, 1}};
        for (const StateSelection& sel : which == "reference" ? states : measured) against_three_nucleon_states(lithium, sel);
        std::filesystem::remove_all(cache);
        return test_report();
    }

    const options::Settings vmc{options::Central::VMC, {true, true, true}, 40., 10.};
    for (const std::array<int, 2>& AZ : std::vector<std::array<int, 2>>{{{7, 3}}, {{18, 8}}}) {
        const int A = AZ[0], Z = AZ[1], quanta = A == 7 ? 2 : 4; // largest relative 2n+l
        const auto run = [&](const StateSelection& sel, const MeasuredPair& measured = {}) { return values(A, Z, vmc, sel, measured); };
        const std::string name = A == 7 ? "7Li " : "18O ";
        const Values full = run({});
        // without a selection the number of pairs and the norms of all states
        const driver::PairNorms norms = driver::pair_norms({A, Z, "test"}, vmc);
        for (int type = 0; type < 3; type++) {
            CHECK_NEAR(full.integrals.pairs[type], norms.pairs[type], 1e-10 * A);
            CHECK_NEAR(full.integrals.three_body[type], norms.three_body[type], 1e-10 * A);
        }
        add_up(name + "S", full, {run({-1, -1, -1, -1, 0, -1}), run({-1, -1, -1, -1, 1, -1})}, false);
        add_up(name + "T", full, {run({-1, -1, -1, -1, -1, 0}), run({-1, -1, -1, -1, -1, 1})}, true);
        // of the measured pair: nothing is left over
        add_up(name + "S of the measured pair", full, {run({}, {0, -1}), run({}, {1, -1})}, false);
        add_up(name + "T of the measured pair", full, {run({}, {-1, 0}), run({}, {-1, 1})}, false);
        std::vector<Values> l, nl;
        for (int lA = 0; lA <= quanta; lA++) l.push_back(run({-1, lA, -1, -1, -1, -1}));
        add_up(name + "l of the bra", full, l, false);
        if (A > 7) continue;
        for (int lA = 0; lA <= quanta; lA++)
            for (int lB = 0; lB <= quanta; lB++) nl.push_back(run({-1, lA, -1, lB, -1, -1}));
        add_up(name + "l of bra and ket", full, nl, false);
        const StateSelection triplet{-1, -1, -1, -1, 1, -1};
        const Values mixed = run(triplet, {0, -1}); // correlated pairs with S = 1, measured pairs with S = 0
        add_up(name + "S = 1 of the correlated pair, S of the measured pair", run(triplet), {mixed, run(triplet, {1, -1})}, false);
        for (double x : mixed.mean_field) CHECK(x == 0.);
        CHECK(mixed.integrals.pairs[2] == 0. && mixed.integrals.three_body[2] > 0.1);
        add_up(name + "S and T of the measured pair", run({}, {1, -1}), {run({}, {1, 0}), run({}, {1, 1})}, false);
        // bra and ket interchanged: the same
        const Values ab = run({0, 0, 1, 0, -1, -1}), ba = run({1, 0, 0, 0, -1, -1});
        CHECK(deviation(ab.points[2], {&ba.points[2]}) < 1e-13 && deviation(ab.mean_field, {&ba.mean_field}) < 1e-13);
    }
    std::filesystem::remove_all(cache);
    return test_report();
}
