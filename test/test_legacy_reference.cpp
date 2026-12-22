// Test: norm, r^2 and kinetic energy of the iso operators (norm_iso_ob, rms_iso_ob, kinenergy_iso_ob) against stored values of the former
// pair-based operators (norm_ob, rms_ob, kinenergy_ob), which were written separately and are removed now: test/reference/legacy_operators.txt.
// 4He to 27Al, pp, nn and np pairs and all of them, every combination of the correlation operators, mean field and correlated part.
// The np value is the sum of proton and neutron, in which the T = 0 <-> 1 terms (R.r, P.p) cancel; rms_ob had no R.r term. The split of the np
// channel is tested elsewhere (test_obwd_corr, test_kinenergy_iso).
#include "check.h"
#include "kinenergy_iso_ob.h"
#include "norm_iso_ob.h"
#include "nucleus_iso.h"
#include "options.h"
#include "rms_iso_ob.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif
#ifndef REFERENCE_DIR
#error "REFERENCE_DIR must point at test/reference"
#endif

/// Sum of the channels of a pair type
static double select(const IsoMatrixElement& x, const std::string& pairs) {
    if (pairs == "pp") return x.getValue(0);
    if (pairs == "nn") return x.getValue(1);
    if (pairs == "np") return x.getValue(2) + x.getValue(3);
    return x.getValue(0) + x.getValue(1) + x.getValue(2) + x.getValue(3);
}

int main() {
    std::ifstream in(std::string(REFERENCE_DIR) + "/legacy_operators.txt");
    CHECK(bool(in));
    std::unique_ptr<NucleusIso> nucleus;
    int A_now = 0, Z_now = 0, rows = 0;
    std::string line;
    double worst[3] = {0., 0., 0.};
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream s(line);
        int A, Z;
        std::string pairs, ctv;
        double ref[6];
        s >> A >> Z >> pairs >> ctv;
        for (double& x : ref) s >> x;
        CHECK(bool(s) && ctv.size() == 3);
        if (A != A_now || Z != Z_now) {
            nucleus = std::make_unique<NucleusIso>(DATA_MOSH_DIR, "/tmp", A, Z);
            A_now = A;
            Z_now = Z;
        }
        options::Settings settings;
        settings.corr.central = ctv[0] == '1';
        settings.corr.tensor = ctv[1] == '1';
        settings.corr.spinisospin = ctv[2] == '1';
        const IsoMatrixElement one(1., 1., 1., 1.);
        norm_iso_ob norm(nucleus.get(), one, settings);
        rms_iso_ob rms(nucleus.get(), one, settings);
        kinenergy_iso_ob kin(nucleus.get(), one, settings);
        norm_iso_ob::norm_ob_params pn = {-1, -1, -1, -1};
        rms_iso_ob::rms_ob_params pr = {-1, -1, -1, -1};
        kinenergy_iso_ob::kin_ob_params pk = {-1, -1, -1, -1};
        const double val[6] = {select(norm.sum_me_coefs(&pn), pairs), select(norm.sum_me_corr(&pn), pairs), select(rms.sum_me_coefs(&pr), pairs),
                               select(rms.sum_me_corr(&pr), pairs), select(kin.sum_me_coefs(&pk), pairs), select(kin.sum_me_corr(&pk), pairs)};
        for (int i = 0; i < 6; i++) {
            // relative deviation; relative to the mean field where the correlated part vanishes (tensor operator on the pp and nn pairs of 4He)
            const double deviation = std::fabs(val[i] - ref[i]) / std::fabs(ref[i] != 0. ? ref[i] : ref[i - 1]);
            worst[i / 2] = std::max(worst[i / 2], deviation);
            CHECK(deviation < 1e-9);
            if (deviation > 1e-9) std::cout << line.substr(0, 14) << " " << i << " " << val[i] << " " << ref[i] << " " << deviation << std::endl;
        }
        rows++;
    }
    CHECK(rows == 196);
    std::cout << "[test] largest relative deviation: norm " << worst[0] << ", r^2 " << worst[1] << ", T " << worst[2] << std::endl;
    return test_report();
}
