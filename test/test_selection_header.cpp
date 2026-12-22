// Test: header lines "# nAlA" and "# nBlB" of the obmd / obwd files for a selection with (nA, lA) different from (nB, lB)
// (nBlB used to print nA and lA; without a selection both are -1-1). 4He, output goes to a temporary directory.
#include "check.h"
#include "nucleus_iso.h"
#include "nucleusall.h"
#include "density_iso_ob3.h"
#include "wigner_iso_ob3.h"
#include "density_ob3.h"
#include "options.h"
#include <filesystem>
#include <fstream>
#include <string>
#include <cstdlib>

#ifndef DATA_MOSH_DIR
#error "DATA_MOSH_DIR must point at data/mosh"
#endif

namespace fs = std::filesystem;

/// Checks the two header lines of all files in dir (expected number: files) and removes them
static void check_headers(const fs::path& dir, int files) {
    int found = 0;
    for (const fs::directory_entry& entry : fs::directory_iterator(dir)) {
        std::ifstream in(entry.path());
        std::string line, a, b;
        while (std::getline(in, line)) {
            if (line.rfind("# nAlA = ", 0) == 0) a = line.substr(9);
            if (line.rfind("# nBlB = ", 0) == 0) b = line.substr(9);
        }
        CHECK(a == "00");
        CHECK(b == "12");
        found++;
        fs::remove(entry.path());
    }
    CHECK(found == files);
}

int main() {
    char name[] = "/tmp/lca_selection_XXXXXX";
    const char* made = mkdtemp(name);
    CHECK(made != nullptr);
    if (!made) return test_report();
    const std::string dir = made;
    double intmf = 0., intcorr = 0.;
    {
        NucleusIso nucleus(DATA_MOSH_DIR, dir, 4, 2);
        const IsoMatrixElement norm(1., 1., 1., 1.);
        const options::Settings settings;
        density_iso_ob3(&nucleus, norm, settings).write(dir, "He4", intmf, intcorr, 0, 0, 1, 2);
        check_headers(dir, 7);
        wigner_iso_ob3(&nucleus, norm, settings).write(dir, "He4", intmf, intcorr, 0, 0, 1, 2);
        check_headers(dir, 7);
    }
    {
        Nucleusall nucleus(DATA_MOSH_DIR, dir, 4, 2);
        density_ob3(&nucleus, true, true, true, 1., 10).write(dir.c_str(), "He4", 0, 0, 1, 2, 0, &intmf, &intcorr);
        check_headers(dir, 1);
    }
    fs::remove_all(dir);
    return test_report();
}
