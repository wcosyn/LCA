// Test of the Moshinsky cache files (RecMosh::writeToFile / loadFile, format version 2, or 3 from 12 quanta on):
//  - a run writes `#recmosh 2 <code>` files atomically (no .tmp file left) with 17 significant digits (exact round trip),
//  - a later run reads them back (identical value, also checked with a sentinel that cannot be recomputed),
//  - a file with a malformed row, the wrong quantum numbers or a non-finite value is ignored and the bracket recomputed,
//  - every directory has its own objects,
//  - a legacy file (bare code header, 7 digits) is still accepted.
// RecMosh writes its files when the static map is destroyed, so every phase runs in a forked child that exits normally.
#include "check.h"
#include "recmosh.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <fstream>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

/// run `fn` in a child process that exits normally (static destructors run); returns its exit status
template <class F> static int in_child(F fn) {
    fflush(stdout);
    pid_t pid = fork();
    if (pid == 0) { int rc = fn(); exit(rc); }
    int st = 0;
    waitpid(pid, &st, 0);
    return WIFEXITED(st) ? WEXITSTATUS(st) : 99;
}

static void write_file(const std::string& f, const std::string& text) { std::ofstream o(f.c_str()); o << text; }

int main() {
    char tmpl[] = "/tmp/recmosh_cacheXXXXXX";
    const std::string dir = mkdtemp(tmpl);
    const std::string f1111 = dir + "/recmosh1111.dat";

    // phase 1: compute from scratch, the file is written on exit; keep the in-memory values for comparison
    int rc = in_child([&]() {
        RecMosh& r = RecMosh::createRecMosh(1, 1, 1, 1, dir);
        std::ofstream ref((dir + "/ref.txt").c_str());
        ref.precision(17);
        ref << r.getCoefficient(0, 1, 2, 1, 2) << " " << r.getCoefficient(1, 1, 1, 1, 0) << std::endl;
        return 0;
    });
    CHECK(rc == 0);
    std::ifstream in(f1111.c_str());
    CHECK(in.good());
    std::string header;
    std::getline(in, header);
    CHECK(header == "#recmosh 2 1111");
    double v1 = 0, v2 = 0;
    { std::ifstream ref((dir + "/ref.txt").c_str()); ref >> v1 >> v2; }
    int key; double val; int rows = 0; bool found = false;
    while (in >> key >> val) {
        rows++;
        if (std::fabs(val - v1) == 0) found = true; // exact round trip of a written value (bit identical)
    }
    CHECK(rows > 0);
    CHECK(found);
    // no temporary file is left behind
    int tmpfiles = 0;
    if (DIR* d = opendir(dir.c_str())) {
        while (dirent* e = readdir(d)) if (std::string(e->d_name).find(".tmp") != std::string::npos) tmpfiles++;
        closedir(d);
    }
    CHECK(tmpfiles == 0);

    // phase 2: reading the file back gives the same values (loaded, not recomputed: sentinel in the file for a bracket)
    rc = in_child([&]() {
        RecMosh& r = RecMosh::createRecMosh(1, 1, 1, 1, dir);
        return (r.getCoefficient(0, 1, 2, 1, 2) == v1 && r.getCoefficient(1, 1, 1, 1, 0) == v2) ? 0 : 1;
    });
    CHECK(rc == 0);

    // phase 3: invalid files are ignored and the bracket is recomputed (<0 0 0 0|0 0 0 0> = 1); a valid one with a sentinel is used
    struct Case { const char* name; const char* text; double expect; };
    const Case cases[] = {
        {"sentinel_ok_v2", "#recmosh 2 0\n0 0.5\n", 0.5},
        {"legacy_ok", "0\n           0   5.000000e-01\n", 0.5},
        {"wrong_code", "#recmosh 2 5\n0 0.5\n", 1.0},
        {"wrong_version", "#recmosh 9 0\n0 0.5\n", 1.0},
        {"truncated_row", "#recmosh 2 0\n0 \n", 1.0},
        {"garbage", "#recmosh 2 0\n0 abc\n", 1.0},
        {"nonfinite", "#recmosh 2 0\n0 nan\n", 1.0},
        {"empty", "", 1.0},
    };
    for (const Case& c : cases) {
        const std::string sub = dir + "/" + c.name;
        mkdir(sub.c_str(), 0777);
        write_file(sub + "/recmosh0000.dat", c.text);
        const double expect = c.expect;
        rc = in_child([&]() {
            RecMosh& r = RecMosh::createRecMosh(0, 0, 0, 0, sub);
            return std::fabs(r.getCoefficient(0, 0, 0, 0, 0) - expect) < 1e-14 ? 0 : 1;
        });
        if (rc != 0) std::printf("case %s failed\n", c.name);
        CHECK(rc == 0);
    }
    // two directories in one process: every one has its own values, with or without a slash at the end
    rc = in_child([&]() {
        RecMosh &one = RecMosh::createRecMosh(0, 0, 0, 0, dir + "/sentinel_ok_v2"), &two = RecMosh::createRecMosh(0, 0, 0, 0, dir + "/wrong_code"), &again = RecMosh::createRecMosh(0, 0, 0, 0, dir + "/sentinel_ok_v2/");
        return one.getCoefficient(0, 0, 0, 0, 0) == 0.5 && std::fabs(two.getCoefficient(0, 0, 0, 0, 0) - 1.) < 1e-14 && &one == &again ? 0 : 1;
    });
    CHECK(rc == 0);
    // from 12 quanta on: version 3 with other keys, files of version 2 (ambiguous keys) are not used
    const std::string high = dir + "/recmosh0606.dat";
    write_file(high, "#recmosh 2 606\n1320 0.5\n101100 0.5\n");
    rc = in_child([&]() {
        RecMosh& r = RecMosh::createRecMosh(0, 6, 0, 6, dir);
        const double a = r.getCoefficient(0, 10, 1, 0, 10), b = r.getCoefficient(1, 0, 0, 10, 10);
        return std::fabs(a - b) < 1e-14 && std::fabs(a + 0.29284798647390103) < 1e-14 ? 0 : 1; // (-1)^(l1+Lambda) = 1
    });
    CHECK(rc == 0);
    std::getline(std::ifstream(high.c_str()) >> std::ws, header);
    CHECK(header == "#recmosh 3 606");
    const std::string cmd = "rm -rf " + dir;
    if (std::system(cmd.c_str()) != 0) return 1;
    return test_report();
}
