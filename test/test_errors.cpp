// Test: the library reports errors with lca::Error (include/lca_error.h) instead of exit().
//  - IsoMatrixElement::getValue with an invalid index, WSWF on a missing file, open_out in a missing directory throw;
//  - close_out detects a failed write (/dev/full, Linux);
//  - `test_errors uncaught`: an uncaught lca::Error ends the program with "[Error] <message>" and status 1 (ctest checks the text).
#include "check.h"
#include "isomatrixelement.h"
#include "lca_error.h"
#include "log.h"
#include "wswf.h"
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <sys/stat.h>

template <class F> static std::string message(F f) {
    try { f(); } catch (const lca::Error& e) { return e.what(); }
    return "";
}

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "uncaught") {
        lca::logger::init(argc, argv);
        throw lca::Error("boom from the library");
    }
    CHECK(message([] { IsoMatrixElement m(1., 2., 3., 4.); m.getValue(99); }).find("getValue") != std::string::npos);
    CHECK(message([] { WSWF w("/nonexistent/dir/file.dat"); }).find("could not be opened") != std::string::npos);
    CHECK(message([] { std::ofstream f; lca::open_out(f, "/nonexistent/dir/out.dat"); }).find("/nonexistent/dir/out.dat") != std::string::npos);
    { // a file that can be written is fine
        const std::string p = "/tmp/test_errors_out.dat";
        std::ofstream f; lca::open_out(f, p); f << "x\n"; lca::close_out(f, p);
        std::ifstream in(p.c_str()); std::string l; std::getline(in, l); CHECK(l == "x");
        std::remove(p.c_str());
    }
    struct stat st;
    if (stat("/dev/full", &st) == 0) { // writes to /dev/full fail with ENOSPC
        const std::string msg = message([] { std::ofstream f; lca::open_out(f, "/dev/full"); for (int i = 0; i < 10000; i++) f << "0123456789"; lca::close_out(f, "/dev/full"); });
        CHECK(msg.find("failed") != std::string::npos);
    }
    return test_report();
}
