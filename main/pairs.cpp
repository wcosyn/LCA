#include "cliargs.h"
#include "driver.h"
#include "log.h"
#include "provenance.h"
#include "paths.h"
#include "nucleusall.h"
#include "nucleusnp.h"
#include "nucleuspp.h"
#include "nucleusnn.h"
#include <string>
#include <cstdlib>
#include <cassert>
#include <sstream>
#include "threej.h"

int main(int argc,char* argv[]){
    driver::start(argc, argv);

    int A, Z;
    driver::parse_or_fail("pairs A Z   (run from a directory with ../data/mosh and ../results, or set LCA_MOSH_DIR, LCA_CACHE_DIR, LCA_RESULTS_DIR)", [&] {
        cli::check_argc(argc, 2, 2);
        A = cli::parse_int(argv[1], "A", 1, 300);
        Z = cli::parse_int(argv[2], "Z", 0, 300);
        cli::check_nucleus(A, Z);
        cli::check_data_dir();
        cli::check_dir(paths::results_dir(), "results directory", "the tables of pairs are written there");
    });
    provenance::init(argc, argv);
    provenance::set("A", A); provenance::set("Z", Z);
    paths::setup();

    NucleusPP  nucpp(paths::cache_dir(),paths::results_dir(),A,Z); // idem
    NucleusNP  nucnp(paths::cache_dir(),paths::results_dir(),A,Z); // idem
    NucleusNN  nucnn(paths::cache_dir(),paths::results_dir(),A,Z); // idem

    Nucleusall nucall(paths::cache_dir(),paths::results_dir(),A,Z);

    nucpp.printPairs();
    nucnp.printPairs();
    nucnn.printPairs();
    nucall.printPairs();

    nucpp.printPairsPerShell();
    nucnp.printPairsPerShell();
    nucnn.printPairsPerShell();
    nucall.printPairsPerShell();

    return 0;
}