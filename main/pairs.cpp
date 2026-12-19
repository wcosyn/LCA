#include "cliargs.h"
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

    int A, Z;
    try {
        cli::check_argc(argc, 2, 2);
        A = cli::parse_int(argv[1], "A", 1, 300);
        Z = cli::parse_int(argv[2], "Z", 0, 300);
        cli::check_nucleus(A, Z);
        cli::check_data_dir();
        cli::check_dir("../results", "results directory", "Moshinsky files are written there");
    } catch (cli::Error& e) { cli::fail(e, "pairs A Z   (run from a directory with ../data/mosh and ../results)"); }

    NucleusPP  nucpp("../data/mosh","../results",A,Z); // idem
    NucleusNP  nucnp("../data/mosh","../results",A,Z); // idem
    NucleusNN  nucnn("../data/mosh","../results",A,Z); // idem

    Nucleusall nucall("../data/mosh","../results",A,Z);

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