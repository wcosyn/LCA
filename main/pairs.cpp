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

    int A=atoi(argv[1]);
    int Z=atoi(argv[2]);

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