#ifndef WSNUCLEUSNP_H
#define WSNUCLEUSNP_H
#include "wsnucleus.h"
#include <vector>

class WSNucleusNP : public WSNucleus
{
public:
    WSNucleusNP( char* inputdir, char* wsexp_inputdir, char* outputdir, int A, int Z ) : WSNucleus( inputdir, wsexp_inputdir, outputdir, A, Z ) { };
    void n1_p( char* name, double pmin, double pmax );
private:
    int getT1() override {
        return -1;
    };
    int getT2() override {
        return 1;
    };
    std::vector < Shell* >* getShells1() override {
        return &Shell::shellsN;
    };
    std::vector < Shell* >* getShells2() override {
        return &Shell::shellsP;
    };
    int getA1() override {
        return N;
    };
    int getA2() override {
        return Z;
    };
};

#endif // WSNUCLEUSPP_H
