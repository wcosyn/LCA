#ifndef WSNUCLEUSPP_H
#define WSNUCLEUSPP_H
#include "wsnucleus.h"

class WSNucleusPP : public WSNucleus
{
public:
    WSNucleusPP( char* inputdir, char* wsexp_inputdir, char* outputdir, int A, int Z ) : WSNucleus( inputdir, wsexp_inputdir, outputdir, A, Z ) { };
private:
    int getT1() override {
        return 1;
    };
    int getT2() override {
        return 1;
    };
    std::vector < Shell* >* getShells1() override {
        return &Shell::shellsP;
    };
    std::vector < Shell* >* getShells2() override {
        return &Shell::shellsP;
    };
    int getA1() override {
        return Z;
    };
    int getA2() override {
        return Z;
    };
};

#endif // WSNUCLEUSPP_H
