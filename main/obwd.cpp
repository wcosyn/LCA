#include "wigner_iso_ob3.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include <string>
#include <cstdlib>
#include <cassert>
#include <sstream>
#include "threej.h"
#include "cliargs.h"
#include "provenance.h"


void ob(std::string name, NucleusIso *nuc, bool hard, double a, double b){

    int N=nuc->getA()-nuc->getZ();
    norm_iso_ob no(nuc,IsoMatrixElement(double(nuc->getZ())*(nuc->getZ()-1)/(nuc->getA()*(nuc->getA()-1)),double(N)*(N-1)/(nuc->getA()*(nuc->getA()-1)),
            double(N)*nuc->getZ()/(nuc->getA()*(nuc->getA()-1)),double(N)*nuc->getZ()/(nuc->getA()*(nuc->getA()-1))),
            a,b, hard, true,true, true);
    norm_iso_ob::norm_ob_params nob= {-1, -1, -1, -1}; // nA,lA,nB,lB
    IsoMatrixElement norm_mf  = no.sum_me_coefs( &nob );
    IsoMatrixElement norm_corr= no.sum_me_corr( &nob );
    IsoMatrixElement norm_all = norm_mf+norm_corr;

    wigner_iso_ob3 dob3(nuc,norm_all,a,b,hard,true,true,true,10); // nuc, central,tensor,nucl,norm,qmax (default=7)
    /* qmax is the maximum value of q in the sum in Eq. D.37 in Maartens thesis
     * note that this equation is incorrect/incomplete, see manual
     */
    double mf,corr;
    dob3.write(".",name,mf,corr,-1,-1,-1,-1); // outputdir, outputname, nA,lA,nB,lB,t,mean field integral,corr integral
}

int main(int argc,char* argv[]){
    const std::string usage = "obwd A Z name hard(1|hard|hardcore)|soft(0|soft|vmc) [a=45 b=25]\n"
        "       (run from a directory such that ../data/mosh resolves; output is written to the current directory)";
    int A, Z; bool hard; double a = 45., b = 25.;
    std::string nucl_name;
    try {
        cli::check_argc(argc, 4, 6);
        if (argc == 6) throw cli::Error("give either both a and b or neither");
        A = cli::parse_int(argv[1], "A", 1, 300);
        Z = cli::parse_int(argv[2], "Z", 0, 300);
        cli::check_nucleus(A, Z);
        nucl_name = cli::check_name(argv[3]);
        hard = cli::parse_hard(argv[4]);
        if (argc == 7) { a = cli::parse_double(argv[5], "a", 1e-6, 1e3); b = cli::parse_double(argv[6], "b", 0., 1e3); }
        cli::check_data_dir();
    } catch (cli::Error& e) { cli::fail(e, usage); }
    provenance::init(argc, argv);
    provenance::set("A", A); provenance::set("Z", Z); provenance::set("name", nucl_name);
    provenance::set("central correlation", hard ? "hard-core (hard=1)" : "VMC (hard=0)");
    provenance::set("a", a); provenance::set("b", b); // hbar omega = a A^-1/3 - b A^-2/3 [MeV]

    NucleusIso nuc("../data/mosh","../data/mosh",A,Z);   // inputdir,resultdir,A,Z
    ob(nucl_name,&nuc,hard,a,b);
}
