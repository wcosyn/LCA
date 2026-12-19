#include "density_ob3.h"
#include "density_iso_ob3.h"
#include "nucleusall.h"
#include "nucleusnp.h"
#include "nucleuspp.h"
#include "nucleusnn.h"
#include "nucleus_iso.h"
#include "norm_ob.h"
#include "norm_iso_ob.h"
#include <string>
#include <cstdlib>
#include <cassert>
#include <sstream>
#include "threej.h"
#include "cliargs.h"
#include "provenance.h"




void ob(int A,int Z,std::string name, int isospin, Nucleus *nuc){


    //NucleusPP  nuc("../data/mosh","../data/mosh",A,Z); // idem
    // NucleusNP  nuc("../data/mosh","../data/mosh",A,Z); // idem
    // NucleusNN  nuc("../data/mosh","../data/mosh",A,Z); // idem

    Nucleusall nucall("../data/mosh","../data/mosh",A,Z);
    norm_ob no(&nucall);
    norm_ob::norm_ob_params nob= {-1, -1, -1, -1, 0}; // nA,lA,nB,lB,t
    double norm_mf  = no.sum_me_pairs( &nob );
    double norm_corr= no.sum_me_corr( &nob );
    double norm_all = norm_mf+norm_corr;

    density_ob3 dob3(nuc,true,true,true,norm_all,10); // nuc, central,tensor,nucl,norm,qmax (default=7)
    /* qmax is the maximum value of q in the sum in Eq. D.37 in Maartens thesis
     * note that this equation is incorrect/incomplete, see manual
     */
    double mf,corr;
    dob3.write(".",name.c_str(),-1,-1,-1,-1, isospin,&mf,&corr); // outputdir, outputname, nA,lA,nB,lB,t,mean field integral,corr integral
}

void ob(std::string name, std::string outputdir ,NucleusIso *nuc, const bool hard, double a, double b){


    //NucleusPP  nuc("../data/mosh","../data/mosh",A,Z); // idem
    // NucleusNP  nuc("../data/mosh","../data/mosh",A,Z); // idem
    // NucleusNN  nuc("../data/mosh","../data/mosh",A,Z); // idem

    // NucleusIso nucall("../data/mosh","../data/mosh",A,Z);
    int N=nuc->getA()-nuc->getZ();
    norm_iso_ob no(nuc,IsoMatrixElement((nuc->getZ()>1? double(nuc->getZ())*(nuc->getZ()-1)/(nuc->getA()*(nuc->getA()-1)):1),(N>1? double(N)*(N-1)/(nuc->getA()*(nuc->getA()-1)):1),
            double(N)*nuc->getZ()/(nuc->getA()*(nuc->getA()-1)),double(N)*nuc->getZ()/(nuc->getA()*(nuc->getA()-1))),a,b,hard,true,true,true);
    norm_iso_ob::norm_ob_params nob= {-1, -1, -1, -1}; // nA,lA,nB,lB,t
    IsoMatrixElement norm_mf  = no.sum_me_coefs( &nob );
    IsoMatrixElement norm_corr= no.sum_me_corr( &nob );
    IsoMatrixElement norm_all = norm_mf+norm_corr;

    density_iso_ob3 dob3(nuc,norm_all,a,b,hard,true,true,true,10); // nuc, central,tensor,nucl,norm,qmax (default=7)
    /* qmax is the maximum value of q in the sum in Eq. D.37 in Maartens thesis
     * note that this equation is incorrect/incomplete, see manual
     */
    double mf,corr;
    dob3.write(outputdir,name,mf,corr,-1,-1,-1,-1,hard); // outputdir, outputname, nA,lA,nB,lB,t,mean field integral,corr integral
}

int main(int argc,char* argv[]){
    const std::string usage = "obmd A Z name p|n|all pp|nn|np|pn|all|iso hard(1|hard|hardcore)|soft(0|soft|vmc) outputdir [a=45 b=25]\n"
        "       (run from a directory such that ../data/mosh resolves; p|n|all only matters for the legacy pair-based modes)";
    int A, Z, nucl; bool hard; double a = 45., b = 25.;
    std::string isospin, pairs, nucl_name, outputdir;
    try {
        cli::check_argc(argc, 7, 9);
        if (argc == 9) throw cli::Error("give either both a and b or neither");
        A = cli::parse_int(argv[1], "A", 1, 300);
        Z = cli::parse_int(argv[2], "Z", 0, 300);
        cli::check_nucleus(A, Z);
        nucl_name = cli::check_name(argv[3]);
        isospin = argv[4];
        nucl = cli::parse_choice(isospin, "nucleon type (4th argument)", {"n", "all", "p"}) - 1; // p=1, all=0, n=-1
        pairs = argv[5];
        cli::parse_choice(pairs, "pair type (5th argument)", {"pp", "nn", "np", "pn", "all", "iso"});
        hard = cli::parse_hard(argv[6]);
        outputdir = argv[7];
        if (argc == 10) { a = cli::parse_double(argv[8], "a", 1e-6, 1e3); b = cli::parse_double(argv[9], "b", 0., 1e3); }
        cli::check_dir(outputdir, "output directory");
        cli::check_data_dir();
    } catch (cli::Error& e) { cli::fail(e, usage); }
    provenance::init(argc, argv);
    provenance::set("A", A); provenance::set("Z", Z); provenance::set("name", nucl_name);
    provenance::set("nucleon type", isospin); provenance::set("pair type", pairs);
    provenance::set("central correlation", hard ? "hard-core (hard=1)" : "VMC (hard=0)");
    provenance::set("a", a); provenance::set("b", b); // hbar omega = a A^-1/3 - b A^-2/3 [MeV]
    provenance::set("output directory", outputdir);

    if(!pairs.compare("all")&&!isospin.compare("all")){
        NucleusPP  nucpp("../data/mosh","../data/mosh",A,Z); // idem
        NucleusNP  nucnp("../data/mosh","../data/mosh",A,Z); // idem
        NucleusNN  nucnn("../data/mosh","../data/mosh",A,Z); // idem

        Nucleusall nucall("../data/mosh","../data/mosh",A,Z);

        norm_ob no(&nucall);
        norm_ob::norm_ob_params nob= {-1, -1, -1, -1, 0}; // nA,lA,nB,lB,t
        double norm_mf  = no.sum_me_pairs( &nob );
        double norm_corr= no.sum_me_corr( &nob );
        std::cout << "all all " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;
        nob.t=-1;
        norm_mf  = no.sum_me_pairs( &nob );
        norm_corr= no.sum_me_corr( &nob );
        std::cout << "all n " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;
        nob.t=1;
        norm_mf  = no.sum_me_pairs( &nob );
        norm_corr= no.sum_me_corr( &nob );
        std::cout << "all p " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;
        
        norm_ob nopp(&nucpp);
        nob.t=0;
        norm_mf  = nopp.sum_me_pairs( &nob );
        norm_corr= nopp.sum_me_corr( &nob );
        std::cout << "pp all " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;
        nob.t=-1;
        norm_mf  = nopp.sum_me_pairs( &nob );
        norm_corr= nopp.sum_me_corr( &nob );
        std::cout << "pp n " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;
        nob.t=1;
        norm_mf  = nopp.sum_me_pairs( &nob );
        norm_corr= nopp.sum_me_corr( &nob );
        std::cout << "pp p " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;

        norm_ob nonn(&nucnn);
        nob.t=0;
        norm_mf  = nonn.sum_me_pairs( &nob );
        norm_corr= nonn.sum_me_corr( &nob );
        std::cout << "nn all " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;
        nob.t=-1;
        norm_mf  = nonn.sum_me_pairs( &nob );
        norm_corr= nonn.sum_me_corr( &nob );
        std::cout << "nn n " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;
        nob.t=1;
        norm_mf  = nonn.sum_me_pairs( &nob );
        norm_corr= nonn.sum_me_corr( &nob );
        std::cout << "nn p " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;

        norm_ob nonp(&nucnp);
        nob.t=0;
        norm_mf  = nonp.sum_me_pairs( &nob );
        norm_corr= nonp.sum_me_corr( &nob );
        std::cout << "np all " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;
        nob.t=-1;
        norm_mf  = nonp.sum_me_pairs( &nob );
        norm_corr= nonp.sum_me_corr( &nob );
        std::cout << "np n " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;
        nob.t=1;
        norm_mf  = nonp.sum_me_pairs( &nob );
        norm_corr= nonp.sum_me_corr( &nob );
        std::cout << "np p " << norm_mf << " " << norm_corr << " " << norm_mf+norm_corr <<std::endl;
    }

    // the inputdir and resultdir are only used for storage of the moshinskybrackets, always, everywhere
    if(!pairs.compare("all")){
        Nucleusall nuc("../data/mosh","../data/mosh",A,Z);   // inputdir,resultdir,A,Z
        ob( A, Z, nucl_name,nucl, &nuc);
    }
    else if(!pairs.compare("pp")){
        NucleusPP nuc("../data/mosh","../data/mosh",A,Z);   // inputdir,resultdir,A,Z
        ob( A, Z, nucl_name,nucl, &nuc);
    }
    else if(!pairs.compare("nn")){
        NucleusNN nuc("../data/mosh","../data/mosh",A,Z);   // inputdir,resultdir,A,Z
        ob( A, Z, nucl_name,nucl, &nuc);
    }
    else if(!pairs.compare("np")||!pairs.compare("pn")){
        NucleusNP nuc("../data/mosh","../data/mosh",A,Z);   // inputdir,resultdir,A,Z
        ob( A, Z, nucl_name,nucl, &nuc);
    }
    else if(!pairs.compare("iso")){
        NucleusIso nuc("../data/mosh","../data/mosh",A,Z);   // inputdir,resultdir,A,Z
        ob(nucl_name,outputdir,&nuc,hard,a,b);
    }
}
