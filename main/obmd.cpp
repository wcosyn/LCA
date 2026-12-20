#include "density_ob3.h"
#include "log.h"
#include "paths.h"
#include "integration_params.h"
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


    //NucleusPP  nuc(paths::cache_dir(),paths::cache_dir(),A,Z); // idem
    // NucleusNP  nuc(paths::cache_dir(),paths::cache_dir(),A,Z); // idem
    // NucleusNN  nuc(paths::cache_dir(),paths::cache_dir(),A,Z); // idem

    Nucleusall nucall(paths::cache_dir(),paths::cache_dir(),A,Z);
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

void ob(std::string name, std::string outputdir ,NucleusIso *nuc, const bool hard, double a, double b, const options::Correlations& cor, int qmax){


    //NucleusPP  nuc(paths::cache_dir(),paths::cache_dir(),A,Z); // idem
    // NucleusNP  nuc(paths::cache_dir(),paths::cache_dir(),A,Z); // idem
    // NucleusNN  nuc(paths::cache_dir(),paths::cache_dir(),A,Z); // idem

    // NucleusIso nucall(paths::cache_dir(),paths::cache_dir(),A,Z);
    int N=nuc->getA()-nuc->getZ();
    norm_iso_ob no(nuc,IsoMatrixElement((nuc->getZ()>1? double(nuc->getZ())*(nuc->getZ()-1)/(nuc->getA()*(nuc->getA()-1)):1),(N>1? double(N)*(N-1)/(nuc->getA()*(nuc->getA()-1)):1),
            double(N)*nuc->getZ()/(nuc->getA()*(nuc->getA()-1)),double(N)*nuc->getZ()/(nuc->getA()*(nuc->getA()-1))),a,b,hard,cor.central,cor.tensor,cor.spinisospin);
    norm_iso_ob::norm_ob_params nob= {-1, -1, -1, -1}; // nA,lA,nB,lB,t
    IsoMatrixElement norm_mf  = no.sum_me_coefs( &nob );
    IsoMatrixElement norm_corr= no.sum_me_corr( &nob );
    IsoMatrixElement norm_all = norm_mf+norm_corr;

    density_iso_ob3 dob3(nuc,norm_all,a,b,hard,cor.central,cor.tensor,cor.spinisospin,qmax); // nuc, central,tensor,nucl,norm,qmax (default=7)
    /* qmax is the maximum value of q in the sum in Eq. D.37 in Maartens thesis
     * note that this equation is incorrect/incomplete, see manual
     */
    double mf,corr;
    dob3.write(outputdir,name,mf,corr,-1,-1,-1,-1,hard); // outputdir, outputname, nA,lA,nB,lB,t,mean field integral,corr integral
}

int main(int argc,char* argv[]){
    provenance::handle_version(argc, argv);
    lca::logger::init(argc, argv);
    const std::string usage = "obmd A Z name p|n|all pp|nn|np|pn|all|iso hardcore|vmc outputdir [a=45] [b=25] [qmax=10] [correlations=all|central,tensor,spinisospin]\n"
        "       (hardcore|vmc may also be written hard|soft or 1|0; legacy: two numbers `a b` instead of the key=value options;\n"
        "        run from a directory such that ../data/mosh resolves; p|n|all only matters for the legacy pair-based modes;\n"
        "        correlations other than all are only implemented for the iso mode)";
    int A, Z, nucl; bool hard; double a, b; cli::RunOptions run; options::Central central;
    std::string isospin, pairs, nucl_name, outputdir;
    try {
        cli::check_argc(argc, 7, 11);
        A = cli::parse_int(argv[1], "A", 1, 300);
        Z = cli::parse_int(argv[2], "Z", 0, 300);
        cli::check_nucleus(A, Z);
        nucl_name = cli::check_name(argv[3]);
        isospin = argv[4];
        nucl = cli::parse_choice(isospin, "nucleon type (4th argument)", {"n", "all", "p"}) - 1; // p=1, all=0, n=-1
        pairs = argv[5];
        cli::parse_choice(pairs, "pair type (5th argument)", {"pp", "nn", "np", "pn", "all", "iso"});
        central = cli::parse_central(argv[6]); hard = options::is_hard(central);
        outputdir = argv[7];
        run = cli::parse_run_options(argv, 8, argc); a = run.a; b = run.b;
        if (pairs != "iso" && !(run.corr.central && run.corr.tensor && run.corr.spinisospin)) throw cli::Error("correlations= is only implemented for the iso mode");
        cli::check_dir(outputdir, "output directory");
        cli::check_data_dir();
    } catch (cli::Error& e) { cli::fail(e, usage); }
    provenance::init(argc, argv);
    paths::setup();
    provenance::set("A", A); provenance::set("Z", Z); provenance::set("name", nucl_name);
    provenance::set("nucleon type", isospin); provenance::set("pair type", pairs);
    provenance::set("central correlation function", options::name(central));
    provenance::set("correlations", options::describe(run.corr, options::name(central)));
    provenance::set("a", a); provenance::set("b", b); // hbar omega = a A^-1/3 - b A^-2/3 [MeV]
    provenance::set("qmax", run.qmax);
    provenance::set("radial integral", integration::describe(integration::obmd_radial) + ", upper limit " + std::to_string(integration::radial_upper) + "/sqrt(nu)");
    provenance::set("correlation function integrals", integration::describe(integration::cf_hankel) + ", upper limit " + std::to_string(integration::cf_hankel_upper));
    provenance::set("output directory", outputdir);

    if(!pairs.compare("all")&&!isospin.compare("all")){
        NucleusPP  nucpp(paths::cache_dir(),paths::cache_dir(),A,Z); // idem
        NucleusNP  nucnp(paths::cache_dir(),paths::cache_dir(),A,Z); // idem
        NucleusNN  nucnn(paths::cache_dir(),paths::cache_dir(),A,Z); // idem

        Nucleusall nucall(paths::cache_dir(),paths::cache_dir(),A,Z);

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
        Nucleusall nuc(paths::cache_dir(),paths::cache_dir(),A,Z);   // inputdir,resultdir,A,Z
        ob( A, Z, nucl_name,nucl, &nuc);
    }
    else if(!pairs.compare("pp")){
        NucleusPP nuc(paths::cache_dir(),paths::cache_dir(),A,Z);   // inputdir,resultdir,A,Z
        ob( A, Z, nucl_name,nucl, &nuc);
    }
    else if(!pairs.compare("nn")){
        NucleusNN nuc(paths::cache_dir(),paths::cache_dir(),A,Z);   // inputdir,resultdir,A,Z
        ob( A, Z, nucl_name,nucl, &nuc);
    }
    else if(!pairs.compare("np")||!pairs.compare("pn")){
        NucleusNP nuc(paths::cache_dir(),paths::cache_dir(),A,Z);   // inputdir,resultdir,A,Z
        ob( A, Z, nucl_name,nucl, &nuc);
    }
    else if(!pairs.compare("iso")){
        NucleusIso nuc(paths::cache_dir(),paths::cache_dir(),A,Z);   // inputdir,resultdir,A,Z
        ob(nucl_name,outputdir,&nuc,hard,a,b,run.corr,run.qmax);
        lca::logger::info() << "[obmd] momentum distributions of " << nucl_name << " written to " << outputdir << std::endl;
    }
}
