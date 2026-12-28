#include "cliargs.h"
#include "driver.h"
#include "lca_error.h"
#include "log.h"
#include "paths.h"
#include "provenance.h"
#include "norm_iso_ob.h"
#include "nucleusall.h"
#include "nucleuspp.h"
#include "nucleusnp.h"
#include "nucleusnn.h"
#include "recmosh.h"
#include "nucleus_iso.h"
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>

using namespace std;

void normscalc(int max, bool hard){
    int A[19] = {2,4,9,12,16,18,27,40,40,48,56,63,84,108,124,142,184,197,208}; //D,He4,Be9,C12,O16,O18,Al27,Ar40,Ca40,Ca48,Fe56,Cu63, Kr84,Ag108,Xe124,Nd142,W184,Au197,Pb208
    int Z[19] = {1,2,4,6,8,8,13,18,20,20,26,29,36,47,54,60,74,79,82};
    // standard (hard-core) correlations -> norms.dat, VMC central correlation -> norms_VMC.dat;
    // the file name must depend on the flag or one table silently overwrites the other
    ofstream file(hard ? (paths::results_dir()+"/norms.dat") : (paths::results_dir()+"/norms_VMC.dat"));
    if (!file) {
        throw lca::Error("cannot open the table of norms in the results directory " + paths::results_dir());
    }
    file << std::setw(13) << "A";
    file << std::setw(13) << "Z";
    file << std::setw(13) << "pp norm";
    file << std::setw(13) << "nn norm";
    file << std::setw(13) << "np(p) norm";
    file << std::setw(13) << "np(n) norm";
    file << std::setw(13) << "p norm";
    file << std::setw(13) << "n norm";
    file << std::setw(13) << "total norm" << endl;
    
    for (int i=0;i<max;i++){
        IsoMatrixElement norm_mf,norm_corr;
        NucleusIso nuc(paths::cache_dir(),paths::cache_dir(),A[i],Z[i]);
        int N=A[i]-Z[i];
        IsoMatrixElement prenorm= driver::pair_weights(A[i],Z[i],false); // plain weights (no placeholder): the tables are defined with them
        options::Settings settings;
        settings.central = hard ? options::Central::HardCore : options::Central::VMC;
        norm_iso_ob nopp(&nuc, prenorm, settings);
        lca::RelativeSelection nob= {-1, -1, -1, -1}; // nA,lA,nB,lB,t
        norm_mf  = nopp.sum_me_coefs( nob );
        norm_corr= nopp.sum_me_corr( nob );        
        if(i>0){
            file << std::scientific << std::setprecision(4);
            file << std::setw(13) << A[i];
            file << std::setw(13) << Z[i];
            file << std::setw(13) << (norm_mf+norm_corr).getValue(0);
            file << std::setw(13) << (norm_mf+norm_corr).getValue(1);
            file << std::setw(13) << (norm_mf+norm_corr).getValue(2);
            file << std::setw(13) << (norm_mf+norm_corr).getValue(3);
            file << std::setw(13) << (norm_mf+norm_corr).norm_p(A[i],Z[i])*A[i]/Z[i];
            file << std::setw(13) << (norm_mf+norm_corr).norm_n(A[i],Z[i])*A[i]/N;
            file << std::setw(13) << ((norm_mf+norm_corr)*prenorm).norm() << endl;
        }
        else{
            file << std::scientific << std::setprecision(4);
            file << std::setw(13) << A[i];
            file << std::setw(13) << Z[i];
            file << std::setw(13) << (norm_mf+norm_corr).getValue(2);
            file << std::setw(13) << (norm_mf+norm_corr).getValue(2);
            file << std::setw(13) << (norm_mf+norm_corr).getValue(2);
            file << std::setw(13) << (norm_mf+norm_corr).getValue(2);
            file << std::setw(13) << (norm_mf+norm_corr).getValue(2);
            file << std::setw(13) << (norm_mf+norm_corr).getValue(2);
            file << std::setw(13) << (norm_mf+norm_corr).getValue(2) << endl;
        }               
    }

}


int main(int argc,char* argv[]){
    driver::start(argc, argv);
    int nnuclei; bool hard;
    driver::parse_or_fail("normob_iso <number of nuclei 1-19> hardcore|vmc", [&] {
        cli::check_argc(argc, 2, 2);
        nnuclei = cli::parse_int(argv[1], "number of nuclei", 1, 19);
        hard = cli::parse_hard(argv[2]);
        cli::check_data_dir();
        cli::check_dir(paths::results_dir(), "results directory", "norms.dat / norms_VMC.dat are written there");
    });
    provenance::init(argc, argv);
    paths::setup();
    provenance::set("number of nuclei", nnuclei);
    provenance::set("central correlation function", options::name(hard ? options::Central::HardCore : options::Central::VMC));
    provenance::set("a", 45.); provenance::set("b", 25.);
    normscalc(nnuclei, hard);
    provenance::write_sidecar(hard ? (paths::results_dir()+"/norms.dat") : (paths::results_dir()+"/norms_VMC.dat"));


    // RecMosh *dd=RecMosh::createRecMosh(0,2,0,2,paths::cache_dir(),paths::cache_dir());
    // std::cout << dd->getCoefficient(0,1,0,3,2) << std::endl;
    

    // Nucleusall nuc(paths::cache_dir(),paths::cache_dir(),atoi(argv[1]),atoi(argv[2]));
    // printf("[Info]: A,N,Z  is %d,%d,%d\n",nuc.getA(),nuc.getN(),nuc.getZ());
    // int np = nuc.get_number_of_pairs(); // force makepairs() to be called
    // printf("[Info]: number of pairs: %d\n",np);
    
    // testCentral(nuc);

    return 0;
}
