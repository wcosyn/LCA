#include "lca_error.h"
#include "cliargs.h"
#include "log.h"
#include "paths.h"
#include "provenance.h"
#include <iostream>
#include <map>
#include <string>
#include <fstream>
#include <iomanip>  
using namespace std;



#include "norm_iso_ob.h"
#include "nucleus_iso.h"

#include "rms_iso_ob.h"

#include "isomatrixelement.h"

/**
 * @brief rms radii of one parameter set (one line of rms4.txt).
 *
 * The four channels of rms_iso_ob (pp, nn, p(n), n(p)) are each divided by their own norm; LCA3 is their sum (the definition,
 * `allLCA3`, `p LCA3`, `n LCA3`). LCA1 (proton and neutron normalised separately) and LCA2 (one global norm) are only written
 * if `all_variants` is set; p LCA2 / n LCA2 assume that the proton (neutron) share of the correlated norm is Z/A (N/A), which
 * is wrong for N != Z (off by up to 0.06 fm for 48Ca), see the manual.
 *
 * @param A mass number
 * @param Z proton number
 * @param no norm operator (parameters set with `setHard`)
 * @param rms_all rms operator (parameters set with `setHard`)
 * @param myfile output table, one row is appended (the caller has written the label)
 * @param a hbar omega = a A^-1/3 - b A^-2/3 [MeV]
 * @param b see a
 * @param all_variants also write the LCA1 and LCA2 columns (16 columns instead of 8)
 */
void calcrms(int A, int Z, norm_iso_ob & no, rms_iso_ob & rms_all, ofstream &myfile, double a, double b, bool all_variants){

    int N=A-Z;

    // IsoMatrixElement defnorm(double(Z)*(Z-1)/(A*(A-1)),double(N)*(N-1)/(A*(A-1)),
    //                                             double(N)*Z/(A*(A-1)),double(N)*Z/(A*(A-1)));

    norm_iso_ob::norm_ob_params nob= {-1, -1, -1, -1};
    no.nunorm(a,b);
    IsoMatrixElement norm_mf= no.sum_me_coefs( &nob );
    IsoMatrixElement norm_corr= no.sum_me_corr( &nob );
    IsoMatrixElement norm=norm_mf+norm_corr;
    std::cout << "norm\t"  << norm_mf.norm(A,Z) << "\t" << norm_corr.norm(A,Z) << "\t" << norm.norm(A,Z)  << std::endl;
    std::cout << "norm p\t"  << norm_mf.norm_p(A,Z) << "\t" << norm_corr.norm_p(A,Z) << "\t" << norm.norm_p(A,Z)  << "\t" << norm.norm_p(A,Z)/norm.norm(A,Z)*A/Z << std::endl;
    std::cout << "norm n\t"  << norm_mf.norm_n(A,Z) << "\t" << norm_corr.norm_n(A,Z) << "\t" << norm.norm_n(A,Z)  << "\t" << norm.norm_n(A,Z)/norm.norm(A,Z)*A/N << std::endl;
    // cout << norm_mf.norm_p(A,Z) << " " << (norm_mf*defnorm).getValue(4) <<  endl;
    // cout << norm.getValue(0) << " " << norm.getValue(1)  << " " << norm.getValue(2)  << " " << norm.getValue(3)  << endl;
    struct rms_iso_ob::rms_ob_params nob_params =  {-1, -1, -1, -1};
    rms_all.nunorm(a,b,norm);
    IsoMatrixElement ra = rms_all.sum_me_coefs( &nob_params );
    // cout << "blaaa " << sqrt((ra).getValue(4)*A/Z) << " " << sqrt((ra).getValue(5)*A/N) << " " << sqrt((ra).getValue(6)) << endl;
    // exit(1);
    IsoMatrixElement rca = rms_all.sum_me_corr( &nob_params );

    cout << (ra*norm).getValue(0) << " " << (ra*norm).getValue(1) << " " << (ra*norm).getValue(2) << " " << (ra*norm).getValue(3) << endl;
    cout << (ra+rca).getValue(0) << " " << (ra+rca).getValue(1) << " " << (ra+rca).getValue(2) << " " << (ra+rca).getValue(3) << endl;
    double rIPM= sqrt((ra*norm).getValue(6));
    double rLCA2= sqrt( ((ra+rca)*norm).getValue(6)/norm.norm(A,Z) );
    double rLCA3 = sqrt( (ra+rca).getValue(6));
    std::cout << "A: " << A << "\tZ: " << Z << std::endl;

    double rIPMp= sqrt((ra*norm).getValue(4)*A/Z);
    double rLCAp1= sqrt(((ra+rca)*norm).getValue(4)/norm.norm_p(A,Z));
    double rLCAp2= sqrt(((ra+rca)*norm).getValue(4)/norm.norm(A,Z)*A/Z);
    double rLCAp3 = sqrt((ra+rca).getValue(4)*A/Z);
    double rIPMn= sqrt((ra*norm).getValue(5)*A/N);
    double rLCAn1= sqrt(((ra+rca)*norm).getValue(5)/norm.norm_n(A,Z));
    double rLCAn2= sqrt(((ra+rca)*norm).getValue(5)/norm.norm(A,Z)*A/N);
    double rLCAn3 = sqrt((ra+rca).getValue(5)*A/N);
    double rLCA=sqrt((((ra+rca)*norm).getValue(4)/norm.norm_p(A,Z)*Z+((ra+rca)*norm).getValue(5)/norm.norm_n(A,Z)*N)/A);
    std::cout << "RMS all MF " << rIPM << "\tCORR " << rLCA << " " << rLCA2 << "\tratio " << rLCA / rIPM << " " << rLCA2/rIPM << std::endl;
    std::cout << "RMS p MF " << rIPMp << "\tCORR " << rLCAp1 << " " << rLCAp2 << "\tratio " << rLCAp1 / rIPMp << " " << rLCAp2/rIPMp << std::endl;
    std::cout << "RMS n MF " << rIPMn << "\tCORR " << rLCAn1 << " " << rLCAn2 << "\tratio " << rLCAn1 / rIPMn << " " << rLCAn2/rIPMn  << std::endl << std::endl;
    if(!all_variants){
        myfile << std::fixed << std::setprecision(4) << A << "\t" << Z << "\t" << rIPM << "\t" << rLCA3 << "\t" << rIPMp << "\t" << rLCAp3
               << "\t" << rIPMn << "\t" << rLCAn3 << "\t" << rIPMn-rIPMp << "\t" << rLCAn3-rLCAp3 << std::endl;
        return;
    }
    myfile << std::fixed << std::setprecision(4) << A << "\t" << Z << "\t" << rIPM << "\t" << rLCA << "\t" << rLCA2 << "\t" << rLCA3 << "\t" << rIPMp << "\t" << rLCAp1 
            << "\t" << rLCAp2 << "\t" << rLCAp3 << "\t" << rIPMn << "\t" << rLCAn1 << "\t" << rLCAn2 << "\t" << rLCAn3
            << "\t" << rIPMn-rIPMp << "\t" << rLCAn1-rLCAp1 << "\t" << rLCAn2-rLCAp2 << "\t" << rLCAn3-rLCAp3 <<  std::endl;


}


int main(int argc,char* argv[]){
    provenance::handle_version(argc, argv);
    lca::logger::init(argc, argv);

    int limit; bool all_variants = false;
    try {
        cli::check_argc(argc, 1, 2);
        limit = cli::parse_int(argv[1], "number of nuclei", 1, 11);
        std::map<std::string, std::string> kv = cli::parse_keyvalues(argv, 2, argc, {"variants"});
        if (kv.count("variants")) all_variants = cli::parse_choice(kv["variants"], "variants", {"lca3", "all"}) == 1;
        cli::check_data_dir();
    } catch (cli::Error& e) { cli::fail(e, "rms_calc N [variants=lca3|all]\n       N = number of nuclei 1-11: 4He 9Be 12C 16O 27Al 40Ca 48Ca 56Fe 108Ag 197Au 208Pb\n       writes rms4.txt (and rms4.txt.provenance) in the current directory; run from a directory such that ../data/mosh resolves\n       variants=lca3 (default): columns IPM and LCA3 (each isospin channel normalised with its own norm, the definition)\n       variants=all: also the LCA1 and LCA2 normalisations (16 columns; p LCA2 / n LCA2 are not reliable for N != Z)"); }
    provenance::init(argc, argv);
    paths::setup();
    provenance::set("number of nuclei", limit);
    provenance::set("variants", all_variants ? "all (LCA1, LCA2, LCA3)" : "lca3");
    provenance::set("a, b", "45, 25 for hard/soft; the fitted parameter sets are listed in the source (main/rms_calc.cpp)");

    int A[11] = {4,9,12,16,27,40,48,56,108,197,208};
    int Z[11] = {2,4,6,8,13,20,20,26,47,79,82};

    ofstream myfile;
    lca::open_out(myfile, "rms4.txt");
    if(all_variants) myfile << "#A\tZ\tallIPM\tallLCA\tallLCA2\tallLCA3\tp IPM\tp LCA1\tp LCA2\tp LCA3\tn IPM\tn LCA1\tn LCA2\tn LCA3\ts IPM\ts LCA1\ts LCA2\ts LCA3" << std::endl;
    else myfile << "#A\tZ\tallIPM\tallLCA3\tp IPM\tp LCA3\tn IPM\tn LCA3\ts IPM\ts LCA3" << std::endl;

    for(int i=0;i<limit;i++){
        double a=45.,b=25.;
        NucleusIso nuc( paths::cache_dir(),paths::cache_dir() , A[i], Z[i] );
        int N=A[i]-Z[i];
        norm_iso_ob no( &nuc, IsoMatrixElement(double(Z[i])*(Z[i]-1)/(A[i]*(A[i]-1)),double(N)*(N-1)/(A[i]*(A[i]-1)),
                                                double(N)*Z[i]/(A[i]*(A[i]-1)),double(N)*Z[i]/(A[i]*(A[i]-1))), 
                                                a,b,true, true, true, true);
        std::cout << "hard A: " << A[i] << "\tZ: " << Z[i] << std::endl;
        myfile << "hard ";

        rms_iso_ob rms_all( &nuc, IsoMatrixElement(1.,1.,1.,1.), a,b,true, true, true, true);
 
        calcrms(A[i],Z[i],no,rms_all,myfile,a,b,all_variants);

        no.setHard(0);
        rms_all.setHard(0);
        std::cout << "soft A: " << A[i] << "\tZ: " << Z[i] << std::endl;
        myfile << "soft ";

        calcrms(A[i],Z[i],no,rms_all,myfile,a,b,all_variants);


        //MF fitted
        //a=46.19588; b=26.90295;  //old fit to total matter radius
        //proton charge radius direct
        a = 41.3478, b = 15.6617;
        std::cout << "MFfit A:" << A[i] << "\tZ: " << Z[i] << std::endl;
        myfile << "MFfit ";
        calcrms(A[i],Z[i],no,rms_all,myfile,a,b,all_variants);
        //proton charge radius with corr
        a = 40.0221, b = 2.7847;
        std::cout << "MFfitcorr A:" << A[i] << "\tZ: " << Z[i] << std::endl;
        myfile << "MFfitcorr ";
        calcrms(A[i],Z[i],no,rms_all,myfile,a,b,all_variants);


        //hard fitted
        //a=41.5040; b=23.4984;
        a = 37.7716, b = 14.8646;
        no.setHard(1);
        rms_all.setHard(1);
        std::cout << "hardfit A: " << A[i] << "\tZ: " << Z[i] << std::endl;
        myfile << "hardfit ";
        calcrms(A[i],Z[i],no,rms_all,myfile,a,b,all_variants);

        a = 36.6787, b = 4.1070;
        std::cout << "hardfitcorr A: " << A[i] << "\tZ: " << Z[i] << std::endl;
        myfile << "hardfitcorr ";
        calcrms(A[i],Z[i],no,rms_all,myfile,a,b,all_variants);


    //soft fitted
    //    a = 41.7015, b = 21.1711;
        a = 37.7306, b = 11.8701;
        no.setHard(0);
        rms_all.setHard(0);
        std::cout << "softfit A: " << A[i] << "\tZ: " << Z[i] << std::endl;
        myfile << "softfit ";
        calcrms(A[i],Z[i],no,rms_all,myfile,a,b,all_variants);

        a = 36.4603, b = 0.0113;
        std::cout << "softfitcorr A: " << A[i] << "\tZ: " << Z[i] << std::endl;
        myfile << "softfitcorr ";
        calcrms(A[i],Z[i],no,rms_all,myfile,a,b,all_variants);

    }
    lca::close_out(myfile, "rms4.txt");
    provenance::write_sidecar("rms4.txt");
    return 0;

}