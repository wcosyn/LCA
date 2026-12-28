#include "lca_error.h"
#include "cliargs.h"
#include "options.h"
#include "driver.h"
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
 * @param nuc the nucleus
 * @param s settings (central type, a, b; all correlations on): the norm and rms operators are built from it. With s.cm the radii are relative to the centre of mass of the nucleus:
 * its <R^2> = 3/(2 A nu) is subtracted for every normalised mean square radius, as in driver::compute_radii()
 * @param myfile output table, one row is appended (the caller has written the label)
 * @param all_variants also write the LCA1 and LCA2 columns (16 columns instead of 8)
 */
void calcrms(int A, int Z, NucleusIso& nuc, options::Settings s, ofstream &myfile, bool all_variants){

    int N=A-Z;
    const double centre = s.cm ? 1.5 / (A * s.nu(A)) : 0.; // [fm^2]
    s.cm = false; // the operators are those of the shells
    norm_iso_ob no( &nuc, driver::pair_weights(A,Z), s );

    // IsoMatrixElement defnorm(double(Z)*(Z-1)/(A*(A-1)),double(N)*(N-1)/(A*(A-1)),
    //                                             double(N)*Z/(A*(A-1)),double(N)*Z/(A*(A-1)));

    lca::RelativeSelection nob= {-1, -1, -1, -1};
    IsoMatrixElement norm_mf= no.sum_me_coefs( nob );
    IsoMatrixElement norm_corr= no.sum_me_corr( nob );
    IsoMatrixElement norm=norm_mf+norm_corr;
    std::cout << "norm\t"  << norm_mf.norm(A,Z) << "\t" << norm_corr.norm(A,Z) << "\t" << norm.norm(A,Z)  << std::endl;
    std::cout << "norm p\t"  << norm_mf.norm_p(A,Z) << "\t" << norm_corr.norm_p(A,Z) << "\t" << norm.norm_p(A,Z)  << "\t" << norm.norm_p(A,Z)/norm.norm(A,Z)*A/Z << std::endl;
    std::cout << "norm n\t"  << norm_mf.norm_n(A,Z) << "\t" << norm_corr.norm_n(A,Z) << "\t" << norm.norm_n(A,Z)  << "\t" << norm.norm_n(A,Z)/norm.norm(A,Z)*A/N << std::endl;
    // cout << norm_mf.norm_p(A,Z) << " " << (norm_mf*defnorm).getValue(4) <<  endl;
    // cout << norm.getValue(0) << " " << norm.getValue(1)  << " " << norm.getValue(2)  << " " << norm.getValue(3)  << endl;
    lca::RelativeSelection nob_params =  {-1, -1, -1, -1};
    rms_iso_ob rms_all( &nuc, norm, s );
    IsoMatrixElement ra = rms_all.sum_me_coefs( nob_params );
    // cout << "blaaa " << sqrt((ra).getValue(4)*A/Z) << " " << sqrt((ra).getValue(5)*A/N) << " " << sqrt((ra).getValue(6)) << endl;
    // exit(1);
    IsoMatrixElement rca = rms_all.sum_me_corr( nob_params );

    cout << (ra*norm).getValue(0) << " " << (ra*norm).getValue(1) << " " << (ra*norm).getValue(2) << " " << (ra*norm).getValue(3) << endl;
    cout << (ra+rca).getValue(0) << " " << (ra+rca).getValue(1) << " " << (ra+rca).getValue(2) << " " << (ra+rca).getValue(3) << endl;
    double rIPM= sqrt((ra*norm).getValue(6) - centre);
    double rLCA2= sqrt( ((ra+rca)*norm).getValue(6)/norm.norm(A,Z) - centre );
    double rLCA3 = sqrt( (ra+rca).getValue(6) - centre);
    std::cout << "A: " << A << "\tZ: " << Z << std::endl;

    double rIPMp= sqrt((ra*norm).getValue(4)*A/Z - centre);
    double rLCAp1= sqrt(((ra+rca)*norm).getValue(4)/norm.norm_p(A,Z) - centre);
    double rLCAp2= sqrt(((ra+rca)*norm).getValue(4)/norm.norm(A,Z)*A/Z - centre*norm.norm_p(A,Z)/norm.norm(A,Z)*A/Z); // norm of the protons not 1 here
    double rLCAp3 = sqrt((ra+rca).getValue(4)*A/Z - centre);
    double rIPMn= sqrt((ra*norm).getValue(5)*A/N - centre);
    double rLCAn1= sqrt(((ra+rca)*norm).getValue(5)/norm.norm_n(A,Z) - centre);
    double rLCAn2= sqrt(((ra+rca)*norm).getValue(5)/norm.norm(A,Z)*A/N - centre*norm.norm_n(A,Z)/norm.norm(A,Z)*A/N);
    double rLCAn3 = sqrt((ra+rca).getValue(5)*A/N - centre);
    double rLCA=sqrt((((ra+rca)*norm).getValue(4)/norm.norm_p(A,Z)*Z+((ra+rca)*norm).getValue(5)/norm.norm_n(A,Z)*N)/A - centre);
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
    driver::start(argc, argv);

    int limit; bool all_variants = false, cm = false;
    driver::parse_or_fail("rms_calc N [variants=lca3|all] [cm=no|yes]\n       N = number of nuclei 1-11: 4He 9Be 12C 16O 27Al 40Ca 48Ca 56Fe 108Ag 197Au 208Pb\n       writes rms4.txt (and rms4.txt.provenance) in the current directory; run from a directory such that ../data/mosh resolves\n       variants=lca3 (default): columns IPM and LCA3 (each isospin channel normalised with its own norm, the definition)\n       variants=all: also the LCA1 and LCA2 normalisations (16 columns; p LCA2 / n LCA2 are not reliable for N != Z)\n       cm=yes: radii relative to the centre of mass of the nucleus, written to rms4_cm.txt; the fitted parameters are those of fits without this correction", [&] {
        cli::check_argc(argc, 1, 3);
        limit = cli::parse_int(argv[1], "number of nuclei", 1, 11);
        std::map<std::string, std::string> kv = cli::parse_keyvalues(argv, 2, argc, {"variants", "cm"});
        if (kv.count("variants")) all_variants = cli::parse_choice(kv["variants"], "variants", {"lca3", "all"}) == 1;
        if (kv.count("cm")) cm = cli::parse_choice(kv["cm"], "cm", {"no", "yes"}) == 1;
        cli::check_data_dir();
    });
    provenance::init(argc, argv);
    paths::setup();
    provenance::set("number of nuclei", limit);
    provenance::set("variants", all_variants ? "all (LCA1, LCA2, LCA3)" : "lca3");
    provenance::set("a, b", "45, 25 for hard/soft; the fitted parameter sets are listed in the source (main/rms_calc.cpp)");
    if (cm) provenance::set("centre of mass", "motion of the nucleus removed");

    int A[11] = {4,9,12,16,27,40,48,56,108,197,208};
    int Z[11] = {2,4,6,8,13,20,20,26,47,79,82};

    const string file = cm ? "rms4_cm.txt" : "rms4.txt";
    ofstream myfile;
    lca::open_out(myfile, file);
    if(cm) myfile << "# radii relative to the centre of mass of the nucleus (cm=yes)" << std::endl;
    if(all_variants) myfile << "#A\tZ\tallIPM\tallLCA\tallLCA2\tallLCA3\tp IPM\tp LCA1\tp LCA2\tp LCA3\tn IPM\tn LCA1\tn LCA2\tn LCA3\ts IPM\ts LCA1\ts LCA2\ts LCA3" << std::endl;
    else myfile << "#A\tZ\tallIPM\tallLCA3\tp IPM\tp LCA3\tn IPM\tn LCA3\ts IPM\ts LCA3" << std::endl;

    for(int i=0;i<limit;i++){
        NucleusIso nuc( paths::cache_dir(),paths::cache_dir() , A[i], Z[i] );
        // label, central correlation, a, b (hbar omega = a A^-1/3 - b A^-2/3 [MeV]). The fitted sets are the output of fitcode (#122): proton
        // radius fitted to the charge radii, *corr: with the corrections for the size of the nucleons; MF*: use the mean-field (IPM) columns.
        // Sets before #122, as published in PLB 820, 136526 (Table 1: MFfitcorr, hardfitcorr, softfitcorr): MFfit 41.3478, 15.6617;
        // MFfitcorr 40.0221, 2.7847; hardfit 37.7716, 14.8646; hardfitcorr 36.6787, 4.1070; softfit 37.7306, 11.8701; softfitcorr 36.4603, 0.0113
        struct Run { const char* label; options::Central central; double a, b; };
        const Run runs[] = {
            {"hard",        options::Central::HardCore, 45.,     25.},
            {"soft",        options::Central::VMC,      45.,     25.},
            {"MFfit",        options::Central::VMC,      41.5063, 15.8653},
            {"MFfitcorr",    options::Central::VMC,      40.0461, 2.6625},
            {"hardfit",      options::Central::HardCore, 37.9150, 15.0630},
            {"hardfitcorr",  options::Central::HardCore, 36.7124, 4.0470},
            {"softfit",      options::Central::VMC,      37.8482, 11.9910},
            {"softfitcorr",  options::Central::VMC,      36.4215, -0.3632}};
        for(const Run& r : runs){
            options::Settings s;
            s.central = r.central; s.a = r.a; s.b = r.b; s.cm = cm;
            std::cout << r.label << " A: " << A[i] << "\tZ: " << Z[i] << std::endl;
            myfile << r.label << " ";
            calcrms(A[i],Z[i],nuc,s,myfile,all_variants);
        }
    }
    lca::close_out(myfile, file);
    provenance::write_sidecar(file);
    return 0;

}