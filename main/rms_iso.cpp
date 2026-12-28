#include "cliargs.h"
#include "log.h"
#include "provenance.h"
#include "paths.h"
#include "norm_iso_ob.h"
#include "nucleus_iso.h"

#include "rms_iso_ob.h"

#include "isomatrixelement.h"
#include "driver.h"

#include <map>
#include <string>


int main(int argc,char* argv[]){
    driver::start(argc, argv);

    int limit;
    bool cm = false;
    driver::parse_or_fail("rms_iso <number of nuclei 1-11, from the list in the source: 4He ... 208Pb> [cm=no|yes]\n       cm=yes: also the radii relative to the centre of mass; the comparison with the stored values is always the one of the radii with its motion", [&] {
        cli::check_argc(argc, 1, 2);
        limit = cli::parse_int(argv[1], "number of nuclei", 1, 11);
        std::map<std::string, std::string> kv = cli::parse_keyvalues(argv, 2, argc, {"cm"});
        if (kv.count("cm")) cm = cli::parse_choice(kv["cm"], "cm", {"no", "yes"}) == 1;
        cli::check_data_dir();
    });
    provenance::init(argc, argv);
    provenance::set("number of nuclei", limit);
    provenance::set("a", 45.); provenance::set("b", 25.);
    provenance::set("correlations", "central, tensor, spin-isospin; hard-core central correlation");
    if (cm) provenance::set("centre of mass", "motion of the nucleus removed, only in the lines with this text");
    paths::setup();
    std::cout << provenance::header(); // stdout only: the lines start with '# '

    int A[11] = {4,9,12,16,27,40,48,56,108,197,208};
    int Z[11] = {2,4,6,8,13,20,20,26,47,79,82};


    double mf[11] = {1.83825,2.31983,2.45806,2.59025,3.0613,3.36158,3.58634,3.76245,4.5723,5.50623,5.61158};
    //double corr[11] = {1.69649,2.13105,2.24335,2.34069,2.77162,3.01579,3.22792,3.38491,4.11307,4.93008,5.03558}; // old without spinisospin
    double corr[11] = {1.76542,2.21225,2.34037,2.45565,2.90423,3.17068,3.38993,3.5548,4.32867,5.18405,5.29576};
    bool allpass = true;

    for(int i=0;i<limit;i++){
        NucleusIso nuc( paths::cache_dir(),paths::cache_dir() , A[i], Z[i] );
        norm_iso_ob no( &nuc, driver::pair_weights(A[i],Z[i]), options::Settings() );
        lca::RelativeSelection nob= {-1, -1, -1, -1};
        IsoMatrixElement norm_mf= no.sum_me_coefs( nob );
        IsoMatrixElement norm_corr= no.sum_me_corr( nob );
        IsoMatrixElement norm = norm_mf+norm_corr;
        std::cout << "norm\t"  << norm_mf.norm(A[i],Z[i]) << "\t" << norm_corr.norm(A[i],Z[i]) << "\t" << (norm_mf+ norm_corr).norm(A[i],Z[i])  << std::endl;
        std::cout << norm.getValue(0) << std::endl;
        rms_iso_ob rms_all( &nuc, norm, options::Settings());
        lca::RelativeSelection nob_params = {-1, -1, -1, -1};
        IsoMatrixElement ra = rms_all.sum_me_coefs( nob_params );
        IsoMatrixElement rca = rms_all.sum_me_corr( nob_params );
        double rIPM= sqrt((ra*norm).getValue(6));
        double rLCA= sqrt( ((ra+rca)*norm).getValue(6)/norm.norm(A[i],Z[i]) );
        std::cout << "A: " << A[i] << "\tZ: " << Z[i] << std::endl;
        std::cout << "RMS";
        std::cout << "\t" << (ra*norm).getValue(6)  << " " << ((ra+rca)*norm).getValue(6)/norm.norm(A[i],Z[i]) << std::endl;
        std::cout << "MF " << rIPM;
        std::cout << "\t CORR " << rLCA;
        std::cout << std::endl;
        std::cout << "ratio " << rLCA / rIPM << std::endl;
        if (cm) {
            const double centre = 1.5 / (A[i] * options::Settings().nu(A[i])); // <R^2> [fm^2] of the centre of mass in the state 0s
            std::cout << "motion of the nucleus removed: MF " << sqrt(rIPM * rIPM - centre) << "\t CORR " << sqrt(rLCA * rLCA - centre) << std::endl;
        }
        bool pass = ( fabs(mf[i]-rIPM) < 1e-2); // results rounded to 1e-2, so difference can be up to 1e-2
        allpass = allpass && pass;
        if (pass){
            printf("[OK mf]  \n");
        } else {
            printf("[FAIL mf]\n");
        }
        pass = ( fabs(corr[i]-rLCA) < 1e-2); // results rounded to 1e-2, so difference can be up to 1e-2
        allpass = allpass && pass;
        if (pass){
            printf("[OK corr]  \n");
        } else {
            printf("[FAIL corr]\n");
        }
    }
    if (allpass){
        printf("[rms] all test passed!\n");
    }


return 0;

}