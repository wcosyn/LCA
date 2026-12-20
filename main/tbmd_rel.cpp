#include "cliargs.h"
#include "log.h"
#include "paths.h"
#include "provenance.h"
#include "nucleusall.h"
#include "norm_tb.h"
#include "density_rel.h"
#include "wavefunctionp.h"
#include <string>
#include <iostream>

void tbmd_rel(int A,int Z,std::string name )
{
    WavefunctionP::mapwfp.setA( A, 45.,25. );
    WavefunctionP::mapwfp.setpstep( 0.05 );
    WavefunctionP::mapwfcentralp_Hard.setA( A, 45., 25. );
    WavefunctionP::mapwfcentralp_Hard.setpstep( 0.05 );
    WavefunctionP::mapwfcentralp_VMC.setA( A, 45., 25. );
    WavefunctionP::mapwfcentralp_VMC.setpstep( 0.05 );
    WavefunctionP::mapwftensorp.setA( A, 45., 25. );
    WavefunctionP::mapwftensorp.setpstep( 0.05 );
    WavefunctionP::mapwfspinisospinp.setA( A, 45., 25. );
    WavefunctionP::mapwfspinisospinp.setpstep( 0.05 );


    // the inputdir and resultdir are only used for storage of the moshinskybrackets, always, everywhere
    Nucleusall nucleus(paths::cache_dir(),paths::cache_dir(),A,Z);   // inputdir,resultdir,A,Z

    int nA=-1;
    int lA=-1;
    int nB=-1;
    int lB=-1;
    int S =-1;
    int T =-1;
    bool central = true;
    bool tensor  = true;
    bool isospin = true;
    double norm=1;

    norm_tb::norm_tb_params ntp = {nA, lA, nB, lB, S, T};
    norm_tb* nt = new norm_tb( &nucleus, central, tensor, isospin );
    double norm_mf_sel = nt->sum_me( &ntp )/norm*A*(A-1)*0.5;
    double norm_2b_sel = nt->sum_me_corr_coefs( &ntp )/norm*A*(A-1)*0.5;
    double norm_3b_sel = nt->sum_me_3b_corr_coefs( &ntp )/norm*A*(A-1)*0.5;
//  double norm_3b_sel2 = nt->sum_me_3b_corr( &ntp )/norm*A*(A-1)*0.5;

    /*
    cout << "--------------------------------------------------" << endl;
    cout << norm_3b_sel << "\t" << norm_3b_sel2 << endl;
    cout << "--------------------------------------------------" << endl;
    */

    std::cout << "[tbmd_rel] selected normalisation mf\t" << norm_mf_sel << "\t" << norm_mf_sel*norm << std::endl;
    std::cout << "[tbmd_rel] selected normalisation 2b corr\t" << norm_2b_sel << std::endl;
    std::cout << "[tbmd_rel] selected normalisation 3b corr\t" << norm_3b_sel << std::endl;
    std::cout << "[tbmd_rel] total \t" << norm_mf_sel+ norm_2b_sel+ norm_3b_sel << std::endl;

    delete nt;
//  return;

    double intmf, int2b, int3b;

    density_rel rel( &nucleus, central, tensor, isospin, norm, 10);
    rel.write(".", name.c_str(), nA, lA, nB, lB, S, T, &intmf, &int2b, &int3b );

    std::cout << "[tbmd_rel]   \tnorm\t\tintegral\tintegral/norm" << std::endl;
    std::cout << "[tbmd_rel] mf\t" << norm_mf_sel << "\t\t" << intmf << "\t" << intmf/norm_mf_sel << std::endl;
    std::cout << "[tbmd_rel] 2b\t" << norm_2b_sel << "\t" << int2b << "\t" << int2b/norm_2b_sel << std::endl;
    std::cout << "[tbmd_rel] 3b\t" << norm_3b_sel << "\t" << int3b << "\t" << int3b/norm_3b_sel << std::endl;
}

int main(int argc,char* argv[]){
    provenance::handle_version(argc, argv);
    lca::logger::init(argc, argv);
    int A, Z; std::string name;
    try {
        cli::check_argc(argc, 3, 3);
        A = cli::parse_int(argv[1], "A", 1, 300);
        Z = cli::parse_int(argv[2], "Z", 0, 300);
        cli::check_nucleus(A, Z);
        name = cli::check_name(argv[3]);
        cli::check_data_dir();
    } catch (cli::Error& e) { cli::fail(e, "tbmd_rel A Z name"); }
    paths::setup();
    provenance::init(argc, argv);
    provenance::set("A", A);
    provenance::set("Z", Z);
    provenance::set("name", name);
    provenance::set("correlations", "central, tensor, spin-isospin");
    provenance::set("qmax", 10);
    provenance::set("a, b", "45, 25");
    provenance::set("pstep", 0.05);
    tbmd_rel( A, Z, name);
    return 0;
}
