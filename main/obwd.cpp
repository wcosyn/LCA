#include "wigner_iso_ob3.h"
#include "log.h"
#include "paths.h"
#include "integration_params.h"
#include "nucleus_iso.h"
#include "norm_iso_ob.h"
#include <string>
#include <cstdlib>
#include <cassert>
#include <sstream>
#include "threej.h"
#include "cliargs.h"
#include "provenance.h"


void ob(std::string name, NucleusIso *nuc, bool hard, double a, double b, const options::Correlations& cor, int qmax){

    int N=nuc->getA()-nuc->getZ();
    norm_iso_ob no(nuc,IsoMatrixElement(double(nuc->getZ())*(nuc->getZ()-1)/(nuc->getA()*(nuc->getA()-1)),double(N)*(N-1)/(nuc->getA()*(nuc->getA()-1)),
            double(N)*nuc->getZ()/(nuc->getA()*(nuc->getA()-1)),double(N)*nuc->getZ()/(nuc->getA()*(nuc->getA()-1))),
            a,b, hard, cor.central,cor.tensor, cor.spinisospin);
    norm_iso_ob::norm_ob_params nob= {-1, -1, -1, -1}; // nA,lA,nB,lB
    IsoMatrixElement norm_mf  = no.sum_me_coefs( &nob );
    IsoMatrixElement norm_corr= no.sum_me_corr( &nob );
    IsoMatrixElement norm_all = norm_mf+norm_corr;

    wigner_iso_ob3 dob3(nuc,norm_all,a,b,hard,cor.central,cor.tensor,cor.spinisospin,qmax); // nuc, central,tensor,nucl,norm,qmax (default=7)
    /* qmax is the maximum value of q in the sum in Eq. D.37 in Maartens thesis
     * note that this equation is incorrect/incomplete, see manual
     */
    double mf,corr;
    dob3.write(".",name,mf,corr,-1,-1,-1,-1); // outputdir, outputname, nA,lA,nB,lB,t,mean field integral,corr integral
}

int main(int argc,char* argv[]){
    provenance::handle_version(argc, argv);
    lca::logger::init(argc, argv);
    const std::string usage = "obwd A Z name hardcore|vmc [a=45] [b=25] [qmax=10] [correlations=all|central,tensor,spinisospin]\n"
        "       (hardcore|vmc may also be written hard|soft or 1|0; legacy: two numbers `a b` instead of the key=value options;\n"
        "        run from a directory such that ../data/mosh resolves; output is written to the current directory)";
    int A, Z; bool hard; double a, b; cli::RunOptions run; options::Central central;
    std::string nucl_name;
    try {
        cli::check_argc(argc, 4, 8);
        A = cli::parse_int(argv[1], "A", 1, 300);
        Z = cli::parse_int(argv[2], "Z", 0, 300);
        cli::check_nucleus(A, Z);
        nucl_name = cli::check_name(argv[3]);
        central = cli::parse_central(argv[4]); hard = options::is_hard(central);
        run = cli::parse_run_options(argv, 5, argc); a = run.a; b = run.b;
        cli::check_data_dir();
    } catch (cli::Error& e) { cli::fail(e, usage); }
    provenance::init(argc, argv);
    paths::setup();
    provenance::set("A", A); provenance::set("Z", Z); provenance::set("name", nucl_name);
    provenance::set("central correlation function", options::name(central));
    provenance::set("correlations", options::describe(run.corr, options::name(central)));
    provenance::set("a", a); provenance::set("b", b); // hbar omega = a A^-1/3 - b A^-2/3 [MeV]
    provenance::set("qmax", run.qmax);
    provenance::set("radial integral", integration::describe(integration::obwd_radial) + ", upper limit " + std::to_string(integration::radial_upper) + "/sqrt(nu)");
    provenance::set("correlation function integrals", integration::describe(integration::cf_hankel) + ", upper limit " + std::to_string(integration::cf_hankel_upper));

    NucleusIso nuc(paths::cache_dir(),paths::cache_dir(),A,Z);   // inputdir,resultdir,A,Z
    ob(nucl_name,&nuc,hard,a,b,run.corr,run.qmax);
    lca::logger::info() << "[obwd] Wigner distributions of " << nucl_name << " written to the current directory (wigner_iso_ob2*)" << std::endl;
}
