#include "lca_error.h"
#include "log.h"
#include "wsexpansion.h"

#include "correlation_functions.h"
#include "pair.h"

#include <iostream>
using std::cout;
using std::endl;
using std::cerr;
#include <sstream>
using std::stringstream;
#include <fstream>
using std::ofstream;
#include <gsl/gsl_integration.h>
#include <vector>
using std::vector;

WSexpansion::WSexpansion( WSWF* wf, int A, double nu1, double nu2, char* outputPath)
    : wf( wf),
      coeff(),
      A(A),
      outputPath( outputPath)
{
    double hbaromega = nu1 * pow(A, -1./3.) - nu2 * pow( A, -2./3.); //MeV
    nu = 938.*hbaromega/197.327/197.327; // Mev*Mev/MeV/MeV/fm/fm

    
    lca::logger::debug() << " start expansion ...";
    lca::logger::debug().flush();
    coeff.reserve(100);

    two_j = wf->getTwo_j();
    n = wf->getN();
    l = wf->getL();
    two_t= wf->getTwo_t();

    // The expansion stops after three successive small coefficients (a single one is not enough: for the 4He s state
    // c_1^2 = 7e-6 but c_2^2 = 4e-3, the old test stopped at n_HO = 1 and lost 0.4% of the norm).
    int small = 0;
    for( int n_HO = 0; n_HO <= 20 ; n_HO++ ) {
        double res;
        integrate( n_HO, l, &res );
        lca::logger::debug() << ".";
        lca::logger::debug().flush();
        if( res*res < 1e-5 && n_HO > n) {
            if( ++small >= 3 ) break;
        } else {
            small = 0;
        }

        // We can sum coefficients with same n_HO, l_HO because radial wavefunction only dependent of these 2 quantum numbers.
        //coeff.push_back( sum );
        coeff.push_back( res );

        if( n_HO == 20 ) cerr << " n_HO limit reached !!!!!!" << endl;
    }

    double normalisation = normalize();
    while( fabs(normalisation-1.) > 1e-5 ) {
        for( unsigned int i = 0; i < coeff.size(); i++) {
            coeff[i] *= normalisation;
        }
        normalisation = normalize();
    }
    /*
    double sum = 0;
    for( u_int i = 0; i < coeff.size() ; i++ )
    {
    	sum += coeff[i]*coeff[i];
    }
           */
// 	cout << " test " << sum << endl;

// 	cout << "!!! " << coeff.size() << endl;
    lca::logger::debug() << " expanded und normalized" << endl;


}

WSexpansion::~WSexpansion()
{

    stringstream name;
    name << outputPath << "/wsexp" << A << n << l << two_j << two_t << ".dat";
    lca::logger::info() << "write to " << name.str().c_str() << endl;
    ofstream dataFile ( name.str().c_str(), ofstream::out );
    if( !dataFile.is_open() ) {
        cerr << "File could not be opened! Output written to stdout" << endl;
        dataFile.close();
// 		cout << 1000*n1 + 100*l1 + 10*n2 + l2  << endl;
        for ( u_int i = 0; i < coeff.size(); i++) {
            lca::logger::debug() << i << "\t" << coeff[i] << endl;
        }
    }
    for ( u_int i = 0; i < coeff.size(); i++) {
        dataFile << i << "\t" << coeff[i] << endl;
    }

    dataFile.close();

}

double WSexpansion::normalize()
{

    struct normf_params params = { coeff, l, A};

    int status;
    gsl_integration_workspace *w = gsl_integration_workspace_alloc( 10000000 );

    gsl_function F;
    F.function = &normf;
    F.params = &params;

    double error, result;

    status = gsl_integration_qagiu( &F, 0, 1e-3, 1e-5, 10000000, w, &result, &error);
// 	cout << "r " << result << " " << error << endl;

    if(status) {
        gsl_integration_workspace_free(w);
        throw lca::Error("WSexpansion: failed integration, error status " + std::to_string(status) + " in normalization");
    }
    gsl_integration_workspace_free(w);

    return 1./sqrt(result);
}

double WSexpansion::normf( double x, void * p )
{
    struct normf_params * params = (struct normf_params *)p;
    vector<double> coeff = (params->coeff);
    int l = params->l;
    int A = params->A;
    double sum = 0.;
    for( unsigned int j = 0; j < coeff.size(); j++ ) {
        sum += coeff[j]*radialwf(j, l, x, A);
    }
    return x*x*sum*sum;

}
void WSexpansion::writeToFile( const char* fileName)
{
    ofstream dataFile ( fileName, ofstream::out );
    if( !dataFile.is_open() ) {
        lca::logger::debug() << "datafile not open: " << endl;
    }

    for( double x = 0; x < 12; x+=0.01 ) {
        double res=0;
        for( unsigned int j = 0; j < coeff.size(); j++ ) {
            res += coeff[j]*radialwf(j, l, x, A);
        }
        dataFile << x << "\t" << res << endl;
// 			cout << i << "\t" << res << endl;
    }
    dataFile.close();
}

vector<double> WSexpansion::getCoeff()
{
    return coeff;
}



void WSexpansion::integrate( int n_HO, int l_HO, double* result)
{
// 	cout << "start integration" << endl;

    struct wsexpf_params params = { wf, n_HO, l_HO, nu};

    int status;
    gsl_integration_workspace *w = gsl_integration_workspace_alloc( 1e6 );

    gsl_function F;
    F.function = &wsexpf;
    F.params = &params;

    double error;

    status = gsl_integration_qagiu( &F, 0.0, 1e-6, 1e-3, 1e5, w, result, &error);

    //status = gsl_integration_qagiu( &f, 0.01, 1e-2, 1e-3, 100000, w, result, &error);
// 	cout << "r expansion " << n_HO << " " << l_HO << " "<<  *result << " " << error << endl;

    if(status) {
        cerr << "INTEGRATION FAILED" << endl;
        status = gsl_integration_qagiu( &F, 0.00,  1e-3, 1e-3, 1e5, w, result, &error);
        if(status) {
            // (an early exit(-1) used to be here, which made the fallbacks below unreachable; the neutron 0p3/2 state of 16O
            // needed them)
            cerr << n_HO << " " << status << endl;
            status = gsl_integration_qagiu( &F, 0.01,  1e-4, 1e-3, 1e5, w, result, &error);
            if( status ) {
                cerr << n_HO << " " << status << endl;
                status = gsl_integration_qagiu( &F, 0.01,  1e-3, 1e-2, 1e5, w, result, &error);

                if(status) {
                    cerr << n_HO << " " << status << endl;
                    status = gsl_integration_qag( &F, 0, 20, 1e-3, 1e-2, 1e6, GSL_INTEG_GAUSS61, w, result, &error);
                    if(status ) {
                        status = gsl_integration_qag( &F, 0.01, 12, 1e-3, 1e-2, 1e6, GSL_INTEG_GAUSS61, w, result, &error);

                        if( status ) {
                            gsl_integration_workspace_free(w);
                            throw lca::Error("WSexpansion::integrate: failed integration, error status " + std::to_string(status) + ", n_HO = " + std::to_string(n_HO));
                        }
                    }
                }
            }
        }
    }
    gsl_integration_workspace_free(w);


}

double WSexpansion::wsexpf( double x, void * p )
{
    struct wsexpf_params* params = (struct wsexpf_params *)p;
    int n_HO = (params->n_HO);
    int l_HO = (params->l_HO);
    double nu = params->nu;
    WSWF* wf = (params->wf);
    return x*radialwf(n_HO, l_HO, x, nu)* wf->getRadialWF(x);
}

double WSexpansion::radialwf( int n_HO, int l_HO, double x, double nu )
{
    return uncorrelatedradialwf( n_HO, l_HO, x, nu);
}

