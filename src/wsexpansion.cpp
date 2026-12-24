#include "lca_error.h"
#include "log.h"
#include "wsexpansion.h"

#include "correlation_functions.h"

#include <cmath>
#include <iomanip>
#include <iostream>
using std::endl;
using std::cerr;
#include <sstream>
using std::stringstream;
#include <fstream>
using std::ofstream;
#include <gsl/gsl_integration.h>
#include <vector>
using std::vector;

std::string WSexpansion::file_name( int A, int Z, int n, int l, int two_j, int two_t )
{
    stringstream name;
    name << A << "_" << Z << "_" << n << l << two_j << two_t << ".dat";
    return name.str();
}

WSexpansion::WSexpansion( WSWF* wf, int A, int Z, double a, double b, char* outputPath)
    : wf( wf),
      coeff(),
      A(A),
      outputPath( outputPath)
{
    double hbaromega = a * pow(A, -1./3.) - b * pow( A, -2./3.); //MeV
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
        const double res = integrate( n_HO );
        lca::logger::debug() << ".";
        lca::logger::debug().flush();
        if( res*res < 1e-5 && n_HO > n) {
            if( ++small >= 3 ) break;
        } else {
            small = 0;
        }

        coeff.push_back( res );

        if( n_HO == 20 ) cerr << " n_HO limit reached !!!!!!" << endl;
    }

    // the HO functions are orthonormal: the norm of the expansion is the sum of the squares
    double norm = 0.;
    for( double c : coeff ) norm += c*c;
    for( double& c : coeff ) c /= sqrt( norm );
    lca::logger::debug() << " expanded und normalized" << endl;

    stringstream name;
    name << outputPath << "/wsexp" << file_name( A, Z, n, l, two_j, two_t );
    lca::logger::info() << "write to " << name.str() << endl;
    ofstream file;
    lca::open_out( file, name.str() );
    file << std::setprecision( 17 );
    for( size_t i = 0; i < coeff.size(); i++ ) {
        file << i << "\t" << coeff[i] << "\n";
    }
    lca::close_out( file, name.str() );
}

void WSexpansion::writeToFile( const char* fileName)
{
    ofstream file;
    lca::open_out( file, fileName );
    for( int i = 0; i < 1200; i++ ) {
        const double x = 0.01*i;
        double res=0;
        for( size_t j = 0; j < coeff.size(); j++ ) {
            res += coeff[j]*radialwf( j, l, x, nu );
        }
        file << x << "\t" << res << "\n";
    }
    lca::close_out( file, fileName );
}

vector<double> WSexpansion::getCoeff()
{
    return coeff;
}

double WSexpansion::integrate( int n_HO )
{
    // Gauss-Legendre rule on panels of 0.2 fm: both functions are smooth on that scale and the Woods-Saxon function ends at getRmax()
    const int panels = (int) ceil( wf->getRmax()/0.2 );
    const double width = wf->getRmax()/panels;
    gsl_integration_glfixed_table* rule = gsl_integration_glfixed_table_alloc( 10 );
    double sum = 0.;
    for( int panel = 0; panel < panels; panel++ ) {
        for( size_t i = 0; i < 10; i++ ) {
            double x, weight;
            gsl_integration_glfixed_point( panel*width, (panel+1)*width, i, &x, &weight, rule );
            sum += weight*x*radialwf( n_HO, l, x, nu )*wf->getRadialWF( x );
        }
    }
    gsl_integration_glfixed_table_free( rule );
    return sum;
}

double WSexpansion::radialwf( int n_HO, int l_HO, double x, double nu )
{
    return lca::uncorrelatedradialwf( n_HO, l_HO, x, nu);
}

