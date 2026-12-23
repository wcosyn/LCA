#include "wavefunctionp.h"
#include "correlation_functions.h"
#include "lca_error.h"
#include <gsl/gsl_errno.h>
#include <gsl/gsl_sf_hyperg.h>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

namespace {
enum Kind { BARE, CENTRAL_HARD, CENTRAL_VMC, TENSOR, SPINISOSPIN };

/// One stored value with everything it depends on
struct Stored {
    double p = 0., nu = -1., value = 0.; // nu = -1: empty
    int kind = 0, n = 0, l = 0, k = 0;
};

/// Table of a thread: every key has one place, a new value replaces the old one there
const size_t TABLE_SIZE = 8192; // power of two
thread_local std::vector<Stored> table;

size_t place( int kind, int n, int l, int k, double p )
{
    uint64_t bits;
    std::memcpy( &bits, &p, sizeof( bits ) );
    const uint64_t numbers = ((uint64_t( kind )*64+n)*64+l)*64+k;
    return ((bits ^ (numbers * 0x9E3779B97F4A7C15ULL)) * 0xD6E8FEB86659FD93ULL >> 40) & (TABLE_SIZE-1);
}
}

MapWavefunctionP WavefunctionP::mapwfp( lca::no_correlation );
MapWavefunctionP WavefunctionP::mapwfcentralp_Hard( lca::min_central_fit_Hard );
MapWavefunctionP WavefunctionP::mapwfcentralp_VMC( lca::min_central_fit_VMC );
MapWavefunctionP WavefunctionP::mapwftensorp( lca::tensor_fit );
MapWavefunctionP WavefunctionP::mapwfspinisospinp( lca::spinisospin_fit );

MapWavefunctionP::MapWavefunctionP( double(*f)(double) )
    : kind( BARE ), A( 0 ), nu( 0 )
{
    if( f == lca::no_correlation ) kind= BARE;
    else if( f == lca::min_central_fit_Hard ) kind= CENTRAL_HARD;
    else if( f == lca::min_central_fit_VMC ) kind= CENTRAL_VMC;
    else if( f == lca::tensor_fit ) kind= TENSOR;
    else if( f == lca::spinisospin_fit ) kind= SPINISOSPIN;
    else throw lca::Error( "MapWavefunctionP: no closed form for this correlation function" );
}

void MapWavefunctionP::setA( int A, double a, double b )
{
    if( A <= 0 ) {
        throw lca::Error("MapWavefunctionP::setA: A must be positive");
    }
    this->A = A;
    const double hbaromega = a*std::pow( A, -1./3. )-b*std::pow( A, -2./3. ); // MeV
    nu = 938.*hbaromega/197.327/197.327; // fm^-2
}

double MapWavefunctionP::get( int n, int l, int k, double p ) const
{
    if( A <= 0 ) {
        throw lca::Error("MapWavefunctionP::get: setA(A, a, b) must be called before the momentum-space wave functions are used");
    }
    if( k > l+2 || k < l-2 || k < 0 ) {
        throw lca::Error("MapWavefunctionP::get: k=" + std::to_string(k) + " not in range for l=" + std::to_string(l));
    }
    if( table.empty() ) {
        table.resize( TABLE_SIZE );
    }
    Stored& s = table[place( kind, n, l, k, p )];
    if( s.p != p || s.nu != nu || s.kind != kind || s.n != n || s.l != l || s.k != k ) {
        s.value= calculate( n, l, k, p );
        s.p= p; s.nu= nu; s.kind= kind; s.n= n; s.l= l; s.k= k;
    }
    return s.value;
}

// f(r) = sum_lambda a_lambda r^lambda exp(-b r^2) and the Laguerre polynomial give integrals of r^m exp(-e r^2) j_k(pr), e = nu/2 + b,
// each a confluent hypergeometric function (thesis Eq. C.6; without correlation function lambda = 0, b = 0, Eq. C.11)
double MapWavefunctionP::calculate( int n, int l, int k, double p ) const
{
    const auto coefficient = [this]( int lambda ) { // [fm^-lambda]
        switch( kind ) {
        case CENTRAL_HARD: return -lca::get_central_pow( lambda, options::Central::HardCore ); // the correlation operator has -g_c
        case CENTRAL_VMC: return -lca::get_central_pow( lambda, options::Central::VMC );
        case TENSOR: return lca::get_tensor_pow( lambda );
        case SPINISOSPIN: return lca::get_spinisospin_pow( lambda );
        default: return 1.;
        }
    };
    const int powers = kind == BARE ? 1 : kind == CENTRAL_HARD || kind == CENTRAL_VMC ? 11 : 10;
    const double b = kind == CENTRAL_HARD ? lca::get_central_exp( options::Central::HardCore ) : kind == CENTRAL_VMC ? lca::get_central_exp( options::Central::VMC )
                     : kind == TENSOR ? lca::get_tensor_exp() : kind == SPINISOSPIN ? lca::get_spinisospin_exp() : 0.; // [fm^-2]
    const double e = 0.5*nu+b; // [fm^-2]
    double sum = 0; // [fm^{3+l}]
    for( int i= 0; i <= n; i++ ) { // powers of the Laguerre polynomial
        const double anli = lca::laguerre_coeff( nu, n, l, i ); // [fm^{-2i}]
        for( int lambda= 0; lambda < powers; lambda++ ) { // powers of the correlation function
            const int m = 3+2*i+k+l+lambda;
            gsl_sf_result hyperg;
            const int status = gsl_sf_hyperg_1F1_e( 0.5*m, 1.5+k, -p*p/4/e, &hyperg );
            if( status == GSL_EUNDRFLW ) {
                continue;
            }
            if( status ) {
                std::cerr << "MapWavefunctionP: 1F1 failed, gsl_errno = " << status << std::endl;
            }
            const double f = std::pow( 2., -2-k )*std::pow( e, -0.5*m )*std::sqrt( M_PI )*lca::hiGamma( m )/lca::hiGamma( 3+2*k ); // [fm^m]
            sum+= coefficient( lambda )*anli*f*std::pow( p, k )*hyperg.val;
        }
    }
    return lca::ho_norm( nu, n, l )*sum/std::sqrt( 0.5*M_PI ); // [fm^{3/2}]
}
