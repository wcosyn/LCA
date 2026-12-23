#include "density_ob_integrand_cf.h"
#include "integration_params.h"
#include "sphbessel.h"
#include "dot.h"
#include <algorithm>
#include <cmath>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_exp.h>
#include <gsl/gsl_integration.h>
#include <vector>
using std::vector;
#include <map>
using std::map;
#include <cmath>
#include <iostream>
#include <iomanip>
using std::endl;
using std::cerr;

namespace integration {
FixedGL cf_fixed = { 12., 0.25, 12 };
double cf_tail_cut = 1e-13;
FixedGL com_fixed = { 9., 1., 10 };

void composite_nodes( const FixedGL& rule, std::vector<double>& nodes, std::vector<double>& weights )
{
    gsl_integration_glfixed_table* gl = gsl_integration_glfixed_table_alloc( rule.order );
    const int npanel = (int)std::ceil( rule.upper/rule.panel - 1e-12 );
    const double h = rule.upper/npanel;
    nodes.clear();
    weights.clear();
    nodes.reserve( npanel*rule.order );
    weights.reserve( npanel*rule.order );
    for( int ip= 0; ip < npanel; ip++ ) {
        for( int j= 0; j < rule.order; j++ ) {
            double x, wt;
            gsl_integration_glfixed_point( ip*h, (ip+1)*h, j, &x, &wt, gl );
            nodes.push_back( x );
            weights.push_back( wt );
        }
    }
    gsl_integration_glfixed_table_free( gl );
}
}

density_ob_integrand_cf::density_ob_integrand_cf( int /*A*/, double p, double(*f)(double), double nu )
    : p( p ), nu( nu ), f( f ) // in the order of declaration
{
    nu75= pow( nu, 0.75 ); // fm^-3/2

    w= nullptr; // only the reference version calculate_adaptive() needs it, allocated on first use

    integration::composite_nodes( integration::cf_fixed, nodes, weights );
    com= integration::com_fixed;
    integration::composite_nodes( com, com_x, com_w );
}

density_ob_integrand_cf::~density_ob_integrand_cf()
{
    if( w ) {
        gsl_integration_workspace_free( w );
    }

}

const std::vector<double>& density_ob_integrand_cf::get_com_values( int k, int l, int nA, int lA )
{
    const long key = ((((long)k*64+l)*64+nA)*64+lA);
    const size_t* idx = com_index.find( key );
    if( idx ) {
        return com_store[*idx];
    }
    // the integrals per power of r, shared by all (nA, lA)
    std::vector< std::vector<double> >& integrals = com_integrals[100*k+l]; // never l > 99
    if( (int)integrals.size() <= lA+2*nA ) {
        integrals.resize( lA+2*nA+1 );
    }
    std::vector<uint> todo;
    for( int i= 0; i <= nA; i++ ) {
        if( integrals[lA+2*i].empty() ) {
            todo.push_back( lA+2*i );
            integrals[lA+2*i].resize( com_x.size() );
        }
    }
    if( !todo.empty() ) {
        for( size_t m= 0; m < com_x.size(); m++ ) {
            const std::vector<double> res = calculate_powers( k, l, todo, com_x[m]*sqrt(nu) );
            for( size_t j= 0; j < todo.size(); j++ ) {
                integrals[todo[j]][m]= res[j];
            }
        }
    }
    std::vector<double> g( com_x.size(), 0. );
    const double N= lca::ho_norm( nA, lA ) / nu75; // normalisation + dimension factor [fm^{3/2}]
    for( int i= 0; i <= nA; i++ ) {
        const double c = N*lca::laguerre_coeff( nA, lA, i );
        const std::vector<double>& row = integrals[lA+2*i];
        for( size_t m= 0; m < g.size(); m++ ) {
            g[m]+= c*row[m];
        }
    }
    com_store.push_back( g );
    com_index.insert( key, com_store.size()-1 );
    return com_store.back();
}

double density_ob_integrand_cf::evaluate( int k, int l, int nA, int lA, double P )
{
    std::vector<uint> powers;
    for( int i= 0; i <= nA; i++ ) {
        powers.push_back( lA+2*i );
    }
    const std::vector<double> res = calculate_powers( k, l, powers, P );
    double result = 0.;
    for( int i= 0; i <= nA; i++ ) {
        result+= lca::laguerre_coeff( nA, lA, i )*res[i];
    }
    return result*lca::ho_norm( nA, lA )/nu75;
}

/*
 * k and l are the order of the bessel functions
 * nA, lA, qn of the rel wave function
 */

namespace {
/**
 * @brief Per-thread cache of spherical Bessel tables on the quadrature nodes.
 *
 * j_l(r_n x) depends only on the order, the argument scale x and the nodes, not on the correlation function, so the
 * objects of one nucleus (and of all p values) share the tables. The cache is dropped when the nodes or the scale change.
 */
struct BesselTables {
    std::vector<double> nodes_sig;                 ///< nodes the tables belong to (compared by size and first/last values)
    std::map< std::pair<int,long>, std::vector<double> > tables; ///< key (order, round(x*1e9)) -> j_l(r_n x)
    /// @return the table, computed when missing
    const std::vector<double>& get( const std::vector<double>& nodes, int l, double x ) {
        if( nodes_sig.size() != nodes.size() || nodes_sig.empty() || nodes_sig.back() != nodes.back() || nodes_sig[1] != nodes[1] ) {
            tables.clear();
            nodes_sig= nodes;
        }
        const std::pair<int,long> key( l, std::lround( x*1e9 ) );
        std::map< std::pair<int,long>, std::vector<double> >::iterator it = tables.find( key );
        if( it == tables.end() ) {
            std::vector<double> t( nodes.size() );
            for( size_t j= 0; j < nodes.size(); j++ ) {
                t[j]= lca::sph_bessel_jl( l, nodes[j]*x );
            }
            it= tables.insert( std::make_pair( key, t ) ).first;
        }
        return it->second;
    }
};
thread_local BesselTables bessel_tables;
}

namespace {
/**
 * @brief Number of leading entries of a row that matter: everything after the last entry with |b| > cf_tail_cut * max|b| is dropped.
 * The spherical Bessel functions are bounded by 1, so the dropped part of the dot product is at most n * cf_tail_cut * max|b|.
 */
size_t tail_cut( const std::vector<double>& b )
{
    double m = 0.;
    for( double x : b ) {
        m= std::max( m, std::fabs( x ) );
    }
    size_t n = b.size();
    while( n > 0 && std::fabs( b[n-1] ) <= integration::cf_tail_cut*m ) {
        n--;
    }
    return n;
}
}

std::vector<double> density_ob_integrand_cf::calculate_powers( int k, int l, const std::vector<uint>& powers, double P )
{
    const size_t n = nodes.size();
    const double sqrtnu = sqrt( nu );

    // per order k: w_n r_n^2 f(r_n/sqrt(nu)) exp(-r_n^2/2) j_k(r_n p sqrt2/sqrt(nu)) r_n^i for every power i (grown on demand)
    std::vector< std::vector<double> >& bp = base_pow[k];
    std::vector<size_t>& cut = base_cut[k];
    uint maxpow = 0;
    for( unsigned int power : powers ) {
        maxpow= std::max( maxpow, power );
    }
    if( bp.size() <= maxpow ) {
        if( bp.empty() ) {
            const std::vector<double>& jk = bessel_tables.get( nodes, k, p*M_SQRT2/sqrtnu );
            std::vector<double> b( n );
            for( size_t j= 0; j < n; j++ ) {
                const double r = nodes[j];
                b[j]= weights[j]*r*r*f( r/sqrtnu )*std::exp( -0.5*r*r )*jk[j];
            }
            bp.push_back( b );
            cut.push_back( tail_cut( b ) );
        }
        while( bp.size() <= maxpow ) {
            const std::vector<double>& prev = bp.back();
            std::vector<double> t( n );
            for( size_t j= 0; j < n; j++ ) {
                t[j]= prev[j]*nodes[j];
            }
            bp.push_back( t );
            cut.push_back( tail_cut( t ) );
        }
    }

    // j_l(r_n P/sqrt(nu)) shared by all powers
    const std::vector<double>& jl = bessel_tables.get( nodes, l, P/sqrtnu );

    std::vector<double> out( powers.size() );
    for( size_t m= 0; m < powers.size(); m++ ) {
        out[m]= lca::dot( &bp[powers[m]][0], &jl[0], cut[powers[m]] ); //dimensionless (the omitted tail is below integration::cf_tail_cut of the largest term)
    }
    return out;
}

double density_ob_integrand_cf::calculate_adaptive( int k, int l, uint i, double P )
{
    if( !w ) {
        w= gsl_integration_workspace_alloc( integration::cf_hankel.limit );
    }
    double result;
    gsl_function F ;
    struct params_doic params = { k, l, i, sqrt(nu), P, p, f };
    F.function = &integrand;
    F.params = &params;
//  double result, abserr;
    double abserr;
//  int succes = gsl_integration_qagiu( &F, 0, 1e-8, 1e-3, 20000, w, &result, &abserr );
    // arguments of gsl_integration_qag( function, lowerb, upperb, epsabs, epsrel, limit, key, workspace, result, error
    //int succes = gsl_integration_qag( &F, 0, 10, 1e-8, 1e-4, 10000, 3, w, &result, &abserr );
    // arguments of gsl_integration_qagiu : function, lowerb, epsabs, epsrel, limit, workspace, result, error
    //int succes = gsl_integration_qagiu( &F, 0, 0., 1e-4, 50000, w, &result, &abserr );
    int succes = gsl_integration_qag( &F, 0, integration::cf_hankel_upper, integration::cf_hankel.epsabs, integration::cf_hankel.epsrel, integration::cf_hankel.limit, integration::cf_hankel.key, w, &result, &abserr );
    if( succes ) {
        cerr << "[density_ob_integrand_cf::calculate] integration failed with code : " << succes << " = " << gsl_strerror(succes) << endl;
        cerr << "[density_ob_integrand_cf::calculate] result, abserr, relerr = " << std::scientific << std::setprecision(2) << result << ", " << abserr << ", " << abserr/result << std::endl;
        cerr << "[density_ob_integrand_cf::calculate] parameters [rpower, bessel1, bessel2, p, P] : ";
        cerr << "[ "  << i << ", " << k << ", " << l << ", " << p << ", " << P << "]" << std::endl;
        cerr << std::endl;
    }
    return result; //dimensionless
}


double density_ob_integrand_cf::integrand( double r, void* params )
{
    struct params_doic* par = (struct params_doic*) params;

    const double bessel1b = lca::sph_bessel_jl(par->l,r*par->P/par->sqrtnu); //dimensionless
    const double bessel2b = lca::sph_bessel_jl(par->k,r*par->p*M_SQRT2/par->sqrtnu); //dimensionless

    return bessel1b*bessel2b*gsl_pow_uint(r,par->i+2)* par->f(r/par->sqrtnu)* std::exp(-0.5*r*r); //dimensionless!


    /*
    double exp= speedy::speedies.get_neg_exp( 0.5*r*r );
    if( exp== 0) {
        return 0;
    }
    double bessel1b= speedy::speedies.get_bessel( l, r*P/sqrtnu );
    double bessel2b= speedy::speedies.get_bessel( k, r*p*M_SQRT2/sqrtnu );


    return  bessel1b* bessel2b* gsl_pow_uint(r, i+2)* (*f)(r/sqrtnu)* exp;*/
}

