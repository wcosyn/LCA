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
}

density_ob_integrand_cf::density_ob_integrand_cf( int A, double q, double(*f)(double), double nu, double pstep)
    : A( A ), pstep( pstep ), q(q) , f(f), nu(nu)
{
    //this->f=f;
    pmax= 10;
    max= int(pmax/pstep);
    nu75= pow( nu, 0.75 ); // fm^-3/2

    w= NULL; // only the reference version calculate_adaptive() needs it, allocated on first use

    // composite Gauss-Legendre nodes and weights on [0, upper]
    const integration::FixedGL& g = integration::cf_fixed;
    gsl_integration_glfixed_table* gl = gsl_integration_glfixed_table_alloc( g.order );
    const int npanel = (int)std::ceil( g.upper/g.panel - 1e-12 );
    const double h = g.upper/npanel;
    nodes.reserve( npanel*g.order );
    weights.reserve( npanel*g.order );
    for( int ip= 0; ip < npanel; ip++ ) {
        for( int j= 0; j < g.order; j++ ) {
            double x, wt;
            gsl_integration_glfixed_point( ip*h, (ip+1)*h, j, &x, &wt, gl );
            nodes.push_back( x );
            weights.push_back( wt );
        }
    }
    gsl_integration_glfixed_table_free( gl );
}

density_ob_integrand_cf::~density_ob_integrand_cf()
{
    map< int, vector< vector< bool >* >* >::iterator it1;
    for( it1=mapbools.begin(); it1 != mapbools.end(); it1++ ) {
        vector< vector< bool>* >* vecbools= it1->second;
        vector< vector< bool>* >::iterator it2;
        for( it2= vecbools->begin(); it2 != vecbools->end(); it2++ ) {
            delete (*it2);
        }
        delete vecbools;
    }
    map< int, vector< vector< double >* >* >::iterator it3;
    for( it3=mapintegrals.begin(); it3 != mapintegrals.end(); it3++ ) {
        vector< vector< double>* >* vecint= it3->second;
        vector< vector< double>* >::iterator it4;
        for( it4= vecint->begin(); it4 != vecint->end(); it4++ ) {
            delete (*it4);
        }
        delete vecint;
    }
    if( w ) {
        gsl_integration_workspace_free( w );
    }

}

/*
 * k and l are the order of the bessel functions
 * nA, lA, qn of the rel wave function
 */
double density_ob_integrand_cf::get_value( int k, int l, int nA, int lA, int intp )
{

    if( intp >= pmax/pstep ) {
        cerr << "p > pmax " << intp << " " << pmax/pstep << endl;
        return 0;
    }


    /*
     * The integrals over the bessels function is not analytically possible (I think, or it gets very complicated)
     * Probably and expansion of higher order bessel functions into sum of lower orders is possible and probably less integrals
     * need to be calculated.
     * Make a map with key, the k and l, because every k and l combinations gives a different result.
     */

    // is safe because never l > 99  :p
    int key = 100*k+l;
    map< int, vector< vector< bool >* >* >::iterator it;
    map< int, vector< vector<double>* >* >::iterator it2;

    it= mapbools.find( key );
    if( it == mapbools.end() ) {
        mapbools[key] = new vector< vector<bool>* >( 1, new vector< bool >( max, false) );
        mapintegrals[key] = new vector< vector<double>* >( 1, new vector< double >( max, 0) );
        it= mapbools.find( key );

    }
    it2= mapintegrals.find(key);

    vector< vector<bool>* >*  values_set= it->second;
    vector< vector<double>* >* values = it2->second;

    int imax = values_set->size()-1;
    //reserve more memory if needed
    while ( imax < 2*nA+lA ) {
        values->push_back( new vector< double> ( max, 0 ) );
        values_set->push_back( new vector< bool> ( max, false ) );
        imax++;
    }

    /*
     * The Laguerre polynomial in the WF is expanded in powers of R.
     * L_{nA}^{lA}(r^2) =  \sum_i^nA C_{nA,lA,i} R^(2i)
     * where C = laguerre_coeff(nA, lA, i)
     * Reason: this simplifies the integrals, and there are less integrals to calculate.
     */

    // calculate all missing powers needed here in one go: they share the table j_l(r P/sqrt(nu))
    {
        std::vector<uint> todo;
        for( int i= 0; i <= nA; i++ ) {
            if( !values_set->at(lA+2*i)->at(intp) ) {
                todo.push_back( lA+2*i );
            }
        }
        if( !todo.empty() ) {
            std::vector<double> res = calculate_powers( k, l, todo, intp );
            for( size_t j= 0; j < todo.size(); j++ ) {
                values->at(todo[j])->at(intp)= res[j];
                values_set->at(todo[j])->at(intp)= true;
            }
        }
    }

    double result= 0;

    for( int i= 0; i <= nA; i++ ) {
        /*
         * index= total power of R, R^lA * \sum_i R^(2i)
         */
        int index= lA+2*i; 
        double anli= laguerre_coeff( nA, lA, i ); //[]
        bool set= values_set->at(index)->at(intp);
        if( set == false ) {
            double newvalue= calculate_adaptive( k, l, index, intp);
            values->at(index)->at(intp)= newvalue;
            values_set->at(index)->at(intp)= true;
            result+= anli* newvalue;
        } else {
            result += anli* values->at(index)->at(intp);
        }
    }
    double N= ho_norm( nA, lA ) / nu75;  //normalisation + dimension factor of the integrand [fm^{3/2}]
    return N*result; // [fm^{3/2}] result of the complete chi integral
}

const std::vector<double>& density_ob_integrand_cf::get_grid( int k, int l, int nA, int lA )
{
    const long key = ((((long)k*64+l)*64+nA)*64+lA);
    // only the grid points that the radial rules use (P <= pmax of the rule): the points beyond are never read
    const double rule_pmax = std::max( integration::obmd_fixed.pmax, integration::wigner_fixed.pmax );
    const int need = std::min( max, (int)std::floor( rule_pmax/pstep + 1e-9 ) + 1 );
    std::map< long, std::vector<double> >::iterator it = grids.find( key );
    if( it == grids.end() || (int)it->second.size() < need ) { // (re)compute when a rule with a larger pmax was set after the first call
        std::vector<double> g( need );
        for( int i= 0; i < need; i++ ) {
            g[i]= get_value( k, l, nA, lA, i );
        }
        if( it == grids.end() ) {
            it= grids.insert( std::make_pair( key, g ) ).first;
        } else {
            it->second= g;
        }
    }
    return it->second;
}

/*
 * k and l are the order of the bessel functions
 * nA, lA, qn of the rel wave function
 */
double density_ob_integrand_cf::get_value( int k, int l, int nA, int lA, double p)
{
//  cout << nA << lA << l << k << endl;


    int intp= (int)(floor(p/pstep)); //index in grid
    //interpolate first order.
    double y0, y1;
    y0= get_value( k, l, nA, lA, intp );
    y1= get_value( k, l, nA, lA, intp+1 );
    double dy= y1-y0;
    double dp= p- intp*pstep;

    double res= y0+ dy*dp/pstep;
    return res;

}

namespace {
/**
 * @brief Per-thread cache of spherical Bessel tables on the quadrature nodes.
 *
 * j_l(r_n x) depends only on the order, the argument scale x and the nodes, not on the correlation function, so the
 * objects of one nucleus (and of all q values) share the tables. The cache is dropped when the nodes or the scale change.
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
    for( size_t j= 0; j < b.size(); j++ ) {
        m= std::max( m, std::fabs( b[j] ) );
    }
    size_t n = b.size();
    while( n > 0 && std::fabs( b[n-1] ) <= integration::cf_tail_cut*m ) {
        n--;
    }
    return n;
}
}

std::vector<double> density_ob_integrand_cf::calculate_powers( int k, int l, const std::vector<uint>& powers, int intp )
{
    const size_t n = nodes.size();
    const double sqrtnu = sqrt( nu );

    // per order k: w_n r_n^2 f(r_n/sqrt(nu)) exp(-r_n^2/2) j_k(r_n q sqrt2/sqrt(nu)) r_n^i for every power i (grown on demand)
    std::vector< std::vector<double> >& bp = base_pow[k];
    std::vector<size_t>& cut = base_cut[k];
    uint maxpow = 0;
    for( size_t m= 0; m < powers.size(); m++ ) {
        maxpow= std::max( maxpow, powers[m] );
    }
    if( bp.size() <= maxpow ) {
        if( bp.empty() ) {
            const std::vector<double>& jk = bessel_tables.get( nodes, k, q*M_SQRT2/sqrtnu );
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
    const std::vector<double>& jl = bessel_tables.get( nodes, l, pstep*intp/sqrtnu );

    std::vector<double> out( powers.size() );
    for( size_t m= 0; m < powers.size(); m++ ) {
        out[m]= lca::dot( &bp[powers[m]][0], &jl[0], cut[powers[m]] ); //dimensionless (the omitted tail is below integration::cf_tail_cut of the largest term)
    }
    return out;
}

double density_ob_integrand_cf::calculate_adaptive( int k, int l, uint i, int intp )
{
    if( !w ) {
        w= gsl_integration_workspace_alloc( integration::cf_hankel.limit );
    }
    double result;
    double p= pstep* intp;
    gsl_function F ;
    struct params_doic params = { k, l, i, sqrt(nu), p, q, f };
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
        cerr << "[ "  << i << ", " << k << ", " << l << ", " << q << ", " << p << "]" << std::endl;
        cerr << std::endl;
    }
    return result; //dimensionless
}


double density_ob_integrand_cf::integrand( double r, void* params )
{
    struct params_doic* p = (struct params_doic*) params;

    const double bessel1b = lca::sph_bessel_jl(p->l,r*p->P/p->sqrtnu); //dimensionless
    const double bessel2b = lca::sph_bessel_jl(p->k,r*p->q*M_SQRT2/p->sqrtnu); //dimensionless

    return bessel1b*bessel2b*gsl_pow_uint(r,p->i+2)* p->f(r/p->sqrtnu)* std::exp(-0.5*r*r); //dimensionless!


    /*
    double exp= speedy::speedies.get_neg_exp( 0.5*r*r );
    if( exp== 0) {
        return 0;
    }
    double bessel1b= speedy::speedies.get_bessel( l, r*P/sqrtnu );
    double bessel2b= speedy::speedies.get_bessel( k, r*q*M_SQRT2/sqrtnu );


    return  bessel1b* bessel2b* gsl_pow_uint(r, i+2)* (*f)(r/sqrtnu)* exp;*/
}

