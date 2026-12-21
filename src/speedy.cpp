#include "lca_error.h"
#include "log.h"
#include "speedy.h"

#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_exp.h>
#include <gsl/gsl_errno.h>
#include <vector>
using std::vector;
#include <iostream>
using std::cout;
using std::endl;
using std::cerr;
#include <cmath>
#include "correlation_functions.h"

//static public variable
speedy speedy::speedies( 35, 0.0015 );


speedy::speedy( int lmax, double delta)
    : lmax( lmax ), delta( delta )
{
    gsl_set_error_handler_off();
    rmax= 60;
    imax= floor( rmax/delta );
    rmax= (imax-1)*delta;
    lca::logger::debug() << "[Speedy] create exp " << endl;
    neg_exp= vector< double >( imax, 0 );
    gsl_sf_result exp;
    for( int i= 0; i < imax; i++ ) {
        int status= gsl_sf_exp_e( - i*delta, &exp );
        if( status ) {
            cerr << __LINE__ << __FILE__ << " errno " << status << endl;
        }
        neg_exp.at(i)= exp.val;
    }

    lca::logger::debug() << "[Speedy] create tensor " << endl;
    tensor= vector< double >( imax, 0 );
    for( int i= 0; i < imax; i++ ) {
        tensor.at(i)= tensor_fit( i*delta );
    }
    lca::logger::debug() << "[Speedy] create min_central hard and soft" << endl;
    min_central_Hard= vector< double >( imax, 0 );
    min_central_VMC= vector< double >( imax, 0 );
    for( int i= 0; i < imax; i++ ) {
        min_central_Hard.at(i) = min_central_fit_Hard( i*delta );
        min_central_VMC.at(i) = min_central_fit_VMC( i*delta );
    }
    lca::logger::debug() << "[Speedy] create spinisospin " << endl;
    spinisospin= vector< double >( imax, 0 );
    for( int i= 0; i < imax; i++ ) {
        spinisospin.at(i)= spinisospin_fit( i*delta );
    }

    lca::logger::debug() << "[Speedy] done. Functions discretized and ready to be evaluated trough interpolation " << endl;
}

void speedy::make_bessel()
{
    lca::logger::debug() << "[Speedy] create bessel " << endl;
//  bessel = vector<double> ( (lmax+1)*imax, 0 );
    bessel.reserve( (lmax+1)*3*imax ); //bessels up to 3 times rmax
//  cout << bessel.size() << endl;
    std::vector<double> array( lmax+1 ); // not a variable length array
    for( int i= 0; i < 3*imax; i++ ) {
        int status= gsl_sf_bessel_jl_array( lmax, i*delta, array.data() );
        if( status ) {
            cerr << "[Speedy] " << __LINE__ << __FILE__ << " errno " << status << endl;
        }
//  vector< double >::iterator it= bessel.begin();
//    cout << i*(lmax+1) << " " << i*(lmax+1)+lmax+1 << endl;
        bessel.insert( bessel.end(), array.begin(), array.end() );
//    vector< double > v(array, array + sizeof array / sizeof array[0] );
//    bessel.push_back( v );
//  cout << bessel.size() << " " << (i+1)*(lmax+1) <<  endl;
//  cout << array[3] << " " << bessel.at(i*(lmax+1)+3) << endl;
    }
//  cout << bessel.size() << endl;
}

speedy::~speedy()
{
    lca::logger::debug() << "[Speedy] speedy removed" << endl;
}

double speedy::get_bessel( int l, double r )
{
    std::call_once( bessel_once, &speedy::make_bessel, this );
    if( r > 3*rmax  ) {
        return gsl_sf_bessel_jl( l, r ); // beyond the table: exact function
    }
    if( l > lmax ) {
        throw lca::Error("speedy::get_bessel: l = " + std::to_string(l) + " exceeds lmax = " + std::to_string(lmax));
    }
    int intr= (int)(floor(r/delta));
    double y0, y1;

    y0= bessel.at( intr*(lmax+1)+ l );
    y1= bessel.at( (intr+1)*(lmax+1)+ l );
//  y0= bessel.at(intr).at(l);
//  y1= bessel.at(intr+1).at(l);
    double dy= y1-y0;
    double dr= r- intr*delta;

    double res= y0+ dy*dr/delta;
    return res;
}


double speedy::get_neg_exp( double r )
{
    if( r > rmax ) {
        return 0;
    }
    int intr= (int)(floor(r/delta));
    double y0, y1;
    y0= neg_exp.at(intr);
    y1= neg_exp.at(intr+1);
    double dy= y1-y0;
    double dr= r- intr*delta;

    double res= y0+ dy*dr/delta;
    return res;
}

double speedy::get_tensor( double r )
{
    if( r > rmax ) {
        return 0;
    }
    int intr= (int)(floor(r/delta));
    double y0, y1;
    y0= tensor.at( intr );
    y1= tensor.at( intr+1 );
    double dy= y1-y0;
    double dr= r- intr*delta;

    double res= y0+ dy*dr/delta;
    return res;
}

double speedy::get_min_central_Hard( double r )
{
    if( r > rmax ) {
        return 0;
    }
    int intr= (int)(floor(r/delta));
    double y0, y1;
    y0= min_central_Hard.at(intr);
    y1= min_central_Hard.at(intr+1);
    double dy= y1-y0;
    double dr= r- intr*delta;

    double res= y0+ dy*dr/delta;
    return res;
}

double speedy::get_min_central_VMC( double r )
{
    if( r > rmax ) {
        return 0;
    }
    int intr= (int)(floor(r/delta));
    double y0, y1;
    y0= min_central_VMC.at(intr);
    y1= min_central_VMC.at(intr+1);
    double dy= y1-y0;
    double dr= r- intr*delta;

    double res= y0+ dy*dr/delta;
    return res;
}

double speedy::get_spinisospin( double r )
{
    if( r > rmax ) {
        return 0;
    }
    int intr= (int)(floor(r/delta));
    double y0, y1;
    y0= spinisospin.at(intr);
    y1= spinisospin.at(intr+1);
    double dy= y1-y0;
    double dr= r- intr*delta;

    double res= y0+ dy*dr/delta;
    return res;
}

double speedy::spinisospin_fit2( double r )
{
    return speedies.get_spinisospin( r );
}

double speedy::tensor_fit2( double r )
{
    return speedies.get_tensor( r );
}

double speedy::min_central_fit2_Hard( double r )
{
    return speedies.get_min_central_Hard( r );
}

double speedy::min_central_fit2_VMC( double r )
{
    return speedies.get_min_central_VMC( r );
}
