#include "mean_field.h"
#include "correlation_functions.h"
#include "lca_error.h"
#include "log.h"
#include "pair_waves.h"
#include "shell.h"
#include "threej.h"

#include <algorithm>
#include <cmath>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <limits>

namespace lca {

namespace {

const double HBARC = 197.327; // [MeV fm]

/// Reduced mass [MeV] of a nucleon and the other A-1 nucleons
double reduced_mass( int A, Species species )
{
    return 1./( 1./( species == Species::Proton? 938.272 : 939.566 )+1./( ( A-1 )*931.494 ) );
}

/// Number of shells with nucleons
int occupied_shells( int nucleons )
{
    if( nucleons == 0 ) return 0;
    int last, capacity;
    Shell::get_shell_max( nucleons, last, capacity );
    return last+1;
}

/**
 * @brief Eigenvalues and eigenvectors of p^2/(2 mu) + V in the oscillator functions n = 0 ... size-1.
 * @param l orbital angular momentum
 * @param nu [fm^-2] oscillator parameter
 * @param mass [MeV] reduced mass
 * @param r rule for the integrals of the potential
 * @param potential [MeV] at the nodes
 * @param size number of functions
 * @param[out] values [MeV] sorted eigenvalues
 * @return the eigenvectors, [state][n]
 */
std::vector<MeanField::Expansion> diagonalise( int l, double nu, double mass, const Nodes& r, const std::vector<double>& potential, int size, std::vector<double>& values )
{
    std::vector<std::vector<double>> R( size ); // r R_nl(r)
    for( int n= 0; n < size; n++ ) {
        for( double x : r.x ) R[n].push_back( x*uncorrelatedradialwf( n, l, x, nu ) );
    }
    gsl_matrix* H = gsl_matrix_alloc( size, size );
    const double unit = 0.5*HBARC*HBARC/mass*nu; // kinetic energy: tridiagonal
    for( int n= 0; n < size; n++ ) {
        for( int m= 0; m <= n; m++ ) {
            double h= n == m? unit*( 2*n+l+1.5 ) : n == m+1? unit*std::sqrt( n*( n+l+0.5 ) ) : 0.;
            for( size_t i= 0; i < r.x.size(); i++ ) h+= r.w[i]*R[n][i]*R[m][i]*potential[i];
            gsl_matrix_set( H, n, m, h );
            gsl_matrix_set( H, m, n, h );
        }
    }
    gsl_vector* E = gsl_vector_alloc( size );
    gsl_matrix* C = gsl_matrix_alloc( size, size );
    gsl_eigen_symmv_workspace* w = gsl_eigen_symmv_alloc( size );
    gsl_eigen_symmv( H, E, C, w );
    gsl_eigen_symmv_sort( E, C, GSL_EIGEN_SORT_VAL_ASC );
    std::vector<MeanField::Expansion> vectors( size );
    values.clear();
    for( int k= 0; k < size; k++ ) {
        values.push_back( gsl_vector_get( E, k ) );
        for( int n= 0; n < size; n++ ) vectors[k].push_back( gsl_matrix_get( C, n, k ) );
        if( vectors[k][k] < 0. ) { // close to the oscillator function
            for( double& c : vectors[k] ) c= -c;
        }
    }
    gsl_eigen_symmv_free( w );
    gsl_matrix_free( C );
    gsl_matrix_free( H );
    gsl_vector_free( E );
    return vectors;
}

} // namespace

double WoodsSaxon::R( int A ) const { return radius*std::cbrt( double( A ) )+offset; }

double WoodsSaxon::depth( int A ) const { return V+V_surface/std::cbrt( double( A ) ); }

WoodsSaxon WoodsSaxon::fitted( bool hard )
{
    const WoodsSaxon standard;
    WoodsSaxon w;
    w.V = hard ? 50.7862 : 50.0206;
    w.kappa = hard ? 0.6776 : 0.6782;
    w.radius = hard ? 1.2225 : 1.2409;
    w.offset = hard ? 0.4807 : 0.3386;
    w.a = hard ? 0.6573 : 0.6137;
    w.V_surface = hard ? -13.9672 : -9.5457;
    w.lambda = standard.lambda*standard.V/w.V;
    return w;
}

double woods_saxon_potential( const WoodsSaxon& w, int A, int Z, Species species, int l, int two_j, double r )
{
    const bool proton = species == Species::Proton;
    // t.T of the nucleon and the other A-1 nucleons (2Tz = N-Z), isospin T of the nucleus as small as possible
    const int excess = A-2*Z; // N-Z
    const double factor = excess == 0? 3. : excess > 0? ( proton? excess+3. : 1.-excess ) : ( proton? excess+1. : 3.-excess );
    const double V0 = w.depth( A )*( 1.+w.kappa*factor/A ), size = std::cbrt( double( A ) ), R = w.R( A ), Rso = w.radius_so*size;
    const double mass = reduced_mass( A, species ), VSO = 0.5*w.lambda*w.V*HBARC*HBARC/( mass*mass );
    const double ls = 0.5*( 0.25*two_j*( two_j+2. )-l*( l+1. )-0.75 );
    const double edge = 1./( 2.+2.*std::cosh( ( r-Rso )/w.a ) ); // exp/(1+exp)^2
    double v= -V0/( 1.+std::exp( ( r-R )/w.a ) )-VSO*ls*edge/( r*w.a );
    if( proton ) {
        const double e2 = ( Z-1 )*HBARC/137.036;
        v+= r > R? e2/r : 0.5*e2*( 3.*R*R-r*r )/( R*R*R );
    }
    return v;
}

MeanField::MeanField( const std::array<std::vector<Expansion>, 2>& functions, double nu, const std::string& name ) : functions( functions ), oscillator_nu( nu ), label( name )
{
    if( functions[0].empty() && functions[1].empty() ) throw Error( "MeanField: no functions" );
    for( const std::vector<Expansion>& list : functions ) {
        if( list.size() > Shell::shells.size() ) throw Error( "MeanField: more functions than shells" );
        for( size_t a= 0; a < list.size(); a++ ) {
            for( size_t b= 0; b <= a; b++ ) {
                if( Shell::shells[a].getL() != Shell::shells[b].getL() || Shell::shells[a].getTwo_j() != Shell::shells[b].getTwo_j() ) continue;
                double overlap= 0.;
                for( size_t n= 0; n < std::min( list[a].size(), list[b].size() ); n++ ) overlap+= list[a][n]*list[b][n];
                if( !( std::fabs( overlap-( a == b? 1. : 0. ) ) < 1e-9 ) )
                    throw Error( "MeanField: the functions of the shells "+Shell::shells[a].name()+" and "+Shell::shells[b].name()+" are not orthonormal, overlap "+std::to_string( overlap ) );
            }
        }
    }
}

MeanField MeanField::woods_saxon( int A, int Z, double nu, int quanta, const WoodsSaxon& w, const std::string& name )
{
    std::array<std::vector<Expansion>, 2> functions;
    std::array<std::vector<double>, 2> energies;
    const double R = w.R( A ); // the Coulomb potential has a kink in its second derivative there
    const double end = std::max( R, std::sqrt( ( 2.*quanta+3. )/nu ) )+7./std::sqrt( nu ); // the oscillator functions vanish beyond
    Nodes r = gauss_legendre( 200, 0., R );
    const Nodes outside = gauss_legendre( 300, R, end );
    r.x.insert( r.x.end(), outside.x.begin(), outside.x.end() );
    r.w.insert( r.w.end(), outside.w.begin(), outside.w.end() );
    for( Species species : { Species::Proton, Species::Neutron } ) {
        const int t = int( species );
        for( int i= 0; i < occupied_shells( species == Species::Proton? Z : A-Z ); i++ ) {
            const Shell& s = Shell::shells[i];
            const int size = ( quanta-s.getL() )/2+1;
            if( quanta < 2*s.getN()+s.getL() ) throw Error( "MeanField: oscillator functions up to "+std::to_string( quanta )+" quanta are not enough for the shell "+s.name() );
            std::vector<double> potential, values;
            for( double x : r.x ) potential.push_back( woods_saxon_potential( w, A, Z, species, s.getL(), s.getTwo_j(), x ) );
            const std::vector<Expansion> vectors = diagonalise( s.getL(), nu, reduced_mass( A, species ), r, potential, size, values );
            const std::string label = ( t == 0? "proton " : "neutron " )+s.name();
            if( values[s.getN()] >= 0. ) throw Error( "MeanField: the "+label+" shell is not bound in the Woods-Saxon potential (A = "+std::to_string( A )+", Z = "+std::to_string( Z )+")" );
            logger::debug() << "[MeanField] " << label << ": " << values[s.getN()] << " MeV" << std::endl;
            functions[t].push_back( vectors[s.getN()] );
            energies[t].push_back( values[s.getN()] );
        }
    }
    MeanField result( functions, nu, name );
    result.energies= energies;
    return result;
}

MeanField::Expansion MeanField::expansion( Species species, int shell ) const
{
    if( oscillator() ) {
        Expansion c( Shell::shells.at( shell ).getN()+1, 0. );
        c.back()= 1.;
        return c;
    }
    const std::vector<Expansion>& list = functions[int( species )];
    if( shell < 0 || shell >= (int)list.size() ) throw Error( "MeanField: no function for shell number "+std::to_string( shell ) );
    return list[shell];
}

double MeanField::energy( Species species, int shell ) const
{
    const std::vector<double>& list = energies[int( species )];
    return shell >= 0 && shell < (int)list.size()? list[shell] : std::numeric_limits<double>::quiet_NaN();
}

IsoMatrixElement MeanField::sum_over_pairs( int A, int Z, const std::function<double( const Expansion&, int )>& value ) const
{
    std::array<double, 2> sum = {{ 0., 0. }};
    const std::array<int, 2> number = {{ Z, A-Z }};
    for( int t= 0; t < 2; t++ ) {
        for( int shell= 0, left= number[t]; left > 0; shell++ ) {
            const int nucleons = std::min( left, Shell::shells.at( shell ).getTwo_j()+1 );
            sum[t]+= nucleons*value( expansion( Species( t ), shell ), Shell::shells[shell].getL() );
            left-= nucleons;
        }
    }
    const int N = A-Z;
    return IsoMatrixElement( ( Z-1 )*sum[0], ( N-1 )*sum[1], N*sum[0], Z*sum[1] );
}

MeanField::Centre MeanField::centre_of_mass( int A, int Z, int sign ) const
{
    struct Occupied {
        Expansion c;
        int l, two_j, nucleons;
    };
    const std::array<int, 2> number = {{ Z, A-Z }};
    std::array<double, 2> X = {{ 0., 0. }}; // <(sum of r)^2> of a species
    for( int t= 0; t < 2; t++ ) {
        std::vector<Occupied> shells;
        for( int shell= 0, left= number[t]; left > 0; shell++ ) {
            const Shell& s = Shell::shells.at( shell );
            const Occupied a = { expansion( Species( t ), shell ), s.getL(), s.getTwo_j(), std::min( left, s.getTwo_j()+1 ) };
            left-= a.nucleons;
            X[t]+= a.nucleons*mean_square( a.c, a.l, sign );
            for( const Occupied& b : shells ) { // exchange, both orders
                if( std::abs( a.l-b.l ) != 1 ) continue;
                const double radial = a.l < b.l ? dipole( a.c, a.l, b.c, sign ) : dipole( b.c, b.l, a.c, sign );
                const double angular = threej::local().get( a.two_j, 2, b.two_j, 1, 0, -1 );
                X[t]-= 2.*a.nucleons*b.nucleons*radial*radial*angular*angular;
            }
            shells.push_back( a );
        }
    }
    Centre result;
    result.all = ( X[0]+X[1] )/A/A;
    result.p = number[0] > 0 ? 2.*X[0]/number[0]/A-result.all : 0.;
    result.n = number[1] > 0 ? 2.*X[1]/number[1]/A-result.all : 0.;
    return result;
}

double radial_function( const MeanField::Expansion& c, int l, double nu, double r )
{
    std::vector<double> R( c.size() );
    oscillator( (int)c.size()-1, l, r, nu, R.data() );
    double sum= 0.;
    for( size_t n= 0; n < c.size(); n++ ) sum+= c[n]*R[n];
    return sum;
}

double momentum_function( const MeanField::Expansion& c, int l, double nu, double p )
{
    MeanField::Expansion transformed( c ); // the Bessel transform of R_nl is (-1)^n R_nl(p) with 1/nu
    for( size_t n= 1; n < c.size(); n+= 2 ) transformed[n]= -c[n];
    return radial_function( transformed, l, 1./nu, p );
}

double mean_square( const MeanField::Expansion& c, int l, int sign )
{
    double sum= 0.;
    for( size_t n= 0; n < c.size(); n++ ) {
        sum+= c[n]*c[n]*( 2.*n+l+1.5 );
        if( n > 0 ) sum+= 2.*sign*c[n]*c[n-1]*std::sqrt( n*( n+l+0.5 ) );
    }
    return sum;
}

double dipole( const MeanField::Expansion& c, int l, const MeanField::Expansion& d, int sign )
{
    double sum= 0.;
    for( size_t n= 0; n < c.size(); n++ ) {
        if( n < d.size() ) sum+= c[n]*d[n]*std::sqrt( n+l+1.5 );
        if( n > 0 && n-1 < d.size() ) sum+= sign*c[n]*d[n-1]*std::sqrt( double( n ) );
    }
    return sum;
}

}
