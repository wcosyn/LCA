#include "kinenergy_iso_ob.h"

#include "correlation_functions.h"
#include <cmath>
#include <iostream>
using std::cout;
using std::endl;

kinenergy_iso_ob::kinenergy_iso_ob(NucleusIso* nucleus, const IsoMatrixElement &norm, double nu1, double nu2, bool hard, bool central, bool tensor, bool isospin)
    : operator_virtual_iso_ob( nucleus, norm, nu1, nu2, hard, central, tensor, isospin)
{
    init_tables();
    if( nucleus->getN() != nucleus->getZ() )
        cout << "[kinenergy_iso_ob] note: N != Z, the proton/neutron split of the np contribution is approximate (see class documentation)" << endl;
}

void kinenergy_iso_ob::init_tables()
{
    const double sqrtnu= sqrt(nu);
    for( int i= 0; i < 11; i++ ) {
        // division because of the dimensionless variable x in D.19 PhD Vanhalst
        central_pow_norm[i]= get_central_pow( i, hard )/ pow( sqrtnu, i );
        tensor_pow_norm[i]= get_tensor_pow( i )/ pow( sqrtnu, i );
        spinisospin_pow_norm[i]= get_spinisospin_pow( i )/ pow( sqrtnu, i );
    }
    exp_c= get_central_exp( hard )/nu;
    exp_t= get_tensor_exp()/nu;
    exp_s= get_spinisospin_exp()/nu;
}

void kinenergy_iso_ob::nunorm(double nu1, double nu2, IsoMatrixElement newnorm)
{
    const double hbaromega= nu1* pow( A, -1./3. ) - nu2* pow( A, -2./3. );
    nu= 938.* hbaromega/ 197.327/ 197.327;
    norm= newnorm;
    init_tables();
}

double kinenergy_iso_ob::ho_kinetic(int n1, int n2, int l) const
{
    if( n1 == n2 ) return ( 2*n1+ l+ 1.5 )* nu;
    if( n1 == n2+ 1 ) return sqrt( n1* ( n2+ l+ 1.5 ) )* nu;
    if( n2 == n1+ 1 ) return sqrt( n2* ( n1+ l+ 1.5 ) )* nu;
    return 0.;
}

double kinenergy_iso_ob::get_me( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& link)
{
    struct kin_ob_params* kop= (struct kin_ob_params*) params;
    if( pc1.getS() != pc2.getS() ) return 0.;
    if( kop->nA > -1 && pc1.getn() != kop->nA ) return 0.;
    if( kop->nB > -1 && pc2.getn() != kop->nB ) return 0.;
    if( kop->lA > -1 && pc1.getl() != kop->lA ) return 0.;
    if( kop->lB > -1 && pc2.getl() != kop->lB ) return 0.;
    // The kinetic energy operator is isoscalar: only equal T contributes. (The proton-neutron difference in np pairs
    // would couple T=0 and T=1, that term is not implemented, see the class description.)
    if( pc1.getT() != pc2.getT() ) return 0.;
    if( pc1.getj() != pc2.getj() ) return 0.;
    if( pc1.getmj() != pc2.getmj() ) return 0.;
    if( pc1.getL() != pc2.getL() ) return 0.;
    if( pc1.getML() != pc2.getML() ) return 0.;
    if( pc1.getl() != pc2.getl() ) return 0.;

    const int n1= pc1.getn(), n2= pc2.getn(), N1= pc1.getN(), N2= pc2.getN();
    const int l= pc1.getl(), L= pc1.getL();
    double me= 0.;
    if( n1 == n2 ) me+= ho_kinetic( N1, N2, L );  // cm kinetic energy, relative state unchanged
    if( N1 == N2 ) me+= ho_kinetic( n1, n2, l );  // relative kinetic energy, cm state unchanged
    return me;
}

double kinenergy_iso_ob::one_sided_radial(int n1, int l1, int n2, int l2, bool equalN, double kin_cm, const double* powers, int nlambda, double expo) const
{
    double sum= 0.;
    for( int i= 0; i < n1+1; i++ ) {
        const double anli= laguerre_coeff( n1, l1, i );
        for( int j= 0; j < n2+1; j++ ) {
            const double anlj= laguerre_coeff( n2, l2, j );
            for( int lambda= 0; lambda < nlambda; lambda++ ) {
                const double alambda= powers[lambda];
                // Term 1, the cm kinetic energy
                int N= -3-2*i-2*j-lambda-l1-l2;
                sum+= 0.5* kin_cm* anli* anlj* alambda* hiGamma( 3+2*i+2*j+lambda+l1+l2 )* pow( 1.+expo, 0.5*N );
                // Term 2, the relative kinetic energy (only for equal cm states)
                if( equalN ) {
                    const int k= l1;
                    const double e= 0.5+expo;
                    N= 2*j+l2+lambda;     // power of r of the correlated function times the ket
                    const double ea= 0.5;
                    const int Na= 2*i+l1; // power of r of the bra
                    const double fint=
                        ( ea*ea*(k+k*k-N*(N+1)) + e*e*(k+k*k-Na*(Na+1))
                          + e*ea*( 3+2*k*(1+k)+ 3*N+ 3*Na+ 2*N*Na ) )
                        * hiGamma( 1+N+Na )/ pow( sqrt(e+ea), 5+N+Na );
                    sum+= 0.5* nu* anli* anlj* alambda* fint;
                }
            }
        }
    }
    return sum* ho_norm( n1, l1 )* ho_norm( n2, l2 );
}

double kinenergy_iso_ob::get_me_corr_right( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& link)
{
    struct kin_ob_params* kop= (struct kin_ob_params*) params;
    if( pc1.getS() != pc2.getS() ) return 0.;
    if( kop->nA > -1 && pc1.getn() != kop->nA ) return 0.;
    if( kop->nB > -1 && pc2.getn() != kop->nB ) return 0.;
    if( kop->lA > -1 && pc1.getl() != kop->lA ) return 0.;
    if( kop->lB > -1 && pc2.getl() != kop->lB ) return 0.;
    // the correlation operators do not change S, j, m_j, T, L, M_L
    if( pc1.getT() != pc2.getT() ) return 0.;
    if( pc1.getj() != pc2.getj() ) return 0.;
    if( pc1.getmj() != pc2.getmj() ) return 0.;
    if( pc1.getL() != pc2.getL() ) return 0.;
    if( pc1.getML() != pc2.getML() ) return 0.;

    const int l1= pc1.getl(), l2= pc2.getl(), n1= pc1.getn(), n2= pc2.getn();
    const int N1= pc1.getN(), N2= pc2.getN(), L= pc1.getL();
    const int S= pc1.getS(), j= pc1.getj(), T= pc1.getT();
    // cm kinetic energy, zero (together with the relative one) unless the cm states differ by at most one quantum
    if( N1 != N2 && N1 != N2+ 1 && N2 != N1+ 1 ) return 0.;
    const double kin_cm= ho_kinetic( N1, N2, L );
    const bool equalN= ( N1 == N2 );

    double sum= 0.;
    double cen, ten, iso;
    if( bcentral && get_central_me( l1, l2, cen ) )
        sum-= cen* one_sided_radial( n1, l1, n2, l2, equalN, kin_cm, central_pow_norm, 11, exp_c );
    if( tensor && get_tensor_me( l1, l2, S, j, T, ten ) )
        sum+= ten* one_sided_radial( n1, l1, n2, l2, equalN, kin_cm, tensor_pow_norm, 10, exp_t );
    if( spinisospin && get_spinisospin_me( l1, l2, S, T, iso ) )
        sum+= iso* one_sided_radial( n1, l1, n2, l2, equalN, kin_cm, spinisospin_pow_norm, 11, exp_s );
    return sum;
}

double kinenergy_iso_ob::get_me_corr_left( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& link)
{
    // <pc1| l^dagger T |pc2> is the hermitian conjugate of <pc2| T l |pc1> (real, symmetric kinetic operator)
    struct kin_ob_params* kop= (struct kin_ob_params*) params;
    struct kin_ob_params swapped= { kop->nB, kop->lB, kop->nA, kop->lA };
    return get_me_corr_right( pc2, pc1, &swapped, link );
}

double kinenergy_iso_ob::get_me_corr_both( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& link)
{
    struct kin_ob_params* kop= (struct kin_ob_params*) params;
    if( pc1.getS() != pc2.getS() ) return 0.;
    if( kop->nA > -1 && pc1.getn() != kop->nA ) return 0.;
    if( kop->nB > -1 && pc2.getn() != kop->nB ) return 0.;
    if( kop->lA > -1 && pc1.getl() != kop->lA ) return 0.;
    if( kop->lB > -1 && pc2.getl() != kop->lB ) return 0.;
    if( pc1.getT() != pc2.getT() ) return 0.;
    if( pc1.getj() != pc2.getj() ) return 0.;
    if( pc1.getmj() != pc2.getmj() ) return 0.;
    if( pc1.getL() != pc2.getL() ) return 0.;
    if( pc1.getML() != pc2.getML() ) return 0.;

    const int l1= pc1.getl(), l2= pc2.getl(), n1= pc1.getn(), n2= pc2.getn();
    const int N1= pc1.getN(), N2= pc2.getN(), L= pc1.getL();
    const int S= pc1.getS(), j= pc1.getj(), T= pc1.getT();
    if( N1 != N2 && N1 != N2+ 1 && N2 != N1+ 1 ) return 0.;
    const double kin_cm= ho_kinetic( N1, N2, L );
    const bool equalN= ( N1 == N2 );

    // the three correlation functions: central (sign -), tensor (+), spin-isospin (+), see norm_iso_ob::get_me_corr_both
    const bool on[3]= { bcentral, tensor, spinisospin };
    const double* pw[3]= { central_pow_norm, tensor_pow_norm, spinisospin_pow_norm };
    const double ex[3]= { exp_c, exp_t, exp_s };
    const double sgn[3]= { -1., 1., 1. };

    double sum= 0.;
    for( int k= j-1; k <= j+1; k++ ) {
        if( k < 0 ) continue;
        // angular-spin-isospin matrix elements of the correlation operators between the relative states of bra (l1) and ket (l2) and intermediate k
        double m1[3], m2[3];
        get_central_me( k, l1, m1[0] );
        get_central_me( k, l2, m2[0] );
        get_tensor_me( k, l1, S, j, T, m1[1] );
        get_tensor_me( k, l2, S, j, T, m2[1] );
        get_spinisospin_me( k, l1, S, T, m1[2] );
        get_spinisospin_me( k, l2, S, T, m2[2] );

        for( int i= 0; i < n1+1; i++ ) {
            const double anli= laguerre_coeff( n1, l1, i );
            for( int jj= 0; jj < n2+1; jj++ ) {
                const double anlj= laguerre_coeff( n2, l2, jj );
                for( int lambdai= 0; lambdai < 11; lambdai++ ) {
                    for( int lambdaj= 0; lambdaj < 11; lambdaj++ ) {
                        const int Ni= 2*i+l1+lambdai;   // power of r of bra part
                        const int Nj= 2*jj+l2+lambdaj;  // power of r of ket part
                        double cm_sum= 0., rel_sum= 0.;
                        for( int X= 0; X < 3; X++ ) { // correlation function on the bra side
                            if( !on[X] || m1[X] == 0. ) continue;
                            for( int Y= 0; Y < 3; Y++ ) { // correlation function on the ket side
                                if( !on[Y] || m2[Y] == 0. ) continue;
                                const double pre= sgn[X]* sgn[Y]* m1[X]* m2[Y]* pw[X][lambdai]* pw[Y][lambdaj];
                                // Term 1, cm kinetic energy: overlap integral
                                cm_sum+= pre* pow( 1.+ ex[X]+ ex[Y], -0.5*( 3+2*i+2*jj+lambdai+lambdaj+l1+l2 ) );
                                // Term 2, relative kinetic energy (symmetric form, exponents e_X, e_Y of the two functions)
                                if( equalN ) {
                                    const double ea= 0.5+ ex[X];
                                    const double e= 0.5+ ex[Y];
                                    const double fint=
                                        ( ea*ea*(k+k*k-Nj*(Nj+1)) + e*e*(k+k*k-Ni*(Ni+1))
                                          + ea*e*( 3+2*k*(1+k)+ 3*Ni+ 3*Nj+ 2*Ni*Nj ) )
                                        / pow( sqrt(ea+e), 5+Ni+Nj );
                                    rel_sum+= pre* fint;
                                }
                            }
                        }
                        sum+= 0.5* kin_cm* anli* anlj* cm_sum* hiGamma( 3+2*i+2*jj+lambdai+lambdaj+l1+l2 );
                        if( equalN ) sum+= 0.5* nu* anli* anlj* rel_sum* hiGamma( 1+Ni+Nj );
                    }
                }
            }
        }
    }
    return sum* ho_norm( n1, l1 )* ho_norm( n2, l2 );
}
