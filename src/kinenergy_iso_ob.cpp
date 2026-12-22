#include "kinenergy_iso_ob.h"

#include "correlation_functions.h"
#include "threej.h"
#include <cmath>
#include <iostream>
using std::cout;
using std::endl;

kinenergy_iso_ob::kinenergy_iso_ob(NucleusIso* nucleus, const IsoMatrixElement &norm, double a, double b, bool hard, bool central, bool tensor, bool isospin)
    : operator_virtual_iso_ob( nucleus, norm, a, b, hard, central, tensor, isospin)
{
    init_tables();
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

double kinenergy_iso_ob::ho_kinetic(int nA, int nB, int l) const
{
    if( nA == nB ) return ( 2*nA+ l+ 1.5 )* nu;
    if( nA == nB+ 1 ) return sqrt( nA* ( nB+ l+ 1.5 ) )* nu;
    if( nB == nA+ 1 ) return sqrt( nB* ( nA+ l+ 1.5 ) )* nu;
    return 0.;
}

double kinenergy_iso_ob::get_me( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& /*link*/)
{
    struct kin_ob_params* kop= (struct kin_ob_params*) params;
    if( pcA.getS() != pcB.getS() ) return 0.;
    if( kop->nA > -1 && pcA.getn() != kop->nA ) return 0.;
    if( kop->nB > -1 && pcB.getn() != kop->nB ) return 0.;
    if( kop->lA > -1 && pcA.getl() != kop->lA ) return 0.;
    if( kop->lB > -1 && pcB.getl() != kop->lB ) return 0.;
    // T = 0 <-> 1: only the P.p term of the proton (neutron) kinetic energy of a np pair, see cross_me
    if( pcA.getT() != pcB.getT() ) return cross_me( pcA, pcB, false, false );
    if( pcA.getj() != pcB.getj() ) return 0.;
    if( pcA.getmj() != pcB.getmj() ) return 0.;
    if( pcA.getL() != pcB.getL() ) return 0.;
    if( pcA.getML() != pcB.getML() ) return 0.;
    if( pcA.getl() != pcB.getl() ) return 0.;

    const int nA= pcA.getn(), nB= pcB.getn(), NA= pcA.getN(), NB= pcB.getN();
    const int l= pcA.getl(), L= pcA.getL();
    double me= 0.;
    if( nA == nB ) me+= ho_kinetic( NA, NB, L );  // cm kinetic energy, relative state unchanged
    if( NA == NB ) me+= ho_kinetic( nA, nB, l );  // relative kinetic energy, cm state unchanged
    return me;
}

double kinenergy_iso_ob::one_sided_radial(int nA, int lA, int nB, int lB, bool equalN, double kin_cm, const double* powers, int nlambda, double expo) const
{
    double sum= 0.;
    for( int i= 0; i < nA+1; i++ ) {
        const double anli= laguerre_coeff( nA, lA, i );
        for( int j= 0; j < nB+1; j++ ) {
            const double anlj= laguerre_coeff( nB, lB, j );
            for( int lambda= 0; lambda < nlambda; lambda++ ) {
                const double alambda= powers[lambda];
                // Term 1, the cm kinetic energy
                int N= -3-2*i-2*j-lambda-lA-lB;
                sum+= 0.5* kin_cm* anli* anlj* alambda* hiGamma( 3+2*i+2*j+lambda+lA+lB )* pow( 1.+expo, 0.5*N );
                // Term 2, the relative kinetic energy (only for equal cm states)
                if( equalN ) {
                    const int lp= lA;
                    const double e= 0.5+expo;
                    N= 2*j+lB+lambda;     // power of r of the correlated function times the ket
                    const double ea= 0.5;
                    const int Na= 2*i+lA; // power of r of the bra
                    const double fint=
                        ( ea*ea*(lp+lp*lp-N*(N+1)) + e*e*(lp+lp*lp-Na*(Na+1))
                          + e*ea*( 3+2*lp*(1+lp)+ 3*N+ 3*Na+ 2*N*Na ) )
                        * hiGamma( 1+N+Na )/ pow( sqrt(e+ea), 5+N+Na );
                    sum+= 0.5* nu* anli* anlj* alambda* fint;
                }
            }
        }
    }
    return sum* ho_norm( nA, lA )* ho_norm( nB, lB );
}

double kinenergy_iso_ob::get_me_corr_right( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& /*link*/)
{
    struct kin_ob_params* kop= (struct kin_ob_params*) params;
    if( pcA.getS() != pcB.getS() ) return 0.;
    if( kop->nA > -1 && pcA.getn() != kop->nA ) return 0.;
    if( kop->nB > -1 && pcB.getn() != kop->nB ) return 0.;
    if( kop->lA > -1 && pcA.getl() != kop->lA ) return 0.;
    if( kop->lB > -1 && pcB.getl() != kop->lB ) return 0.;
    // T = 0 <-> 1: only the P.p term; <A| T l |B> = <B| l T |A>, so the correlation sits on the bra of cross_me
    if( pcA.getT() != pcB.getT() ) return cross_me( pcB, pcA, true, false );
    // the correlation operators do not change S, j, m_j, T, L, M_L
    if( pcA.getj() != pcB.getj() ) return 0.;
    if( pcA.getmj() != pcB.getmj() ) return 0.;
    if( pcA.getL() != pcB.getL() ) return 0.;
    if( pcA.getML() != pcB.getML() ) return 0.;

    const int lA= pcA.getl(), lB= pcB.getl(), nA= pcA.getn(), nB= pcB.getn();
    const int NA= pcA.getN(), NB= pcB.getN(), L= pcA.getL();
    const int S= pcA.getS(), j= pcA.getj(), T= pcA.getT();
    // cm kinetic energy, zero (together with the relative one) unless the cm states differ by at most one quantum
    if( NA != NB && NA != NB+ 1 && NB != NA+ 1 ) return 0.;
    const double kin_cm= ho_kinetic( NA, NB, L );
    const bool equalN= ( NA == NB );

    double sum= 0.;
    double cen, ten, iso;
    if( bcentral && get_central_me( lA, lB, cen ) )
        sum-= cen* one_sided_radial( nA, lA, nB, lB, equalN, kin_cm, central_pow_norm, 11, exp_c );
    if( tensor && get_tensor_me( lA, lB, S, j, T, ten ) )
        sum+= ten* one_sided_radial( nA, lA, nB, lB, equalN, kin_cm, tensor_pow_norm, 10, exp_t );
    if( spinisospin && get_spinisospin_me( lA, lB, S, T, iso ) )
        sum+= iso* one_sided_radial( nA, lA, nB, lB, equalN, kin_cm, spinisospin_pow_norm, 11, exp_s );
    return sum;
}

double kinenergy_iso_ob::get_me_corr_left( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& link)
{
    // <pcA| l^dagger T |pcB> is the hermitian conjugate of <pcB| T l |pcA> (real, symmetric kinetic operator)
    struct kin_ob_params* kop= (struct kin_ob_params*) params;
    struct kin_ob_params swapped= { kop->nB, kop->lB, kop->nA, kop->lA };
    return get_me_corr_right( pcB, pcA, &swapped, link );
}

double kinenergy_iso_ob::get_me_corr_both( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& /*link*/)
{
    struct kin_ob_params* kop= (struct kin_ob_params*) params;
    if( pcA.getS() != pcB.getS() ) return 0.;
    if( kop->nA > -1 && pcA.getn() != kop->nA ) return 0.;
    if( kop->nB > -1 && pcB.getn() != kop->nB ) return 0.;
    if( kop->lA > -1 && pcA.getl() != kop->lA ) return 0.;
    if( kop->lB > -1 && pcB.getl() != kop->lB ) return 0.;
    if( pcA.getT() != pcB.getT() ) return cross_me( pcA, pcB, true, true ); // T = 0 <-> 1: P.p term only
    if( pcA.getj() != pcB.getj() ) return 0.;
    if( pcA.getmj() != pcB.getmj() ) return 0.;
    if( pcA.getL() != pcB.getL() ) return 0.;
    if( pcA.getML() != pcB.getML() ) return 0.;

    const int lA= pcA.getl(), lB= pcB.getl(), nA= pcA.getn(), nB= pcB.getn();
    const int NA= pcA.getN(), NB= pcB.getN(), L= pcA.getL();
    const int S= pcA.getS(), j= pcA.getj(), T= pcA.getT();
    if( NA != NB && NA != NB+ 1 && NB != NA+ 1 ) return 0.;
    const double kin_cm= ho_kinetic( NA, NB, L );
    const bool equalN= ( NA == NB );

    // the three correlation functions: central (sign -), tensor (+), spin-isospin (+), see norm_iso_ob::get_me_corr_both
    const bool on[3]= { bcentral, tensor, spinisospin };
    const double* pw[3]= { central_pow_norm, tensor_pow_norm, spinisospin_pow_norm };
    const double ex[3]= { exp_c, exp_t, exp_s };
    const double sgn[3]= { -1., 1., 1. };

    double sum= 0.;
    for( int lp= j-1; lp <= j+1; lp++ ) {
        if( lp < 0 ) continue;
        // angular-spin-isospin matrix elements of the correlation operators between the relative states of bra (lA) and ket (lB) and intermediate lp
        double mA[3], mB[3];
        get_central_me( lp, lA, mA[0] );
        get_central_me( lp, lB, mB[0] );
        get_tensor_me( lp, lA, S, j, T, mA[1] );
        get_tensor_me( lp, lB, S, j, T, mB[1] );
        get_spinisospin_me( lp, lA, S, T, mA[2] );
        get_spinisospin_me( lp, lB, S, T, mB[2] );

        for( int i= 0; i < nA+1; i++ ) {
            const double anli= laguerre_coeff( nA, lA, i );
            for( int jj= 0; jj < nB+1; jj++ ) {
                const double anlj= laguerre_coeff( nB, lB, jj );
                for( int lambdai= 0; lambdai < 11; lambdai++ ) {
                    for( int lambdaj= 0; lambdaj < 11; lambdaj++ ) {
                        const int Ni= 2*i+lA+lambdai;   // power of r of bra part
                        const int Nj= 2*jj+lB+lambdaj;  // power of r of ket part
                        double cm_sum= 0., rel_sum= 0.;
                        for( int X= 0; X < 3; X++ ) { // correlation function on the bra side
                            if( !on[X] || mA[X] == 0. ) continue;
                            for( int Y= 0; Y < 3; Y++ ) { // correlation function on the ket side
                                if( !on[Y] || mB[Y] == 0. ) continue;
                                const double pre= sgn[X]* sgn[Y]* mA[X]* mB[Y]* pw[X][lambdai]* pw[Y][lambdaj];
                                // Term 1, cm kinetic energy: overlap integral
                                cm_sum+= pre* pow( 1.+ ex[X]+ ex[Y], -0.5*( 3+2*i+2*jj+lambdai+lambdaj+lA+lB ) );
                                // Term 2, relative kinetic energy (symmetric form, exponents e_X, e_Y of the two functions)
                                if( equalN ) {
                                    const double ea= 0.5+ ex[X];
                                    const double e= 0.5+ ex[Y];
                                    const double fint=
                                        ( ea*ea*(lp+lp*lp-Nj*(Nj+1)) + e*e*(lp+lp*lp-Ni*(Ni+1))
                                          + ea*e*( 3+2*lp*(1+lp)+ 3*Ni+ 3*Nj+ 2*Ni*Nj ) )
                                        / pow( sqrt(ea+e), 5+Ni+Nj );
                                    rel_sum+= pre* fint;
                                }
                            }
                        }
                        sum+= 0.5* kin_cm* anli* anlj* cm_sum* hiGamma( 3+2*i+2*jj+lambdai+lambdaj+lA+lB );
                        if( equalN ) sum+= 0.5* nu* anli* anlj* rel_sum* hiGamma( 1+Ni+Nj );
                    }
                }
            }
        }
    }
    return sum* ho_norm( nA, lA )* ho_norm( nB, lB );
}


namespace {
/// (-1)^n for any integer n
inline double ipow_m1( int n ) { return ( n % 2 == 0 ) ? 1. : -1.; }
}

double kinenergy_iso_ob::cross_angular( const IsoPaircoef& pcA, const IsoPaircoef& pcB, int lpA, int lpB )
{
    const int LA= pcA.getL(), LB= pcB.getL(), MLA= pcA.getML(), MLB= pcB.getML();
    const int jA= pcA.getj(), jB= pcB.getj(), mjA= pcA.getmj(), mjB= pcB.getmj(), S= pcA.getS();
    const double threej1= threej::threejs.get( 2*LB, 2, 2*LA, 0, 0, 0 )* threej::threejs.get( 2*lpB, 2, 2*lpA, 0, 0, 0 );
    if( threej1 == 0. ) return 0.;
    double angular= 0.;
    for( int MS= -S; MS <= S; MS++ ) {
        const int mlpA= mjA- MS;
        const int mlpB= mjB- MS;
        // follows from the 3j symbols with non-zero lower indices
        if( MLA+ mlpA != MLB+ mlpB ) continue;
        const double cg= threej::threejs.get( 2*lpA, 2*S, 2*jA, 2*mlpA, 2*MS, -2*mjA )
                         * threej::threejs.get( 2*lpB, 2*S, 2*jB, 2*mlpB, 2*MS, -2*mjB );
        if( cg == 0. ) continue;
        double interm= 0.;
        for( int mq= -1; mq <= 1; mq++ ) {
            const double threej2= threej::threejs.get( 2*LB, 2, 2*LA, 2*MLB, 2*mq, -2*MLA )
                                  * threej::threejs.get( 2*lpB, 2, 2*lpA, 2*mlpB, -2*mq, -2*mlpA );
            interm+= threej2* ipow_m1( mq );
        }
        interm*= ipow_m1( MLA+ mlpA )* cg;
        angular+= interm;
    }
    angular*= sqrt( (2*jA+1)*(2*jB+1)*(2*LA+1)*(2.*LB+1)*(2.*lpA+1)*(2.*lpB+1) )* ipow_m1( mjA+ mjB+ lpA+ lpB )* threej1;
    return angular;
}

double kinenergy_iso_ob::cross_cm_radial( int NA, int LA, int NB, int LB ) const
{
    if( LA != LB+ 1 && LA != LB- 1 ) return 0.;
    const double nocm= ho_norm( NA, LA )* ho_norm( NB, LB );
    double me= 0.;
    for( int i= 0; i < NA+1; i++ ) {
        const double anli= laguerre_coeff( NA, LA, i );
        for( int j= 0; j < NB+1; j++ ) {
            const double anlj= laguerre_coeff( NB, LB, j );
            const int Nj= 2*j+ LB;
            const double d= ( LA == LB+ 1 ) ? ( Nj- LB ) : ( Nj+ LB+ 1 ); // d/dx -/+ ... acting on x^Nj
            me+= anli* anlj* 0.5* ( d* hiGamma( 2+ 2*i+ 2*j+ LA+ LB ) - hiGamma( 4+ 2*i+ 2*j+ LA+ LB ) );
        }
    }
    return me* nocm;
}

double kinenergy_iso_ob::cross_me( const IsoPaircoef& pcA, const IsoPaircoef& pcB, bool corr_bra, bool corr_ket )
{
    if( pcA.getS() != pcB.getS() ) return 0.;
    const int nA= pcA.getn(), nB= pcB.getn(), lA= pcA.getl(), lB= pcB.getl();
    const int NA= pcA.getN(), NB= pcB.getN(), LA= pcA.getL(), LB= pcB.getL();
    const int jA= pcA.getj(), jB= pcB.getj(), S= pcA.getS(), TA= pcA.getT(), TB= pcB.getT();
    if( LA != LB+ 1 && LA != LB- 1 ) return 0.;
    const double me_cm= cross_cm_radial( NA, LA, NB, LB );
    if( me_cm == 0. ) return 0.;

    // correlation functions: 0 central (sign -), 1 tensor, 2 spin-isospin; "plain" side: f = 1
    const bool on[3]= { bcentral, tensor, spinisospin };
    const double* pw[3]= { central_pow_norm, tensor_pow_norm, spinisospin_pow_norm };
    const int nlam[3]= { 11, 10, 11 };
    const double ex[3]= { exp_c, exp_t, exp_s };
    const double sgn[3]= { -1., 1., 1. };
    const double one= 1.;

    const double no= ho_norm( nA, lA )* ho_norm( nB, lB );
    double total= 0.;
    for( int lpA= ( corr_bra ? jA-1 : lA ); lpA <= ( corr_bra ? jA+1 : lA ); lpA++ ) {
        if( lpA < 0 ) continue;
        for( int lpB= ( corr_ket ? jB-1 : lB ); lpB <= ( corr_ket ? jB+1 : lB ); lpB++ ) {
            if( lpB < 0 ) continue;
            if( lpA != lpB+ 1 && lpA != lpB- 1 ) continue;
            const double angular= cross_angular( pcA, pcB, lpA, lpB );
            if( angular == 0. ) continue;

            // angular-spin-isospin matrix elements of the correlation operators (bra: lpA <- lA, ket: lpB <- lB)
            double mA[3]= {1., 0., 0.}, mB[3]= {1., 0., 0.};
            if( corr_bra ) {
                get_central_me( lpA, lA, mA[0] );
                get_tensor_me( lpA, lA, S, jA, TA, mA[1] );
                get_spinisospin_me( lpA, lA, S, TA, mA[2] );
            }
            if( corr_ket ) {
                get_central_me( lpB, lB, mB[0] );
                get_tensor_me( lpB, lB, S, jB, TB, mB[1] );
                get_spinisospin_me( lpB, lB, S, TB, mB[2] );
            }
            const int nXb= corr_bra ? 3 : 1, nYk= corr_ket ? 3 : 1;

            double me_r= 0.;
            for( int X= 0; X < nXb; X++ ) {
                if( corr_bra && ( !on[X] || mA[X] == 0. ) ) continue;
                const int nlx= corr_bra ? nlam[X] : 1;
                const double exx= corr_bra ? ex[X] : 0.;
                for( int Y= 0; Y < nYk; Y++ ) {
                    if( corr_ket && ( !on[Y] || mB[Y] == 0. ) ) continue;
                    const int nly= corr_ket ? nlam[Y] : 1;
                    const double exy= corr_ket ? ex[Y] : 0.;
                    const double sg= ( corr_bra ? sgn[X]* mA[X] : 1. )* ( corr_ket ? sgn[Y]* mB[Y] : 1. );
                    const double sexp= 1.+ exx+ exy;
                    const double c2= 1.+ 2.*exy; // 2 x (exponent of the ket Gaussian): -x^(N+1) term of the derivative
                    for( int i= 0; i < nA+1; i++ ) {
                        const double anli= laguerre_coeff( nA, lA, i );
                        for( int jj= 0; jj < nB+1; jj++ ) {
                            const double anlj= laguerre_coeff( nB, lB, jj );
                            for( int li= 0; li < nlx; li++ ) {
                                const double wi= corr_bra ? pw[X][li] : one;
                                for( int lj= 0; lj < nly; lj++ ) {
                                    const double wj= corr_ket ? pw[Y][lj] : one;
                                    const int Ni= 2*i+ lA+ li;
                                    const int Nj= 2*jj+ lB+ lj;
                                    const double d= ( lpA == lpB+ 1 ) ? ( Nj- lpB ) : ( Nj+ lpB+ 1 );
                                    const double integral= 0.5* ( d* hiGamma( 2+ Ni+ Nj )* pow( sexp, -0.5*( 2+ Ni+ Nj ) )
                                                                  - c2* hiGamma( 4+ Ni+ Nj )* pow( sexp, -0.5*( 4+ Ni+ Nj ) ) );
                                    me_r+= sg* wi* wj* anli* anlj* integral;
                                }
                            }
                        }
                    }
                }
            }
            total+= angular* me_r* no;
        }
    }
    // T_proton - T_neutron = 2 u P.p = -2 nu grad_X.grad_x (units hbar^2/2m), np_p gets half of 2x this via the link factors
    return -2.* nu* total* me_cm;
}
