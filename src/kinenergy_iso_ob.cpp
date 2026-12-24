#include "kinenergy_iso_ob.h"

#include "correlation_functions.h"
#include "threej.h"
#include <cmath>
#include <iostream>

kinenergy_iso_ob::kinenergy_iso_ob(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s)
    : operator_virtual_iso_ob( nucleus, norm, s )
{
    init_tables();
}

void kinenergy_iso_ob::init_tables()
{
    const double sqrtnu= sqrt(nu);
    for( int i= 0; i < 11; i++ ) {
        // division because of the dimensionless variable x in D.19 PhD Vanhalst
        central_pow_norm[i]= lca::get_central_pow( i, central_type )/ pow( sqrtnu, i );
        tensor_pow_norm[i]= lca::get_tensor_pow( i )/ pow( sqrtnu, i );
        spinisospin_pow_norm[i]= lca::get_spinisospin_pow( i )/ pow( sqrtnu, i );
    }
    exponents[CENTRAL]= lca::get_central_exp( central_type )/nu;
    exponents[TENSOR]= lca::get_tensor_exp()/nu;
    exponents[SPINISOSPIN]= lca::get_spinisospin_exp()/nu;
    exponents[PLAIN]= 0.;
    init_gaussians();
}

void kinenergy_iso_ob::init_gaussians()
{
    for( int X= 0; X < TYPES; X++ ) {
        for( int Y= 0; Y < TYPES; Y++ ) {
            const double root = sqrt( 1.+exponents[X]+exponents[Y] );
            std::vector<double>& g = gaussian[X][Y];
            g.assign( 1, 0. );
            for( int k= 1; k <= 300; k++ ) g.push_back( lca::hiGamma( k )*pow( root, -k ) );
        }
    }
}

std::vector<double> kinenergy_iso_ob::powers( int type, int n, int l ) const
{
    static const double one[1] = { 1. };
    const double* f = type == CENTRAL? central_pow_norm : type == TENSOR? tensor_pow_norm : type == SPINISOSPIN? spinisospin_pow_norm : one;
    const int terms = type == PLAIN? 1 : type == TENSOR? 10 : 11;
    std::vector<double> c( 2*n+terms, 0. );
    for( int i= 0; i <= n; i++ ) {
        const double a = lca::laguerre_coeff( n, l, i )*lca::ho_norm( n, l );
        for( int lambda= 0; lambda < terms; lambda++ ) c[2*i+lambda]+= a*f[lambda];
    }
    return c;
}

double kinenergy_iso_ob::ho_kinetic(int nA, int nB, int l) const
{
    if( nA == nB ) return ( 2*nA+ l+ 1.5 )* nu;
    if( nA == nB+ 1 ) return sqrt( nA* ( nB+ l+ 1.5 ) )* nu;
    if( nB == nA+ 1 ) return sqrt( nB* ( nA+ l+ 1.5 ) )* nu;
    return 0.;
}

double kinenergy_iso_ob::get_me( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& /*link*/)
{
    if( pcA.getS() != pcB.getS() ) return 0.;
    if( params.nA > -1 && pcA.getn() != params.nA ) return 0.;
    if( params.nB > -1 && pcB.getn() != params.nB ) return 0.;
    if( params.lA > -1 && pcA.getl() != params.lA ) return 0.;
    if( params.lB > -1 && pcB.getl() != params.lB ) return 0.;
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

double kinenergy_iso_ob::one_sided_radial( int type, int nA, int lA, int nB, int lB, bool equalN, double kin_cm ) const
{
    const std::vector<double> bra= powers( PLAIN, nA, lA ), ket= powers( type, nB, lB );
    const std::vector<double>& G = gaussian[PLAIN][type];
    const double ea= 0.5, e= 0.5+exponents[type], s2= ( ea+e )*( ea+e );
    double cm= 0., relative= 0.;
    for( int p= 0; p < (int)bra.size(); p+= 2 ) {
        const int Na= lA+p; // power of r of the bra
        for( int q= 0; q < (int)ket.size(); q++ ) {
            const int N= lB+q; // power of r of the correlated function times the ket
            const double c= bra[p]*ket[q];
            cm+= c*G[3+Na+N]; // the cm kinetic energy
            if( equalN ) {    // the relative kinetic energy (only for equal cm states)
                relative+= c*( ea*ea*(lA+lA*lA-N*(N+1)) + e*e*(lA+lA*lA-Na*(Na+1)) + e*ea*( 3+2*lA*(1+lA)+ 3*N+ 3*Na+ 2*N*Na ) )*G[1+Na+N];
            }
        }
    }
    return 0.5*( kin_cm*cm+nu*relative/s2 );
}

double kinenergy_iso_ob::get_me_corr_right( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& /*link*/)
{
    if( pcA.getS() != pcB.getS() ) return 0.;
    if( params.nA > -1 && pcA.getn() != params.nA ) return 0.;
    if( params.nB > -1 && pcB.getn() != params.nB ) return 0.;
    if( params.lA > -1 && pcA.getl() != params.lA ) return 0.;
    if( params.lB > -1 && pcB.getl() != params.lB ) return 0.;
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
        sum-= cen* one_sided_radial( CENTRAL, nA, lA, nB, lB, equalN, kin_cm );
    if( tensor && get_tensor_me( lA, lB, S, j, T, ten ) )
        sum+= ten* one_sided_radial( TENSOR, nA, lA, nB, lB, equalN, kin_cm );
    if( spinisospin && get_spinisospin_me( lA, lB, S, T, iso ) )
        sum+= iso* one_sided_radial( SPINISOSPIN, nA, lA, nB, lB, equalN, kin_cm );
    return sum;
}

double kinenergy_iso_ob::get_me_corr_left( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& link)
{
    // <pcA| l^dagger T |pcB> is the hermitian conjugate of <pcB| T l |pcA> (real, symmetric kinetic operator)
    const lca::RelativeSelection swapped= { params.nB, params.lB, params.nA, params.lA };
    return get_me_corr_right( pcB, pcA, swapped, link );
}

double kinenergy_iso_ob::get_me_corr_both( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& /*link*/)
{
    if( pcA.getS() != pcB.getS() ) return 0.;
    if( params.nA > -1 && pcA.getn() != params.nA ) return 0.;
    if( params.nB > -1 && pcB.getn() != params.nB ) return 0.;
    if( params.lA > -1 && pcA.getl() != params.lA ) return 0.;
    if( params.lB > -1 && pcB.getl() != params.lB ) return 0.;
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
    const double sgn[3]= { -1., 1., 1. };
    std::vector<double> bra[3], ket[3];
    for( int X= 0; X < 3; X++ ) {
        if( !on[X] ) continue;
        bra[X]= powers( X, nA, lA );
        ket[X]= powers( X, nB, lB );
    }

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

        for( int X= 0; X < 3; X++ ) { // correlation function on the bra side
            if( !on[X] || mA[X] == 0. ) continue;
            for( int Y= 0; Y < 3; Y++ ) { // correlation function on the ket side
                if( !on[Y] || mB[Y] == 0. ) continue;
                const std::vector<double>& G = gaussian[X][Y];
                const double ea= 0.5+ exponents[X], e= 0.5+ exponents[Y], s2= ( ea+e )*( ea+e );
                double cm_sum= 0., rel_sum= 0.;
                for( int p= 0; p < (int)bra[X].size(); p++ ) {
                    const int Ni= lA+p; // power of r of bra part
                    for( int q= 0; q < (int)ket[Y].size(); q++ ) {
                        const int Nj= lB+q; // power of r of ket part
                        const double c= bra[X][p]*ket[Y][q];
                        // Term 1, cm kinetic energy: overlap integral
                        cm_sum+= c*G[3+Ni+Nj];
                        // Term 2, relative kinetic energy (symmetric form, exponents e_X, e_Y of the two functions)
                        if( equalN ) {
                            rel_sum+= c*( ea*ea*(lp+lp*lp-Nj*(Nj+1)) + e*e*(lp+lp*lp-Ni*(Ni+1)) + ea*e*( 3+2*lp*(1+lp)+ 3*Ni+ 3*Nj+ 2*Ni*Nj ) )*G[1+Ni+Nj];
                        }
                    }
                }
                sum+= 0.5*sgn[X]*sgn[Y]*mA[X]*mB[Y]*( kin_cm*cm_sum+nu*rel_sum/s2 );
            }
        }
    }
    return sum;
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
    const double nocm= lca::ho_norm( NA, LA )* lca::ho_norm( NB, LB );
    double me= 0.;
    for( int i= 0; i < NA+1; i++ ) {
        const double anli= lca::laguerre_coeff( NA, LA, i );
        for( int j= 0; j < NB+1; j++ ) {
            const double anlj= lca::laguerre_coeff( NB, LB, j );
            const int Nj= 2*j+ LB;
            const double d= ( LA == LB+ 1 ) ? ( Nj- LB ) : ( Nj+ LB+ 1 ); // d/dx -/+ ... acting on x^Nj
            me+= anli* anlj* 0.5* ( d* lca::hiGamma( 2+ 2*i+ 2*j+ LA+ LB ) - lca::hiGamma( 4+ 2*i+ 2*j+ LA+ LB ) );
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

    // correlation functions: central (sign -), tensor, spin-isospin; f = 1 on a side without correlation operator
    const bool on[TYPES]= { bcentral, tensor, spinisospin, true };
    const double sgn[TYPES]= { -1., 1., 1., 1. };
    std::vector<double> bra[TYPES], ket[TYPES];
    for( int X= 0; X < TYPES; X++ ) {
        if( on[X] && corr_bra == ( X != PLAIN ) ) bra[X]= powers( X, nA, lA );
        if( on[X] && corr_ket == ( X != PLAIN ) ) ket[X]= powers( X, nB, lB );
    }

    double total= 0.;
    for( int lpA= ( corr_bra ? jA-1 : lA ); lpA <= ( corr_bra ? jA+1 : lA ); lpA++ ) {
        if( lpA < 0 ) continue;
        for( int lpB= ( corr_ket ? jB-1 : lB ); lpB <= ( corr_ket ? jB+1 : lB ); lpB++ ) {
            if( lpB < 0 ) continue;
            if( lpA != lpB+ 1 && lpA != lpB- 1 ) continue;
            const double angular= cross_angular( pcA, pcB, lpA, lpB );
            if( angular == 0. ) continue;

            // angular-spin-isospin matrix elements of the correlation operators (bra: lpA <- lA, ket: lpB <- lB)
            double mA[TYPES]= {0., 0., 0., 1.}, mB[TYPES]= {0., 0., 0., 1.};
            if( corr_bra ) {
                get_central_me( lpA, lA, mA[CENTRAL] );
                get_tensor_me( lpA, lA, S, jA, TA, mA[TENSOR] );
                get_spinisospin_me( lpA, lA, S, TA, mA[SPINISOSPIN] );
            }
            if( corr_ket ) {
                get_central_me( lpB, lB, mB[CENTRAL] );
                get_tensor_me( lpB, lB, S, jB, TB, mB[TENSOR] );
                get_spinisospin_me( lpB, lB, S, TB, mB[SPINISOSPIN] );
            }

            double me_r= 0.;
            for( int X= 0; X < TYPES; X++ ) {
                if( bra[X].empty() || mA[X] == 0. ) continue;
                for( int Y= 0; Y < TYPES; Y++ ) {
                    if( ket[Y].empty() || mB[Y] == 0. ) continue;
                    const std::vector<double>& G = gaussian[X][Y];
                    const double c2= 1.+ 2.*exponents[Y]; // 2 x (exponent of the ket Gaussian): -x^(N+1) term of the derivative
                    double sum= 0.;
                    for( int p= 0; p < (int)bra[X].size(); p++ ) {
                        for( int q= 0; q < (int)ket[Y].size(); q++ ) {
                            const int Ni= lA+p, Nj= lB+q;
                            const double d= ( lpA == lpB+ 1 ) ? ( Nj- lpB ) : ( Nj+ lpB+ 1 );
                            sum+= bra[X][p]*ket[Y][q]*( d*G[2+Ni+Nj]-c2*G[4+Ni+Nj] );
                        }
                    }
                    me_r+= 0.5*sgn[X]*sgn[Y]*mA[X]*mB[Y]*sum;
                }
            }
            total+= angular* me_r;
        }
    }
    // T_proton - T_neutron = 2 u P.p = -2 nu grad_X.grad_x (units hbar^2/2m), np_p gets half of 2x this via the link factors
    return -2.* nu* total* me_cm;
}
