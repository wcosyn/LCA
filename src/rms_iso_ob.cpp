#include "lca_error.h"
#include "rms_iso_ob.h"

#include "correlation_functions.h"
#include <iostream>
using std::endl;
using std::cout;
using std::cerr;

rms_iso_ob::rms_iso_ob(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s)
    : operator_virtual_iso_ob( nucleus, norm, s )
{
    //cout << "ob_d rms operator made" << endl;
    double sqrtnu=sqrt(nu);
    for(int i=0;i<11;i++){
        // division because dimensionless variable x in D.19
        central_pow_norm[i]=lca::get_central_pow( i, central_type )/ pow( sqrtnu, i );
        tensor_pow_norm[i]=lca::get_tensor_pow( i )/ pow( sqrtnu, i );
        spinisospin_pow_norm[i]=lca::get_spinisospin_pow( i )/ pow( sqrtnu, i );
    }

    for(int i=0;i<64;i++){
        double arg=1./sqrt(1.+lca::get_central_exp(central_type)/nu);
        exp_c_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+lca::get_tensor_exp()/nu);
        exp_t_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+lca::get_spinisospin_exp()/nu);
        exp_s_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+2.*lca::get_central_exp(central_type)/nu);
        exp_cc_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+2.*lca::get_tensor_exp()/nu);
        exp_tt_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+2.*lca::get_spinisospin_exp()/nu);
        exp_ss_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+(lca::get_central_exp(central_type)+lca::get_tensor_exp())/nu);
        exp_ct_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+(lca::get_spinisospin_exp()+lca::get_tensor_exp())/nu);
        exp_ts_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+(lca::get_central_exp(central_type)+lca::get_spinisospin_exp())/nu);
        exp_cs_norm[i]=pow(arg, i);
    }

    
}


double rms_iso_ob::get_me( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& /*link*/){
    
    int nAs= params.nA;
    int lAs= params.lA;
    int nBs= params.nB;
    int lBs= params.lB;

    //orthogonalities
    if( pcA.getS()  != pcB.getS()  ) return 0.;
    if( nAs > -1 && pcA.getn() != nAs ) return 0.;
    if( nBs > -1 && pcB.getn() != nBs ) return 0.;
    if( lAs > -1 && pcA.getl() != lAs ) return 0.;
    if( lBs > -1 && pcB.getl() != lBs ) return 0.;


    if(pcA.getT() == pcB.getT()){
        if( pcA.getj()  != pcB.getj()  ) return 0.;
        if( pcA.getmj() != pcB.getmj() ) return 0.;
        if( pcA.getL()  != pcB.getL()  ) return 0.;
        if( pcA.getML() != pcB.getML() ) return 0.;
        if( pcA.getl()  != pcB.getl()  ) return 0.;


        int nA= pcA.getn();
        int nB= pcB.getn();
        int lA= pcA.getl();
        int lB= pcB.getl();
        int NA= pcA.getN();
        int NB= pcB.getN();
        int L= pcA.getL();
        double me1=0.;
        if( NA == NB ) {
            double no= lca::ho_norm( nA, lA)* lca::ho_norm( nB, lB );
            for( int i= 0; i < nA+1; i++ ) {
                double anli=  lca::laguerre_coeff( nA, lA, i );
                for( int j= 0; j < nB+1; j++ ) {
                    double anlj=  lca::laguerre_coeff( nB, lB, j );
                        me1+=  no* 0.5* anli* anlj* lca::hiGamma(5+2*i+2*j+lA+lB)/nu;
                }
            }
        }
        double me2_cm=0;
        if(nA==nB) {
            double nocm= lca::ho_norm( NA, L )* lca::ho_norm( NB, L);
            for( int i= 0; i< NA+1; i++ ) {
                double anli= lca::laguerre_coeff( NA, L, i );
                for( int j= 0; j< NB+1; j++ ) {
                    double anlj= lca::laguerre_coeff( NB, L, j );
                    me2_cm+= 0.5* anli* anlj* lca::hiGamma( 5+ 2*i+ 2*j+ 2*L )* nocm/ nu;
                }
            }
        }
        return (me1 + me2_cm)/A;
    }
    // TA != TB -> 2Rrcos(theta) contribution
    else{
        int nA= pcA.getn();
        int nB= pcB.getn();
        int lA= pcA.getl();
        int lB= pcB.getl();
        int NA= pcA.getN();
        int NB= pcB.getN();
        int LA= pcA.getL();
        int LB= pcB.getL();
        int MLA= pcA.getML();
        int MLB= pcB.getML();
        int jA= pcA.getj();
        int jB= pcB.getj();
        int mjA= pcA.getmj();
        int mjB= pcB.getmj();
        int S= pcA.getS();
        double me_r=0.;
        double no= lca::ho_norm( nA, lA)* lca::ho_norm( nB, lB );
        for( int i= 0; i < nA+1; i++ ) {
            double anli=  lca::laguerre_coeff( nA, lA, i );
            for( int j= 0; j < nB+1; j++ ) {
                double anlj=  lca::laguerre_coeff( nB, lB, j );
                    me_r+=  no* 0.5* anli* anlj* lca::hiGamma(4+2*i+2*j+lA+lB);
            }
        }
        double me_R=0;
        double nocm= lca::ho_norm( NA, LA )* lca::ho_norm( NB, LB);
        for( int i= 0; i< NA+1; i++ ) {
            double anli= lca::laguerre_coeff( NA, LA, i );
            for( int j= 0; j< NB+1; j++ ) {
                double anlj= lca::laguerre_coeff( NB, LB, j );
                me_R+= nocm * 0.5* anli* anlj* lca::hiGamma( 4+ 2*i+ 2*j+ LA+LB );
            }
        }
        //angular part
        double angular=0.;
        int lpA= lA;// lpA, lpB: l_p, l_q' in the master formula
        int lpB= lB;//lpA=lA, lpB=lB due to no correlation functions! [first summations on line 1 in master formula]
        double  threej1=  threej::threejs.get( 2*LB, 2, 2*LA, 0, 0, 0)
                    *threej::threejs.get( 2*lpB, 2, 2*lpA, 0, 0, 0);
        if(threej1==0) return 0.;
        for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
            int mlpA= mjA-MS;
            int mlpB= mjB-MS;
            //This restriction follows from the 2 3j-symbols with non-zero lower indices 
            if( MLA+ mlpA != MLB+ mlpB ) continue;
            double cg= threej::threejs.get( 2*lpA, 2*S, 2*jA, 2*mlpA, 2*MS, -2*mjA)
                                   * threej::threejs.get( 2*lpB, 2*S, 2*jB, 2*mlpB, 2*MS, -2*mjB);
            if( cg == 0 ) continue;
            double interm=0.;
            for( int mq= -1; mq<= 1; mq++ ) {
                double threej2=   threej::threejs.get( 2*LB, 2,  2*LA, 2*MLB, 2*mq , -2*MLA) //remaining 3j-symbols line 5&6 master formula
                                * threej::threejs.get( 2*lpB, 2 , 2*lpA, 2*mlpB, -2*mq , -2*mlpA );
                interm+=threej2*pow(-1,mq);
            }
            interm*=pow(-1,MLA+mlpA)*cg;
            angular+=interm;
            
        }
        angular *= sqrt((2*jA+1)*(2*jB+1)*(2*LA+1)*(2.*LB+1)*(2.*lpA+1)*(2.*lpB+1))
                    *pow( -1, mjA+mjB+lpA+lpB)*threej1;
        return 2.*me_r*me_R*angular/nu/A;  //nu for units!
    }

}



double rms_iso_ob::get_me_corr_left( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& /*link*/){
    int nAs= params.nA;
    int lAs= params.lA;
    int nBs= params.nB;
    int lBs= params.lB;

    int factor_right= 1;
    // If diagonal is left = right,
    // so it is not necessary to calculate right


    if( nAs == nBs && lAs == lBs )
        factor_right*=2;

    if( pcA.getS() != pcB.getS() ) return 0.;
    if( nAs > -1 && pcA.getn() != nAs ) return 0.;
    if( nBs > -1 && pcB.getn() != nBs ) return 0.;
    if( lAs > -1 && pcA.getl() != lAs ) return 0.;
    if( lBs > -1 && pcB.getl() != lBs ) return 0.;


    if(pcA.getT() == pcB.getT()){
        if( pcA.getj() != pcB.getj() ) return 0.;
        if( pcA.getmj() != pcB.getmj() ) return 0.;
        if( pcA.getL() != pcB.getL() ) return 0.;
        if( pcA.getML() != pcB.getML() ) return 0.;


        int nA= pcA.getn();
        int nB= pcB.getn();
        int lA= pcA.getl();
        int lB= pcB.getl();
        int NA= pcA.getN();
        int NB= pcB.getN();
        int L= pcA.getL();
        int S = pcA.getS();
        int T = pcA.getT();
        int j = pcA.getj();
        double me1= 0;
        double me2= 0;
        double cen, ten, iso;
        int c_check=get_central_me( lB, lA, cen );
        int t_check=get_tensor_me( lB, lA, S, j, T, ten );
        int s_check=get_spinisospin_me( lB, lA, S, T, iso);


        double no= lca::ho_norm( nA, lA)* lca::ho_norm( nB, lB );

        for( int i= 0; i < nA+1; i++ ) {
            double anli=  lca::laguerre_coeff( nA, lA, i );
            for( int j= 0; j < nB+1; j++ ) {
                double anlj=  lca::laguerre_coeff( nB, lB, j );
                for( int lambda= 0; lambda < 11; lambda++ ) {
                    double pre2=0.,pre1=0.;
                    int rpow2= 3+2*i+2*j+lambda+lA+lB;
                    int rpow1= rpow2+2;
                    if( bcentral && c_check )  pre2-=  cen* central_pow_norm[lambda]*getExp_c(rpow2);
                    if( tensor && t_check) pre2+=ten*getExp_t(rpow2)*  tensor_pow_norm[lambda];
                    if( spinisospin && s_check) pre2+=iso*getExp_s(rpow2)*  spinisospin_pow_norm[lambda];
                    if( NA == NB ) {
                        if( bcentral && c_check )  pre1-=  cen* central_pow_norm[lambda]*getExp_c(rpow1);
                        if( tensor && t_check) pre1+=ten*getExp_t(rpow1)*  tensor_pow_norm[lambda];
                        if( spinisospin && s_check) pre1+=iso*getExp_s(rpow1)*  spinisospin_pow_norm[lambda];
                    }
                    me2+=pre2*anli*anlj* lca::hiGamma(rpow2);
                    me1+=pre1*anli*anlj* lca::hiGamma(rpow1);
                }
            }
        }
        me2*=0.5*no;
        me1*=0.5*no;

        double me2_cm=0;
        double nocm= lca::ho_norm( NA, L )* lca::ho_norm( NB, L);
        for( int i= 0; i< NA+1; i++ ) {
            double anli= lca::laguerre_coeff( NA, L, i );
            for( int j= 0; j< NB+1; j++ ) {
                double anlj= lca::laguerre_coeff( NB, L, j );
                me2_cm+= anli* anlj* lca::hiGamma( 5+ 2*i+ 2*j+ 2*L );
            }
        }
        me2_cm*=0.5* nocm;

        return (me1 + me2* me2_cm)/A/nu*factor_right;
    }
    // TA != TB -> 2Rrcos(theta) contribution
    else{

        int nA= pcA.getn();
        int nB= pcB.getn();
        int lA= pcA.getl();
        int lB= pcB.getl();
        int NA= pcA.getN();
        int NB= pcB.getN();
        int LA= pcA.getL();
        int LB= pcB.getL();
        int MLA= pcA.getML();
        int MLB= pcB.getML();
        int jA= pcA.getj();
        int jB= pcB.getj();
        int mjA= pcA.getmj();
        int mjB= pcB.getmj();
        int S= pcA.getS();
        int TA= pcA.getT();

        double me_R=0;
        double nocm= lca::ho_norm( NA, LA )* lca::ho_norm( NB, LB);
        for( int i= 0; i< NA+1; i++ ) {
            double anli= lca::laguerre_coeff( NA, LA, i );
            for( int j= 0; j< NB+1; j++ ) {
                double anlj= lca::laguerre_coeff( NB, LB, j );
                me_R+= anli* anlj* lca::hiGamma( 4+ 2*i+ 2*j+ LA+LB );
            }
        }

        me_R*=0.5* nocm;
        double total=0.;
        for( int lpA= jA-1; lpA <= jA+1; lpA++ ) {
            if( lpA < 0 ) continue;
            int lpB= lB; //lpB=lB due to no correlation functions acting on the ket! [first summations on line 1 in master formula]
            double  threej1=  threej::threejs.get( 2*LB, 2, 2*LA, 0, 0, 0)
                        *threej::threejs.get( 2*lpB, 2, 2*lpA, 0, 0, 0);
            if(threej1==0) continue;

            double mecA, metA, mesA;
            int mecA_check=get_central_me( lpA, lA, mecA );
            int metA_check=get_tensor_me( lpA, lA, S, jA, TA, metA );
            int mesA_check=get_spinisospin_me( lpA, lA, S, TA, mesA );

            double me_r= 0;
            double no= lca::ho_norm( nA, lA)* lca::ho_norm( nB, lB );

            for( int i= 0; i < nA+1; i++ ) {
                double anli=  lca::laguerre_coeff( nA, lA, i );
                for( int j= 0; j < nB+1; j++ ) {
                    double anlj=  lca::laguerre_coeff( nB, lB, j );
                    for( int lambda= 0; lambda < 11; lambda++ ) {
                        double pre1=0.;
                        int rpow1= 4+2*i+2*j+lambda+lA+lB;
                        if( bcentral && mecA_check )  pre1-=  mecA* central_pow_norm[lambda]*getExp_c(rpow1);
                        if( tensor && metA_check) pre1+=metA*getExp_t(rpow1)*  tensor_pow_norm[lambda];
                        if( spinisospin && mesA_check) pre1+=mesA*getExp_s(rpow1)*  spinisospin_pow_norm[lambda];
                        me_r+=pre1*anli*anlj* lca::hiGamma(rpow1);
                    }
                }
            }
            me_r*=0.5*no;

            double angular=0.;
            for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                int mlpA= mjA-MS;
                int mlpB= mjB-MS;
                //This restriction follows from the 2 3j-symbols with non-zero lower indices 
                if( MLA+ mlpA != MLB+ mlpB ) continue;
                double cg= threej::threejs.get( 2*lpA, 2*S, 2*jA, 2*mlpA, 2*MS, -2*mjA)
                                    * threej::threejs.get( 2*lpB, 2*S, 2*jB, 2*mlpB, 2*MS, -2*mjB);
                if( cg == 0 ) continue;
                double interm=0.;
                for( int mq= -1; mq<= 1; mq++ ) {
                    double threej2=   threej::threejs.get( 2*LB, 2,  2*LA, 2*MLB, 2*mq , -2*MLA) //remaining 3j-symbols line 5&6 master formula
                                    * threej::threejs.get( 2*lpB, 2 , 2*lpA, 2*mlpB, -2*mq , -2*mlpA );
                    interm+=threej2*pow(-1,mq);
                }
                interm*=pow(-1,MLA+mlpA)*cg;
                angular+=interm;
            }// MS
            angular *= sqrt((2*jA+1)*(2*jB+1)*(2*LA+1)*(2.*LB+1)*(2.*lpA+1)*(2.*lpB+1))
                        *pow( -1, mjA+mjB+lpA+lpB)*threej1*me_r;
            total+=angular;
        }// lpA
        // factor_right: right (correlation on the ket) is not computed for the diagonal selection (it returns 0 there), left stands for
        // both, as in the TA == TB branch. It was missing here, so the linear central term of the np cross term was counted once.
        return factor_right*2.*total*me_R/nu/A; // nu for units
    }//TA!=TB
    
}


double rms_iso_ob::get_me_corr_right( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& /*link*/){
    int nAs= params.nA;
    int lAs= params.lA;
    int nBs= params.nB;
    int lBs= params.lB;

    // If diagonal is left = right,
    // so it is not necessary to calculate right


    if( nAs == nBs && lAs == lBs )
        return 0.;

    if( pcA.getS() != pcB.getS() ) return 0.;
    if( nAs > -1 && pcA.getn() != nAs ) return 0.;
    if( nBs > -1 && pcB.getn() != nBs ) return 0.;
    if( lAs > -1 && pcA.getl() != lAs ) return 0.;
    if( lBs > -1 && pcB.getl() != lBs ) return 0.;


    if(pcA.getT() == pcB.getT()){
        if( pcA.getj() != pcB.getj() ) return 0.;
        if( pcA.getmj() != pcB.getmj() ) return 0.;
        if( pcA.getL() != pcB.getL() ) return 0.;
        if( pcA.getML() != pcB.getML() ) return 0.;


        int nA= pcA.getn();
        int nB= pcB.getn();
        int lA= pcA.getl();
        int lB= pcB.getl();
        int NA= pcA.getN();
        int NB= pcB.getN();
        int L= pcA.getL();
        int S = pcA.getS();
        int T = pcB.getT();
        int j = pcA.getj();
        double me1= 0;
        double me2= 0;
        double cen, ten, iso;
        int c_check=get_central_me( lA, lB, cen );
        int t_check=get_tensor_me( lA, lB, S, j, T, ten );
        int s_check=get_spinisospin_me( lA, lB, S, T, iso);


        double no= lca::ho_norm( nA, lA)* lca::ho_norm( nB, lB );

        for( int i= 0; i < nA+1; i++ ) {
            double anli=  lca::laguerre_coeff( nA, lA, i );
            for( int j= 0; j < nB+1; j++ ) {
                double anlj=  lca::laguerre_coeff( nB, lB, j );
                for( int lambda= 0; lambda < 11; lambda++ ) {
                    double pre2=0.,pre1=0.;
                    int rpow2= 3+2*i+2*j+lambda+lA+lB;
                    int rpow1= rpow2+2;
                    if( bcentral && c_check )  pre2-=  cen* central_pow_norm[lambda]*getExp_c(rpow2);
                    if( tensor && t_check) pre2+=ten*getExp_t(rpow2)*  tensor_pow_norm[lambda];
                    if( spinisospin && s_check) pre2+=iso*getExp_s(rpow2)*  spinisospin_pow_norm[lambda];
                    if( NA == NB ) {
                        if( bcentral && c_check )  pre1-=  cen* central_pow_norm[lambda]*getExp_c(rpow1);
                        if( tensor && t_check) pre1+=ten*getExp_t(rpow1)*  tensor_pow_norm[lambda];
                        if( spinisospin && s_check) pre1+=iso*getExp_s(rpow1)*  spinisospin_pow_norm[lambda];
                    }
                    me2+=pre2*anli*anlj* lca::hiGamma(rpow2);
                    me1+=pre1*anli*anlj* lca::hiGamma(rpow1);
                }
            }
        }
        me2*=0.5*no;
        me1*=0.5*no;

        double me2_cm=0;
        double nocm= lca::ho_norm( NA, L )* lca::ho_norm( NB, L);
        for( int i= 0; i< NA+1; i++ ) {
            double anli= lca::laguerre_coeff( NA, L, i );
            for( int j= 0; j< NB+1; j++ ) {
                double anlj= lca::laguerre_coeff( NB, L, j );
                me2_cm+= anli* anlj* lca::hiGamma( 5+ 2*i+ 2*j+ 2*L );
            }
        }
        me2_cm*=0.5* nocm;

        return (me1 + me2* me2_cm)/A/nu;
    }
    // TA != TB -> 2Rrcos(theta) contribution
    else{

        int nA= pcA.getn();
        int nB= pcB.getn();
        int lA= pcA.getl();
        int lB= pcB.getl();
        int NA= pcA.getN();
        int NB= pcB.getN();
        int LA= pcA.getL();
        int LB= pcB.getL();
        int MLA= pcA.getML();
        int MLB= pcB.getML();
        int jA= pcA.getj();
        int jB= pcB.getj();
        int mjA= pcA.getmj();
        int mjB= pcB.getmj();
        int S= pcA.getS();
        int TB= pcB.getT();

        double me_R=0;
        double nocm= lca::ho_norm( NA, LA )* lca::ho_norm( NB, LB);
        for( int i= 0; i< NA+1; i++ ) {
            double anli= lca::laguerre_coeff( NA, LA, i );
            for( int j= 0; j< NB+1; j++ ) {
                double anlj= lca::laguerre_coeff( NB, LB, j );
                me_R+= anli* anlj* lca::hiGamma( 4+ 2*i+ 2*j+ LA+LB );
            }
        }

        me_R*=0.5* nocm;
        double total=0.;
        for( int lpB= jB-1; lpB <= jB+1; lpB++ ) {
            if( lpB < 0 ) continue;
            int lpA= lA; 
            double  threej1=  threej::threejs.get( 2*LB, 2, 2*LA, 0, 0, 0)
                        *threej::threejs.get( 2*lpB, 2, 2*lpA, 0, 0, 0);
            if(threej1==0) continue;

            double mecB, metB, mesB;
            int mecB_check=get_central_me( lpB, lB, mecB );
            int metB_check=get_tensor_me( lpB, lB, S, jB, TB, metB );
            int mesB_check=get_spinisospin_me( lpB, lB, S, TB, mesB );

            double me_r= 0;
            double no= lca::ho_norm( nA, lA)* lca::ho_norm( nB, lB );

            for( int i= 0; i < nA+1; i++ ) {
                double anli=  lca::laguerre_coeff( nA, lA, i );
                for( int j= 0; j < nB+1; j++ ) {
                    double anlj=  lca::laguerre_coeff( nB, lB, j );
                    for( int lambda= 0; lambda < 11; lambda++ ) {
                        double pre1=0.;
                        int rpow1= 4+2*i+2*j+lambda+lA+lB;
                        if( bcentral && mecB_check )  pre1-=  mecB* central_pow_norm[lambda]*getExp_c(rpow1);
                        if( tensor && metB_check) pre1+=metB*getExp_t(rpow1)*  tensor_pow_norm[lambda];
                        if( spinisospin && mesB_check) pre1+=mesB*getExp_s(rpow1)*  spinisospin_pow_norm[lambda];
                        me_r+=pre1*anli*anlj* lca::hiGamma(rpow1);
                    }
                }
            }
            me_r*=0.5*no;

            double angular=0.;
            for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                int mlpA= mjA-MS;
                int mlpB= mjB-MS;
                //This restriction follows from the 2 3j-symbols with non-zero lower indices 
                if( MLA+ mlpA != MLB+ mlpB ) continue;
                double cg= threej::threejs.get( 2*lpA, 2*S, 2*jA, 2*mlpA, 2*MS, -2*mjA)
                                    * threej::threejs.get( 2*lpB, 2*S, 2*jB, 2*mlpB, 2*MS, -2*mjB);
                if( cg == 0 ) continue;
                double interm=0.;
                for( int mq= -1; mq<= 1; mq++ ) {
                    double threej2=   threej::threejs.get( 2*LB, 2,  2*LA, 2*MLB, 2*mq , -2*MLA) //remaining 3j-symbols line 5&6 master formula
                                    * threej::threejs.get( 2*lpB, 2 , 2*lpA, 2*mlpB, -2*mq , -2*mlpA );
                    interm+=threej2*pow(-1,mq);
                }
                interm*=pow(-1,MLA+mlpA)*cg;
                angular+=interm;
            }// MS
            angular *= sqrt((2*jA+1)*(2*jB+1)*(2*LA+1)*(2.*LB+1)*(2.*lpA+1)*(2.*lpB+1))
                        *pow( -1, mjA+mjB+lpA+lpB)*threej1*me_r;
            total+=angular;
        }// lpA
        return 2.*total*me_R/nu/A; // nu for units
    }//TA!=TB
  
}


double rms_iso_ob::get_me_corr_both( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& /*link*/){
    int nAs= params.nA;
    int lAs= params.lA;
    int nBs= params.nB;
    int lBs= params.lB;

    if( pcA.getS() != pcB.getS() ) return 0.;
    if( nAs > -1 && pcA.getn() != nAs ) return 0.;
    if( nBs > -1 && pcB.getn() != nBs ) return 0.;
    if( lAs > -1 && pcA.getl() != lAs ) return 0.;
    if( lBs > -1 && pcB.getl() != lBs ) return 0.;


    if(pcA.getT() == pcB.getT()){
        if( pcA.getj() != pcB.getj() ) return 0.;
        if( pcA.getmj() != pcB.getmj() ) return 0.;
        if( pcA.getL() != pcB.getL() ) return 0.;
        if( pcA.getML() != pcB.getML() ) return 0.;


        int nA= pcA.getn();
        int nB= pcB.getn();
        int lA= pcA.getl();
        int lB= pcB.getl();
        int NA= pcA.getN();
        int NB= pcB.getN();
        int L= pcA.getL();
        int S = pcA.getS();
        int TA = pcB.getT();
        int TB = pcB.getT();
        int j = pcA.getj();

        double norm_rel= lca::ho_norm( nA, lA)* lca::ho_norm( nB, lB );
        double norm_cm= lca::ho_norm( NA, L)* lca::ho_norm( NB, L);

        double me2_cm=0;
        for( int i= 0; i< NA+1; i++ ) {
            double anli= lca::laguerre_coeff( NA, L, i );
            for( int j= 0; j< NB+1; j++ ) {
                double anlj= lca::laguerre_coeff( NB, L, j );
                me2_cm+= anli* anlj* lca::hiGamma( 5+ 2*i+ 2*j+ 2*L );
            }
        }
        me2_cm*=0.5*norm_cm;

        double me1= 0;
        double me2= 0;
        for( int lp= j-1; lp<= j+1; lp++ ) {
            if( lp < 0 ) continue;
            double mecA, mecB, metA, metB, mesA, mesB;
            
            int mecA_check=get_central_me( lp, lA, mecA );
            int mecB_check=get_central_me( lp, lB, mecB );
            int metA_check=get_tensor_me( lp, lA, S, j, TA, metA );
            int metB_check=get_tensor_me( lp, lB, S, j, TB, metB );
            int mesA_check=get_spinisospin_me( lp, lA, S, TA, mesA );
            int mesB_check=get_spinisospin_me( lp, lB, S, TB, mesB );

            for( int i= 0; i < nA+1; i++ ) {
                double anli=  lca::laguerre_coeff( nA, lA, i );
                for( int j= 0; j < nB+1; j++ ) {
                    double anlj=  lca::laguerre_coeff( nB, lB, j );
                    for( int lambdai= 0; lambdai < 11; lambdai++ ) {
                        for( int lambdaj= 0; lambdaj < 11; lambdaj++ ) {
                            int rpow1= 5+2*i+2*j+lambdai+lambdaj+lA+lB;
                            int rpow2= rpow1-2;
                            double me1_fact=0., me2_fact=0.;
                            if( bcentral && mecA_check && mecB_check ) {
                                if( NA == NB ) me1_fact+= central_pow_norm[lambdai]*central_pow_norm[lambdaj]* getExp_cc(rpow1) * mecA* mecB;
                                me2_fact+= central_pow_norm[lambdai]*central_pow_norm[lambdaj]* getExp_cc(rpow2) * mecA* mecB;
                            }
                            if( tensor && metA_check && metB_check ) {
                                if( NA == NB ) me1_fact+= tensor_pow_norm[lambdai]*tensor_pow_norm[lambdaj]* getExp_tt(rpow1) * metA* metB;
                                me2_fact+= tensor_pow_norm[lambdai]*tensor_pow_norm[lambdaj]* getExp_tt(rpow2) * metA* metB;

                            }
                            
                            if( spinisospin && mesA_check && mesB_check ) {
                                if( NA == NB ) me1_fact+= spinisospin_pow_norm[lambdai]*spinisospin_pow_norm[lambdaj]* getExp_ss(rpow1) * mesA* mesB;
                                me2_fact+= spinisospin_pow_norm[lambdai]*spinisospin_pow_norm[lambdaj]* getExp_ss(rpow2) * mesA* mesB;

                            }
                            if( bcentral && tensor ) {
                                if(mecA_check && metB_check){
                                    if( NA == NB ) me1_fact-= central_pow_norm[lambdai]* tensor_pow_norm[lambdaj]* getExp_ct(rpow1) * ( mecA*metB );
                                    me2_fact-= central_pow_norm[lambdai]* tensor_pow_norm[lambdaj]* getExp_ct(rpow2) * ( mecA*metB );
                                }
                                if(metA_check && mecB_check){
                                    if( NA == NB ) me1_fact-= tensor_pow_norm[lambdai]* central_pow_norm[lambdaj]* getExp_ct(rpow1) * ( metA* mecB );
                                    me2_fact-= tensor_pow_norm[lambdai]* central_pow_norm[lambdaj]* getExp_ct(rpow2) * ( metA*mecB );
                                }
                            }
                            if( bcentral && spinisospin ) {
                                if(mecA_check && mesB_check){
                                    if( NA == NB ) me1_fact-= central_pow_norm[lambdai]* spinisospin_pow_norm[lambdaj]* getExp_cs(rpow1) * ( mecA*mesB );
                                    me2_fact-= central_pow_norm[lambdai]* spinisospin_pow_norm[lambdaj]* getExp_cs(rpow2) * ( mecA*mesB );
                                }
                                if(mesA_check && mecB_check){
                                    if( NA == NB ) me1_fact-= spinisospin_pow_norm[lambdai]* central_pow_norm[lambdaj]* getExp_cs(rpow1) * ( mesA* mecB );
                                    me2_fact-= spinisospin_pow_norm[lambdai]* central_pow_norm[lambdaj]* getExp_cs(rpow2) * ( mesA*mecB );
                                }
                            }
                            if( spinisospin && tensor ) {
                                if(mesA_check && metB_check){
                                    if( NA == NB ) me1_fact+= spinisospin_pow_norm[lambdai]* tensor_pow_norm[lambdaj]* getExp_ts(rpow1) * ( mesA*metB );
                                    me2_fact+= spinisospin_pow_norm[lambdai]* tensor_pow_norm[lambdaj]* getExp_ts(rpow2) * ( mesA*metB );
                                }
                                if(metA_check && mesB_check){
                                    if( NA == NB ) me1_fact+= tensor_pow_norm[lambdai]* spinisospin_pow_norm[lambdaj]* getExp_ts(rpow1) * ( metA* mesB );
                                    me2_fact+= tensor_pow_norm[lambdai]* spinisospin_pow_norm[lambdaj]* getExp_ts(rpow2) * ( metA*mesB );
                                }
                            }
                            me1+=me1_fact*anli*anlj* lca::hiGamma( rpow1 ) ;
                            me2+=me2_fact*anli*anlj* lca::hiGamma( rpow2 );
                        }
                    }
                }
            }
        }
        return ( me1+ me2* me2_cm)*0.5* norm_rel/A/nu;
    }
    // TA != TB -> 2Rrcos(theta) contribution
    else{

        int nA= pcA.getn();
        int nB= pcB.getn();
        int lA= pcA.getl();
        int lB= pcB.getl();
        int NA= pcA.getN();
        int NB= pcB.getN();
        int LA= pcA.getL();
        int LB= pcB.getL();
        int MLA= pcA.getML();
        int MLB= pcB.getML();
        int jA= pcA.getj();
        int jB= pcB.getj();
        int mjA= pcA.getmj();
        int mjB= pcB.getmj();
        int S= pcA.getS();
        int TA= pcA.getT();
        int TB= pcB.getT();

        double me_R=0;
        double nocm= lca::ho_norm( NA, LA )* lca::ho_norm( NB, LB);
        for( int i= 0; i< NA+1; i++ ) {
            double anli= lca::laguerre_coeff( NA, LA, i );
            for( int j= 0; j< NB+1; j++ ) {
                double anlj= lca::laguerre_coeff( NB, LB, j );
                me_R+= anli* anlj* lca::hiGamma( 4+ 2*i+ 2*j+ LA+LB );
            }
        }

        me_R*=0.5* nocm;

        double total=0.;
        for( int lpA= jA-1; lpA <= jA+1; lpA++ ) {
            if( lpA < 0 ) continue;
            for( int lpB= jB-1; lpB <= jB+1; lpB++ ) {
                if( lpB < 0 ) continue;
                double  threej1=  threej::threejs.get( 2*LB, 2, 2*LA, 0, 0, 0)
                            *threej::threejs.get( 2*lpB, 2, 2*lpA, 0, 0, 0);
                if(threej1==0) continue;

                double mecA, mecB, metA, metB, mesA, mesB;
                int mecA_check=get_central_me( lpA, lA, mecA );
                int mecB_check=get_central_me( lpB, lB, mecB );
                int metA_check=get_tensor_me( lpA, lA, S, jA, TA, metA );
                int metB_check=get_tensor_me( lpB, lB, S, jB, TB, metB );
                int mesA_check=get_spinisospin_me( lpA, lA, S, TA, mesA );
                int mesB_check=get_spinisospin_me( lpB, lB, S, TB, mesB );

                double me_r= 0;
                double no= lca::ho_norm( nA, lA)* lca::ho_norm( nB, lB);

                for( int i= 0; i < nA+1; i++ ) {
                    double anli=  lca::laguerre_coeff( nA, lA, i );
                    for( int j= 0; j < nB+1; j++ ) {
                        double anlj=  lca::laguerre_coeff( nB, lB, j );
                        for( int lambdai= 0; lambdai < 11; lambdai++ ) {
                            for( int lambdaj= 0; lambdaj < 11; lambdaj++ ) {
                                int rpow1= 4+2*i+2*j+lambdai+lambdaj+lA+lB;
                                double me1_fact=0.;
                                if( bcentral && mecA_check && mecB_check ) {
                                    me1_fact+= central_pow_norm[lambdai]*central_pow_norm[lambdaj]* getExp_cc(rpow1) * mecA* mecB;
                                }
                                if( tensor && metA_check && metB_check ) {
                                    me1_fact+= tensor_pow_norm[lambdai]*tensor_pow_norm[lambdaj]* getExp_tt(rpow1) * metA* metB;
                                }                           
                                if( spinisospin && mesA_check && mesB_check ) {
                                    me1_fact+= spinisospin_pow_norm[lambdai]*spinisospin_pow_norm[lambdaj]* getExp_ss(rpow1) * mesA* mesB;
                                }
                                if( bcentral && tensor ) {
                                    if(mecA_check && metB_check){
                                        me1_fact-= central_pow_norm[lambdai]* tensor_pow_norm[lambdaj]* getExp_ct(rpow1) * ( mecA*metB );
                                    }
                                    if(metA_check && mecB_check){
                                        me1_fact-= tensor_pow_norm[lambdai]* central_pow_norm[lambdaj]* getExp_ct(rpow1) * ( metA* mecB );
                                    }
                                }
                                if( bcentral && spinisospin ) {
                                    if(mecA_check && mesB_check){
                                        me1_fact-= central_pow_norm[lambdai]* spinisospin_pow_norm[lambdaj]* getExp_cs(rpow1) * ( mecA*mesB );
                                    }
                                    if(mesA_check && mecB_check){
                                        me1_fact-= spinisospin_pow_norm[lambdai]* central_pow_norm[lambdaj]* getExp_cs(rpow1) * ( mesA* mecB );
                                    }
                                }
                                if( spinisospin && tensor ) {
                                    if(mesA_check && metB_check){
                                        me1_fact+= spinisospin_pow_norm[lambdai]* tensor_pow_norm[lambdaj]* getExp_ts(rpow1) * ( mesA*metB );
                                    }
                                    if(metA_check && mesB_check){
                                        me1_fact+= tensor_pow_norm[lambdai]* spinisospin_pow_norm[lambdaj]* getExp_ts(rpow1) * ( metA* mesB );
                                    }
                                }
                                me_r+=me1_fact*anli*anlj* lca::hiGamma( rpow1 ) ;
                            } //lambdaj
                        } //lambdai
                    } //j
                } //i
                me_r*=0.5*no;

                double angular=0.;
                for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                    int mlpA= mjA-MS;
                    int mlpB= mjB-MS;
                    //This restriction follows from the 2 3j-symbols with non-zero lower indices 
                    if( MLA+ mlpA != MLB+ mlpB ) continue;
                    double cg= threej::threejs.get( 2*lpA, 2*S, 2*jA, 2*mlpA, 2*MS, -2*mjA)
                                        * threej::threejs.get( 2*lpB, 2*S, 2*jB, 2*mlpB, 2*MS, -2*mjB);
                    if( cg == 0 ) continue;
                    double interm=0.;
                    for( int mq= -1; mq<= 1; mq++ ) {
                        double threej2=   threej::threejs.get( 2*LB, 2,  2*LA, 2*MLB, 2*mq , -2*MLA) //remaining 3j-symbols line 5&6 master formula
                                        * threej::threejs.get( 2*lpB, 2 , 2*lpA, 2*mlpB, -2*mq , -2*mlpA );
                        interm+=threej2*pow(-1,mq);
                    }
                    interm*=pow(-1,MLA+mlpA)*cg;
                    angular+=interm;
                }// MS
                angular *= sqrt((2*jA+1)*(2*jB+1)*(2*LA+1)*(2.*LB+1)*(2.*lpA+1)*(2.*lpB+1))
                            *pow( -1, mjA+mjB+lpA+lpB)*threej1*me_r;
                total+=angular;
            }// lpA
        }// lpB
        return 2.*total*me_R/nu/A; // nu for units
    }//TA!=TB




}

double rms_iso_ob::getExp_c(const int i) const{
    if(i<64) return exp_c_norm[i];
    else throw lca::Error("exp_c_norm array not big enough");

}

double rms_iso_ob::getExp_t(const int i) const{
    if(i<64) return exp_t_norm[i];
    else throw lca::Error("exp_t_norm array not big enough");

}

double rms_iso_ob::getExp_s(const int i) const{
    if(i<64) return exp_s_norm[i];
    else throw lca::Error("exp_s_norm array not big enough");

}

double rms_iso_ob::getExp_cc(const int i) const{
    if(i<64) return exp_cc_norm[i];
    else throw lca::Error("exp_cc_norm array not big enough");

}

double rms_iso_ob::getExp_tt(const int i) const{
    if(i<64) return exp_tt_norm[i];
    else throw lca::Error("exp_tt_norm array not big enough");

}

double rms_iso_ob::getExp_ss(const int i) const{
    if(i<64) return exp_ss_norm[i];
    else throw lca::Error("exp_ss_norm array not big enough");

}

double rms_iso_ob::getExp_ct(const int i) const{
    if(i<64) return exp_ct_norm[i];
    else throw lca::Error("exp_ct_norm array not big enough");

}

double rms_iso_ob::getExp_cs(const int i) const{
    if(i<64) return exp_cs_norm[i];
    else throw lca::Error("exp_cs_norm array not big enough");

}

double rms_iso_ob::getExp_ts(const int i) const{
    if(i<64) return exp_ts_norm[i];
    else throw lca::Error("exp_ts_norm array not big enough");

}
