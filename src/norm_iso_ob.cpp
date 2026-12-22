#include "lca_error.h"
#include "norm_iso_ob.h"

#include <algorithm>
using std::min;
#include <iostream>
using std::cout;
using std::endl;
#include "correlation_functions.h"
#include <cassert> //< testing... Camille
#include <gsl/gsl_vector.h>
#include <tuple>

norm_iso_ob::norm_iso_ob(NucleusIso* nucleus, const IsoMatrixElement &norm , double a, double b, bool hard, bool central, bool tensor, bool isospin)
    : operator_virtual_iso_ob( nucleus,norm , a, b, hard, central, tensor, isospin) {

    double sqrtnu=sqrt(nu);
    for(int i=0;i<11;i++){
        // division because dimensionless variable x in D.19
        central_pow_norm[i]=get_central_pow( i, hard )/ pow( sqrtnu, i );
        tensor_pow_norm[i]=get_tensor_pow( i )/ pow( sqrtnu, i );
        spinisospin_pow_norm[i]=get_spinisospin_pow( i )/ pow( sqrtnu, i );
    }

    for(int i=0;i<64;i++){
        double arg=1./sqrt(1.+get_central_exp(hard)/nu);
        exp_c_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+get_tensor_exp()/nu);
        exp_t_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+get_spinisospin_exp()/nu);
        exp_s_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+2.*get_central_exp(hard)/nu);
        exp_cc_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+2.*get_tensor_exp()/nu);
        exp_tt_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+2.*get_spinisospin_exp()/nu);
        exp_ss_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+(get_central_exp(hard)+get_tensor_exp())/nu);
        exp_ct_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+(get_spinisospin_exp()+get_tensor_exp())/nu);
        exp_ts_norm[i]=pow(arg, i);
        arg=1./sqrt(1.+(get_central_exp(hard)+get_spinisospin_exp())/nu);
        exp_cs_norm[i]=pow(arg, i);
    }


}

double norm_iso_ob::get_me( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& /*link*/)
{
    struct norm_ob_params* nob= (struct norm_ob_params*) params;
    int nAs= nob->nA;
    int lAs= nob->lA;
    int nBs= nob->nB;
    int lBs= nob->lB;
    
    //has to be diagonal in all quantum numbers
    if( pcA.getS() != pcB.getS() ) return 0.;
    if( pcA.getj() != pcB.getj() ) return 0.;
    if( pcA.getmj() != pcB.getmj() ) return 0.;
    if( pcA.getT() != pcB.getT() ) return 0.;  // 1+(-1)^TA_TB factor from operator (see the manual, section "Isospin projection part")
    // if( pcA.getMT() != pcB.getMT() ) return 0.;
    if( pcA.getN() != pcB.getN() ) return 0.;
    if( pcA.getL() != pcB.getL() ) return 0.;
    if( pcA.getML() != pcB.getML() ) return 0.;
    if( pcA.getn() != pcB.getn() ) return 0.;
    if( pcA.getl() != pcB.getl() ) return 0.;
    int l= pcA.getl();
    int n= pcA.getn();
    if( nAs > -1 && n != nAs ) return 0.;
    if( nBs > -1 && n != nBs ) return 0.;
    if( lAs > -1 && l != lAs ) return 0.;
    if( lBs > -1 && l != lBs ) return 0.;

    
    return 2./A;

}

double norm_iso_ob::get_me_corr_right( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& /*link*/)
{
    struct norm_ob_params* nob= (struct norm_ob_params*) params;
    int nAs= nob->nA;
    int lAs= nob->lA;
    int nBs= nob->nB;
    int lBs= nob->lB;
    // If diagonal is left = right,
    // so it is not necessary to calculate right
    if( nAs == nBs && lAs == lBs )
        return 0.;


    
    double sum= 0;

    // The correlation operator keeps S j m_j T M_T N L M_L unchanged
    // any correlation function can give overlap between different n
    // tensor can give overlap between different l
    if( pcA.getS()  != pcB.getS()  ) return 0.;
    if( pcA.getj()  != pcB.getj()  ) return 0.;
    if( pcA.getmj() != pcB.getmj() ) return 0.;
    if( pcA.getN()  != pcB.getN()  ) return 0.;
    if( pcA.getL()  != pcB.getL()  ) return 0.;
    if( pcA.getML() != pcB.getML() ) return 0.;
    if( pcA.getT() != pcB.getT() ) return 0.;  // 1+(-1)^TA_TB factor from operator (see the manual, section "Isospin projection part")    
    int lA= pcA.getl();
    int lB= pcB.getl();
    int nA= pcA.getn();
    int nB= pcB.getn();
    if( nAs > -1 && nA != nAs ) return 0.;
    if( nBs > -1 && nB != nBs ) return 0.;
    if( lAs > -1 && lA != lAs ) return 0.;
    if( lBs > -1 && lB != lBs ) return 0.;



    int S= pcA.getS();
    int j= pcA.getj();
    int T= pcB.getT();
    double cen, ten, iso;
    int c_check=get_central_me( lA, lB, cen );
    int t_check=get_tensor_me( lA, lB, S, j, T, ten );
    int s_check=get_spinisospin_me( lA, lB, S, T, iso);

    double norm_ho= ho_norm( nA, lA)* ho_norm( nB, lB );
    for( int i= 0; i < nA+1; i++ ) {
        double anli=  laguerre_coeff( nA, lA, i );
        for( int j= 0; j < nB+1; j++ ) {
            double anlj=  laguerre_coeff( nB, lB, j );
            for( int lambda= 0; lambda < 11; lambda++ ) {
                int N= 3+2*i+2*j+lambda+lA+lB;
                double pre=0.;
                if( bcentral && c_check ) pre-= cen* getExp_c(N)*  central_pow_norm[lambda];
                if( tensor && t_check) pre+=ten*getExp_t(N)*  tensor_pow_norm[lambda];
                if( spinisospin && s_check) pre+=iso*getExp_s(N)*  spinisospin_pow_norm[lambda];
                sum+= anli* anlj * hiGamma(N)*pre;
            }
        }
    }
    sum*=  norm_ho* 0.5;

    return sum*2./A;
}

double norm_iso_ob::get_me_corr_left( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& /*link*/)
{
    struct norm_ob_params* nob= (struct norm_ob_params*) params;
    int nAs= nob->nA;
    int lAs= nob->lA;
    int nBs= nob->nB;
    int lBs= nob->lB;
    int factor_right= 1;
    // If diagonal is left = right,
    // so it is not necessary to calculate right


    if( nAs == nBs && lAs == lBs )
        factor_right*=2;



    double sum= 0;
    // The correlation operator keeps S j m_j T M_T N L M_L unchanged
    // any correlation function can give overlap between different n
    // tensor can give overlap between different l
    if( pcA.getS() != pcB.getS() ) return 0.;
    if( pcA.getj() != pcB.getj() ) return 0.;
    if( pcA.getmj() != pcB.getmj() ) return 0.;
    if( pcA.getN() != pcB.getN() ) return 0.;
    if( pcA.getL() != pcB.getL() ) return 0.;
    if( pcA.getML() != pcB.getML() ) return 0.;
    if( pcA.getT() != pcB.getT() ) return 0.;  // 1+(-1)^TA_TB factor from operator (see the manual, section "Isospin projection part")    
    int lA= pcA.getl();
    int lB= pcB.getl();
    int nA= pcA.getn();
    int nB= pcB.getn();
    if( nAs > -1 && nA != nAs ) return 0.;
    if( nBs > -1 && nB != nBs ) return 0.;
    if( lAs > -1 && lA != lAs ) return 0.;
    if( lBs > -1 && lB != lBs ) return 0.;


    int S= pcA.getS();
    int j= pcA.getj();
    int T= pcA.getT();
    double cen, ten, iso;
    int c_check=get_central_me( lB, lA, cen );
    int t_check=get_tensor_me( lB, lA, S, j, T, ten );
    int s_check=get_spinisospin_me( lB, lA, S, T, iso);

    double norm_ho= ho_norm( nA, lA)* ho_norm( nB, lB );
    for( int i= 0; i < nA+1; i++ ) {
        double anli=  laguerre_coeff( nA, lA, i );
        for( int j= 0; j < nB+1; j++ ) {
            double anlj=  laguerre_coeff( nB, lB, j );
            for( int lambda= 0; lambda < 11; lambda++ ) {
                int N= 3+2*i+2*j+lambda+lA+lB;
                double pre=0.;
                if( bcentral && c_check ) pre-= cen* getExp_c(N)*  central_pow_norm[lambda];
                if( tensor && t_check) pre+=ten*getExp_t(N)*  tensor_pow_norm[lambda];
                if( spinisospin && s_check) pre+=iso*getExp_s(N)*  spinisospin_pow_norm[lambda];
                sum+= anli* anlj * hiGamma(N)*pre;
            }
        }
    }
    sum*=  norm_ho* 0.5;

    return sum*2./A*factor_right;

}

double norm_iso_ob::get_me_corr_both( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& /*link*/)
{
    struct norm_ob_params* nob= (struct norm_ob_params*) params;
    int nAs= nob->nA;
    int lAs= nob->lA;
    int nBs= nob->nB;
    int lBs= nob->lB;

    // The correlation operator keeps S j m_j T M_T N L M_L unchanged
    // any correlation function can give overlap between different n
    // tensor can give overlap between different l
    if( pcA.getS() != pcB.getS() ) return 0.;
    if( pcA.getj() != pcB.getj() ) return 0.;
    if( pcA.getmj() != pcB.getmj() ) return 0.;
    if( pcA.getN() != pcB.getN() ) return 0.;
    if( pcA.getL() != pcB.getL() ) return 0.;
    if( pcA.getML() != pcB.getML() ) return 0.;
    if( pcA.getT() != pcB.getT() ) return 0.;  // 1+(-1)^TA_TB factor from operator (see the manual, section "Isospin projection part")
    int lA= pcA.getl();
    int lB= pcB.getl();
    int nA= pcA.getn();
    int nB= pcB.getn();
    if( nAs > -1 && nA != nAs ) return 0.;
    if( nBs > -1 && nB != nBs ) return 0.;
    if( lAs > -1 && lA != lAs ) return 0.;
    if( lBs > -1 && lB != lBs ) return 0.;

    int TA= pcA.getT();
    int TB= pcB.getT();


    int S= pcA.getS();
    int j= pcA.getj();
    double norm_ho= ho_norm( nA, lA)* ho_norm( nB, lB );

    double sum= 0;
    for( int lp= j-1; lp<= j+1; lp++ ) {
        if( lp < 0 ) continue;
        double mecA, mecB, metA, metB, mesA, mesB;
        get_central_me( lp, lA, mecA );
        get_central_me( lp, lB, mecB );
        get_tensor_me( lp, lA, S, j, TA, metA );
        get_tensor_me( lp, lB, S, j, TB, metB );
        get_spinisospin_me( lp, lA, S, TA, mesA );
        get_spinisospin_me( lp, lB, S, TB, mesB );

        for( int i= 0; i < nA+1; i++ ) {
            double anli=  laguerre_coeff( nA, lA, i );
            for( int j= 0; j < nB+1; j++ ) {
                double anlj=  laguerre_coeff( nB, lB, j );
                for( int lambdai= 0; lambdai < 11; lambdai++ ) {
                    for( int lambdaj= 0; lambdaj < 11; lambdaj++ ) {
                        int N= 3+2*i+2*j+lambdai+lambdaj+lA+lB;
                        double prefactor_sum= 0;
                        if( bcentral && mecA && mecB ) {
                            prefactor_sum+= mecA* mecB* central_pow_norm[lambdai] * central_pow_norm[lambdaj] *getExp_cc(N);
                        }
                        if( tensor && metA && metB ) {
                            prefactor_sum+= metA* metB* tensor_pow_norm[lambdai] * tensor_pow_norm[lambdaj] * getExp_tt(N);
                        }
                        if( spinisospin && mesA && mesB ) {
                            prefactor_sum+= mesA* mesB* spinisospin_pow_norm[lambdai] *spinisospin_pow_norm[lambdaj] * getExp_ss(N);
                        }
                        if( tensor && bcentral ) {
                            prefactor_sum-= mecA* metB* central_pow_norm[lambdai] * tensor_pow_norm[lambdaj] * getExp_ct(N);

                            prefactor_sum-= metA* mecB* tensor_pow_norm[lambdai] *central_pow_norm[lambdaj] * getExp_ct(N);
                        }
                        if( spinisospin && bcentral ) {
                            prefactor_sum-= mecA* mesB* central_pow_norm[lambdai] *spinisospin_pow_norm[lambdaj]  * getExp_cs(N);

                            prefactor_sum-= mesA* mecB* spinisospin_pow_norm[lambdai] * central_pow_norm[lambdaj]  * getExp_cs(N);
                        }
                        if( tensor && spinisospin ) {
                            prefactor_sum+= mesA* metB* spinisospin_pow_norm[lambdai] * tensor_pow_norm[lambdaj] * getExp_ts(N);

                            prefactor_sum+= metA* mesB* tensor_pow_norm[lambdai] * spinisospin_pow_norm[lambdaj] * getExp_ts(N);
                        }
                        sum+= anli* anlj* prefactor_sum* hiGamma(N);
                    }
                }
            }
        }
    }
    sum*= norm_ho* 0.5;
    return sum*2./A;

}

double norm_iso_ob::getExp_c(const int i) const{
    if(i<64) return exp_c_norm[i];
    else throw lca::Error("exp_c_norm array not big enough");

}

double norm_iso_ob::getExp_t(const int i) const{
    if(i<64) return exp_t_norm[i];
    else throw lca::Error("exp_t_norm array not big enough");

}

double norm_iso_ob::getExp_s(const int i) const{
    if(i<64) return exp_s_norm[i];
    else throw lca::Error("exp_s_norm array not big enough");

}

double norm_iso_ob::getExp_cc(const int i) const{
    if(i<64) return exp_cc_norm[i];
    else throw lca::Error("exp_cc_norm array not big enough");

}

double norm_iso_ob::getExp_tt(const int i) const{
    if(i<64) return exp_tt_norm[i];
    else throw lca::Error("exp_tt_norm array not big enough");

}

double norm_iso_ob::getExp_ss(const int i) const{
    if(i<64) return exp_ss_norm[i];
    else throw lca::Error("exp_ss_norm array not big enough");

}

double norm_iso_ob::getExp_ct(const int i) const{
    if(i<64) return exp_ct_norm[i];
    else throw lca::Error("exp_ct_norm array not big enough");

}

double norm_iso_ob::getExp_cs(const int i) const{
    if(i<64) return exp_cs_norm[i];
    else throw lca::Error("exp_cs_norm array not big enough");

}

double norm_iso_ob::getExp_ts(const int i) const{
    if(i<64) return exp_ts_norm[i];
    else throw lca::Error("exp_ts_norm array not big enough");
}
