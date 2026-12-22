#include "lca_error.h"
#include <vector>
#include <array>
#include <map>
#include <memory>
#include "log.h"
#include "provenance.h"
#include "options.h"
#include "density_iso_ob3.h"

#include "threej.h"
#include "projected_links.h"
#include <omp.h>
#include <algorithm>
using std::min;
using std::max;
#include <fstream>
using std::ofstream;
#include <sstream>
using std::stringstream;
#include <iostream>
using std::endl;
using std::cout;
using std::cerr;
#include <string>
using std::string;
using std::to_string;
#include<iomanip>
#include<vector>

#include <cassert> // for testing purposes

density_iso_ob3::density_iso_ob3(NucleusIso* nucleus, const IsoMatrixElement &norm, double a, double b, bool hard, bool central, bool tensor, bool isospin,  int qmax)
    : operator_virtual_iso_ob( nucleus,norm , a, b , hard, central, tensor, isospin),
      qmax( qmax )
{
    lca::logger::debug() << "[Density_ob3] ob density operator made" << endl;
}

density_iso_ob3::~density_iso_ob3()
{

}


void density_iso_ob3::write(const string& outputdir, const string& name, double& intmf, double& intcorr, int nA, int lA, int nB, int lB, const int hard )
{
    stringstream filenamepp;
    string prefix = "/dens_iso_ob5."; 
    filenamepp << outputdir << prefix <<  "hard" << to_string(hard) << ".nu" << to_string(nu) << "." << 1 << 1 << ".";
    stringstream filenamenn;
    filenamenn << outputdir << prefix <<  "hard" << to_string(hard) << ".nu" << to_string(nu) << "." <<-1 << -1 << ".";
    stringstream filenamenpp;
    filenamenpp << outputdir << prefix <<  "hard" << to_string(hard) << ".nu" << to_string(nu) << "." <<-1 << 1 << ".";
    stringstream filenamenpn;
    filenamenpn << outputdir << prefix <<  "hard" << to_string(hard) << ".nu" << to_string(nu) << "." <<-1 << 1 << ".";
    stringstream filenamep;
    filenamep << outputdir << prefix <<  "hard" << to_string(hard) << ".nu" << to_string(nu) << "." <<0 << 0 << ".";
    stringstream filenamen;
    filenamen << outputdir << prefix <<  "hard" << to_string(hard) << ".nu" << to_string(nu) << "." <<0 << 0 << ".";
    stringstream filenameall;
    filenameall << outputdir << prefix <<  "hard" << to_string(hard) << ".nu" << to_string(nu) << "." << 0 << 0 << ".";


    filenamepp << bcentral << tensor << spinisospin << "."  << name << "." << nA << lA << nB << lB;
    filenamenn << bcentral << tensor << spinisospin << "."  << name << "." << nA << lA << nB << lB;
    filenamenpp << bcentral << tensor << spinisospin << "."  << name << "." << nA << lA << nB << lB;
    filenamenpn << bcentral << tensor << spinisospin << "."  << name << "." << nA << lA << nB << lB;
    filenamep << bcentral << tensor << spinisospin << "."  << name << "." << nA << lA << nB << lB;
    filenamen << bcentral << tensor << spinisospin << "."  << name << "." << nA << lA << nB << lB;
    filenameall << bcentral << tensor << spinisospin << "."  << name << "." << nA << lA << nB << lB;
    filenamenpp << ".p";
    filenamep << ".p";
    filenamenpn << ".n";
    filenamen << ".n";
    

    std::vector<std::string> fn = {filenamepp.str(), filenamenn.str(), filenamenpp.str(), filenamenpn.str(), filenamep.str(), filenamen.str(), filenameall.str()};
    write_files(fn, intmf, intcorr, nA, lA, nB, lB);
}

void density_iso_ob3::write_files(const std::vector<std::string>& fn, double& intmf, double& intcorr, int nA, int lA, int nB, int lB)
{
    ofstream filepp; lca::open_out(filepp, fn[0]);
    ofstream filenn; lca::open_out(filenn, fn[1]);
    ofstream filenpp; lca::open_out(filenpp, fn[2]);
    ofstream filenpn; lca::open_out(filenpn, fn[3]);
    ofstream filep; lca::open_out(filep, fn[4]);
    ofstream filen; lca::open_out(filen, fn[5]);
    ofstream fileall; lca::open_out(fileall, fn[6]);
    ofstream* files[7]={&filepp,&filenn,&filenpp,&filenpn,&filep,&filen,&fileall};

    time_t now = time(0);
    struct tm tstruct;
    char buf[100];
    tstruct = *localtime(&now);
    strftime(buf, sizeof(buf), "%Y-%m-%d.%X", &tstruct );

    for(int i=0;i<7;i++){
        *(files[i]) << "# " <<  buf << endl;
        *(files[i]) << provenance::header();
        *(files[i]) << "# omp_get_max_threads = " << omp_get_max_threads() << endl;
        *(files[i]) << "# qmax = " << qmax << endl;
        *(files[i]) << "# nAlA = " << nA << lA << endl;
        *(files[i]) << "# nBlB = " << nB << lB << endl;
        *(files[i]) << "# A = " << nucleus->getA();
        *(files[i]) << "  Z = " << nucleus->getZ();
        *(files[i]) << "# central = " << bcentral;
        *(files[i]) << "    tensor = " << tensor;
        *(files[i]) << "    spinisospin = " << spinisospin;
        *(files[i]) << endl;
        *(files[i]) << "# correlations = " << options::describe(options::Correlations(bcentral,tensor,spinisospin),hard?"hardcore":"vmc") << endl;
        *(files[i]) << "# norm = ";
        for(int j=0;j<4;j++) *(files[i]) << norm.getValue(j) << " ";
        *(files[i]) << norm.norm_p(nucleus->getA(),nucleus->getZ()) << " " << norm.norm_n(nucleus->getA(),nucleus->getZ()) << " " << norm.norm(nucleus->getA(),nucleus->getZ()) << endl;
        *(files[i]) << "#  " << std::setw( 6) << "k ";
        *(files[i]) << "   " << std::setw(10) << "mf";
        *(files[i]) << "   " << std::setw(10) << "corr";
        *(files[i]) << "   " << std::setw(10) << "total";
        *(files[i]) << "   " << std::setw(10) << "central";
        *(files[i]) << "   " << std::setw(10) << "tensor";
        *(files[i]) << "   " << std::setw(10) << "spin/iso";
        *(files[i]) << "   " << std::setw(10) << "ce/te";
        *(files[i]) << "   " << std::setw(10) << "ce/si";
        *(files[i]) << "   " << std::setw(10) << "te/si ";
        *(files[i]) << endl;
    }
    std::vector<double> integral_vec(7,0.), integral_mf_vec(7,0.);
    
    std::vector<double> kinenergy_mf_vec(7,0.), kinenergy_co_vec(7,0.);


    /*
     * The initialization phase sums over all pairs.
     * For every pairs all the OBMD is calculated, but instead of
     * calculating the integrals, the prefactor and other
     * information is stored in the density_ob_integrand* objects.
     * The sums over the angular momentum projections of the pairs are done first (fill_projected(), manual section "Sums over the
     * projections"). fill_direct() is the term by term sum with the sum_me_.. functions of operator_virtual_iso_ob, which store their
     * result in the void* params they receive; it gives the same tables and is kept as reference (test_projected_links).
     */
    lca::logger::debug() << "[Density_ob3] start initialization" << endl;
    density_iso_ob_integrand3 icc(nu);
    density_iso_ob_integrand3 itt(nu);
    density_iso_ob_integrand3 iss(nu);
    density_iso_ob_integrand3 ict(nu);
    density_iso_ob_integrand3 ics(nu);
    density_iso_ob_integrand3 ist(nu);
    density_iso_ob_integrand3 i0(nu);
    density_iso_ob_integrand3 ic(nu);
    density_iso_ob_integrand3 it(nu);
    density_iso_ob_integrand3 is(nu);
    dens_ob_params dop = { 0, nA, lA, nB, lB, &i0, &ic, &it, &is, &icc, &ict, &itt, &iss, &ics, &ist}; // first param (0) is for momentum

    fill_projected( dop );
    lca::logger::debug() << "[Density_ob3] initialization done ... " << endl; lca::logger::debug().flush();

    /*
     * All the to-be-calculated integrals and their prefactors are known
     * So it is time to perform the integrations for all values "k" (or "p" )
     * And write it out to file
     */

    double kstep= 0.10; //fm^-1
    const int nk = 50;
    // one text row and one set of integral contributions per (k, channel): written / summed in the order of k after the loop,
    // so the files are sorted in k and the sums do not depend on the thread schedule
    std::vector<std::array<std::ostringstream,7>> rows(nk);
    std::vector<std::array<std::array<double,4>,7>> sums(nk);
    #pragma omp parallel for schedule( dynamic, 1 ) num_threads(omp_get_max_threads())
    for( int int_k= 0; int_k< nk; int_k++ ) {
//    cout << int_k << endl;
        double k= int_k* kstep;
        density_ob_integrand_cf cf0 = density_ob_integrand_cf( A, k, nothing, nu );
        density_ob_integrand_cf cfc = density_ob_integrand_cf( A, k, hard? speedy::min_central_fit2_Hard : speedy::min_central_fit2_VMC, nu );
        density_ob_integrand_cf cft = density_ob_integrand_cf( A, k, speedy::tensor_fit2, nu );
        density_ob_integrand_cf cfs = density_ob_integrand_cf( A, k, speedy::spinisospin_fit2, nu );

        IsoMatrixElement mf, corr;

        {
            // factor 1/(A-1) because a one-body operator is calculated as 2-body
            // this was taken care of in operator_virtual_iso_ob::sum_me_coefs but that result isn't used here!!
            //rest of the factors is the 4\sqrt{2}/\pi in the master formula (eq:ob_master in the manual) 
            // + the normalisation supplied with the object (denominator matrix element)            
            mf= i0.get( cf0, cf0 )/norm*(2./M_PI*sqrt(8)/(A-1));  // we take info from the density_iso_ob_integrand3 objects
        }

        IsoMatrixElement corr_c=  ic.get( cfc, cf0 ) + icc.get( cfc, cfc );
        IsoMatrixElement corr_t=  it.get( cft, cf0 ) + itt.get( cft, cft );
        IsoMatrixElement corr_s= is.get( cfs, cf0 )  + iss.get( cfs, cfs );
        IsoMatrixElement corr_ct= ( ict.get( cfc, cft ));
        IsoMatrixElement corr_cs= ( ics.get( cfc, cfs ));
        IsoMatrixElement corr_st= ( ist.get( cfs, cft ));

        corr= (corr_c+ corr_t+ corr_s+ corr_ct+ corr_cs+ corr_st)/norm*(2./M_PI*sqrt(8));

        // the row of this k goes into a buffer, written in the order of k after the loop (the threads finish in any order)
        {
            for(int i=0;i<7;i++){
                std::ostream& out = rows[int_k][i];
                out << std::scientific << std::setprecision(3);
                out << std::setw(10) << k;
                out << "   " << std::setw(10) << mf.getValue(i);
                out << "   " << std::setw(10) << corr.getValue(i);
                out << "   " << std::setw(10) << (mf+ corr).getValue(i);
                out << "   " << std::setw(10) << (corr_c/norm).getValue(i)*(2./M_PI*sqrt(8));
                out << "   " << std::setw(10) << (corr_t/norm).getValue(i)*(2./M_PI*sqrt(8));
                out << "   " << std::setw(10) << (corr_s/norm).getValue(i)*(2./M_PI*sqrt(8));
                out << "   " << std::setw(10) << (corr_ct/norm).getValue(i)*(2./M_PI*sqrt(8));
                out << "   " << std::setw(10) << (corr_cs/norm).getValue(i)*(2./M_PI*sqrt(8));
                out << "   " << std::setw(10) << (corr_st/norm).getValue(i)*(2./M_PI*sqrt(8));
                out << endl;
                sums[int_k][i] = { kstep*k*k*(mf.getValue(i)), kstep*k*k*(corr.getValue(i)), kstep*k*k*k*k*(mf.getValue(i)), kstep*k*k*k*k*(corr.getValue(i)) }; //kinetic energy does not include mass denominator!!!
            }
        }
        if ( !(int_k%10) ) {
            lca::logger::debug() << k << " done by " << omp_get_thread_num() << "/" << omp_get_num_threads() << endl;
            //      cout << k << " done" << endl;
        }
    }
    for(int int_k=0; int_k<nk; int_k++){
        for(int i=0;i<7;i++){
            *(files[i]) << rows[int_k][i].str();
            integral_mf_vec[i]  += sums[int_k][i][0];
            integral_vec[i]     += sums[int_k][i][1];
            kinenergy_mf_vec[i] += sums[int_k][i][2];
            kinenergy_co_vec[i] += sums[int_k][i][3];
        }
    }
    for(int i=0;i<7;i++){
        *(files[i]) << std::scientific << std::setprecision(3); // the formatting of the rows (kept for the integrals)
        *(files[i]) << "# mf  integral is: " << integral_mf_vec[i] << endl;
        *(files[i]) << "# cor integral is: " << integral_vec[i] << endl;
        *(files[i]) << "# tot integral is: " << integral_vec[i]+ integral_mf_vec[i] << endl;
        *(files[i]) << "# elapsed time is: " << std::fixed << difftime(time(0),now) << " s " << endl;
        lca::close_out(*files[i], fn[i]);
    }
    intmf= integral_mf_vec[6];
    intcorr= integral_vec[6];
}


void density_iso_ob3::fill_direct( dens_ob_params& dop )
{
    sum_me_coefs( &dop );
    sum_me_corr( &dop );
}

void density_iso_ob3::fill_projected( dens_ob_params& dop )
{
    // in the order of lca::Term
    density_iso_ob_integrand3* const tables[] = { dop.i0, dop.ic, dop.it, dop.is, dop.icc, dop.ict, dop.itt, dop.iss, dop.ics, dop.ist };
    typedef lca::ProjectedLinks::State State;
    lca::project_strengths( nucleus->projected_links(), qmax, false, { bcentral, tensor, spinisospin }, { dop.nA, dop.lA, dop.nB, dop.lB },
        [&]( lca::Term term, const State& a, const State& b, int lb, int la, int k, int /*q*/, const IsoMatrixElement& val ) {
            tables[(int)term]->add( a.n, a.l, a.N, a.L, b.n, b.l, b.N, b.L, lb, la, k, val );
        } );
}


double density_iso_ob3::get_me( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& links)
{
    threej::Table& t3 = threej::local(); // per-thread 3j table, fetched once (hot loops below)
    struct dens_ob_params* dop = (struct dens_ob_params*) params;
    int nAs= dop->nA;
    int lAs= dop->lA;
    int nBs= dop->nB;
    int lBs= dop->lB;
    density_iso_ob_integrand3* integrand = dop->i0;

    assert( (pcA.getl()+pcA.getS()+pcA.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pcB.getl()+pcB.getS()+pcB.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pcA.getl()+pcA.getL())%2 == (pcB.getl()+pcB.getL())%2 ); // parity conservation

    // ob-momentum operator nor correlation operators change total spin
    // only applicable when obmd is summed over spin particle
    if( pcA.getS() != pcB.getS() ) return 0; 
    int nA= pcA.getn();
    int nB= pcB.getn();
    int lA= pcA.getl();
    int lB= pcB.getl();
    if( nAs > -1 && nA != nAs ) return 0;
    if( nBs > -1 && nB != nBs ) return 0;
    if( lAs > -1 && lA != lAs ) return 0;
    if( lBs > -1 && lB != lBs ) return 0;
    double preifactor=1.;


    int NA= pcA.getN();
    int NB= pcB.getN();
    int LA= pcA.getL();
    int LB= pcB.getL();
    int MLA= pcA.getML();
    int MLB= pcB.getML();
    int jA= pcA.getj();
    int jB= pcB.getj();
    const double sqrt_jAjB= sqrt(2*jA+1)*sqrt(2*jB+1); // does not depend on the loop variables
    int mjA= pcA.getmj();
    int mjB= pcB.getmj();
    int S= pcA.getS();

    IsoMatrixElement val(links.get_pplink(),links.get_nnlink(),0.5*links.get_nplink(), 0.5*links.get_nplink()*(((pcA.getT() == pcB.getT())?1.:-1.)));
    /*
     * In general, projected mf needs a higher qmax than correlated part,
     * So or we calculate them both separate for different qmax,
     * of calculate at once with different qmax
     */

    /* this function is called for paircoefficients that originate from
     * the same pair |\alpha_1,\alpha_2 >.
     * This means that there will exist certain relations between pcA and pcB
     * for example,. they have the same parity
     * (l_{\alpha_1} + l_{\alpha_2})%2 = (l + L)%2 = (l' + L')%2 => l-l'+L-L' is even
     * if S==S' and T==T' => l-l' is even => L-L' is even
     */
    std::vector<double> w_q; // 3j factors that depend on (q, lb, la, mq) only, see below

    for( int q= 0; q <= qmax; q++ ) {
        for( int lb = fabs( LA-q); lb <= LA+q; lb++ ) { //lb: k' in the master formula (eq:ob_master in the manual), restriction from 3j-symbol
            for( int la= fabs( LB-q); la <= LB+q; la++ ) { //la: k in the master formula (eq:ob_master in the manual), restriction from 3j-symbol
                //factor originating from the O(1)+O(2) + i factor (eq:ob_master in the manual)
                //see also the manual, section "One body operators acting on coupled states"
                double ifactor= preifactor*get_me12_factor(LA-LB+lb-la);
                if (ifactor==0.)
                    continue;
                // 3j symbols that do not depend on lpA, lpB, k, MS: w_q[mq+q] (also the m = 0 ones, whose parity usually kills the term)
                const double w0= t3.get( 2*LA, 2*lb, 2*q, 0, 0, 0) * t3.get( 2*LB, 2*la, 2*q, 0, 0, 0 );
                if( w0 == 0. )
                    continue;
                w_q.assign( 2*q+1, 0. );
                for( int mq= -q; mq<= q; mq++ ) {
                    w_q[mq+q]= w0 * t3.get( 2*LA, 2*lb , 2*q, 2*MLA, 2*(-mq-MLA) , 2*mq)
                               * t3.get( 2*LB, 2*la, 2*q, 2*MLB, 2*(-mq-MLB), 2*mq );
                }
                // SUM DUE TO CORRELATION OPERATORS lpA and lpB
                // NOTE THAT THE INTEGRATION IS IN NO WAY DIRECTLY AFFECTED BY CORRELATION OPERATOR
                // BUT THE ALLOWED k RANGE CAN CHANGE
                int lpA= lA;// lpA, lpB: l_p, l_q' in the master formula
                int lpB= lB;//lpA=lA, lpB=lB due to no correlation functions! [first summations on line 1 in master formula]

                //k: l1 in the master formula
                int kmin= max( abs(lpB-lb), abs(lpA-la) ); // (lpB lb k; 0 0 0) and (lpA la k; 0 0 0): k has the parity of lpB+lb and of lpA+la
                    if( (kmin+lpB+lb) & 1 ) kmin++;
                    const int kmax= (((lpB+lb)^(lpA+la)) & 1) ? -1 : min( lpB+lb, lpA+la );
                    for( int k= kmin; k <= kmax; k+= 2 ) {

                    double sum= 0;
                    for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                        int mlpA= mjA-MS;
                        int mlpB= mjB-MS;
                        //This restriction follows from the 4 3j-symbols with non-zero lower indices (master formula, eq:ob_master in the manual) 
                        if( MLA+ mlpA != MLB+ mlpB ) continue;
                        //third line master formula (eq:ob_master in the manual)
                        double cg= (((mjA+mjB+lpA+lpB) & 1) ? -1. : 1.)* sqrt_jAjB
                                   * t3.get( 2*lpA, 2*S, 2*jA, 2*mlpA, 2*MS, -2*mjA)
                                   * t3.get( 2*lpB, 2*S, 2*jB, 2*mlpB, 2*MS, -2*mjB);
                        if( cg == 0 ) continue;
                        double threej1= t3.get( 2*lpB, 2*lb, 2*k,0, 0, 0 )
                                        * t3.get( 2*lpA, 2*la, 2*k,0, 0, 0 );
                        if ( threej1 == 0 ) {
                            continue;
                        }
                        const double sqrts= sqrt( (2*LA+1)* (2*LB+1) * (2*lpA+1)* (2*lpB+1) )* (2*lb+1)* (2*la+1)* (2*q+1)*( 2*k+1); // independent of mq

                        // restrict m_q so that all projections obey |m| <= j: mlb=-mq-MLA, mla=-mq-MLB, mk=mq+MLA-mlpB
                        const int mqlo= max( max( -q, -lb-MLA ), max( -la-MLB, -k-MLA+mlpB ) );
                        const int mqhi= min( min( q, lb-MLA ), min( la-MLB, k-MLA+mlpB ) );
                        // the two m-dependent 3j symbols as rows (contiguous in m_q): (lpB lb k; mlpB mlb mk) at lb+mlb, (lpA la k; -mlpA -mla -mk) at la-mla
                        const double* rowB= t3.row( 2*lpB, 2*lb, 2*k, 2*mlpB );
                        const double* rowA= t3.row( 2*lpA, 2*la, 2*k, -2*mlpA );
                        for( int mq= mqlo; mq<= mqhi; mq++ ) {
                            int mlb= -mq-MLA;
                            int mla= -mq-MLB;
                            int mk= -mlb-mlpB;
                            double threej2=   w_q[mq+q] //remaining 3j-symbols line 5&6 master formula
                                            * ( rowB ? rowB[lb+mlb] : t3.get( 2*lpB, 2*lb , 2*k, 2*mlpB, 2*mlb , 2*mk ) )
                                            * ( rowA ? rowA[la-mla] : t3.get( 2*lpA, 2*la, 2*k,-2*mlpA,-2*mla,-2*mk ) );
                            if ( threej2 == 0 ) {
                                continue;
                            }
                            sum+= threej2* threej1*cg* sqrts;
                        } //m_q
                    } //m_S
                    if( fabs(sum)< 1e-10 ) {
                        continue;
                    }
                                        {
                        integrand->add( nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, val*(sum*ifactor) );
                    }
                } //k
            } //la
        } //lb
    }//q
    return 0;
}

double density_iso_ob3::get_me_corr_right( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& links)
{
    threej::Table& t3 = threej::local(); // per-thread 3j table, fetched once (hot loops below)
    struct dens_ob_params* dop = (struct dens_ob_params*) params;
    int nAs= dop->nA;
    int lAs= dop->lA;
    int nBs= dop->nB;
    int lBs= dop->lB;
    // If diagonal is left = right,
    // so it is not necesarry to calculate right

    if( nAs == nBs && lAs == lBs )
        return 0;

    density_iso_ob_integrand3* integrand_c = dop->ic;
    density_iso_ob_integrand3* integrand_t = dop->it;
    density_iso_ob_integrand3* integrand_s = dop->is;

    assert( (pcA.getl()+pcA.getS()+pcA.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pcB.getl()+pcB.getS()+pcB.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pcA.getl()+pcA.getL())%2 == (pcB.getl()+pcB.getL())%2 ); // parity conservation
    if( pcA.getS() != pcB.getS() ) return 0; //only correct when the obmd is summed over spin
    int nA= pcA.getn();
    int nB= pcB.getn();
    int lA= pcA.getl();
    int lB= pcB.getl();
    if( nAs > -1 && nA != nAs ) return 0;
    if( nBs > -1 && nB != nBs ) return 0;
    if( lAs > -1 && lA != lAs ) return 0;
    if( lBs > -1 && lB != lBs ) return 0;
    int NA= pcA.getN();
    int NB= pcB.getN();
    int LA= pcA.getL();
    int LB= pcB.getL();
    int MLA= pcA.getML();
    int MLB= pcB.getML();
    int jA= pcA.getj();
    int jB= pcB.getj();
    const double sqrt_jAjB= sqrt(2*jA+1)*sqrt(2*jB+1); // does not depend on the loop variables
    int mjA= pcA.getmj();
    int mjB= pcB.getmj();
    int S= pcA.getS();
    double preifactor=1.;
    int TB= pcB.getT();

    IsoMatrixElement val(links.get_pplink(),links.get_nnlink(),0.5*links.get_nplink(), 0.5*links.get_nplink()*(((pcA.getT() == pcB.getT())?1.:-1.)));

    std::vector<double> w_q; // 3j factors that depend on (q, lb, la, mq) only, see below

    for( int q= 0; q <= qmax; q++ ) {

        for( int lb = fabs( LA-q); lb <= LA+q; lb++ ) { //lb: k' in the master formula (eq:ob_master in the manual), restriction from 3j-symbol
            for( int la= fabs( LB-q); la <= LB+q; la++ ) { //la: k in the master formula (eq:ob_master in the manual), restriction from 3j-symbol
                //factor originating from the O(1)+O(2) + i factor (eq:ob_master in the manual)
                //see also the manual, section "One body operators acting on coupled states"
                double ifactor= preifactor*get_me12_factor(LA-LB+lb-la);
                if (ifactor==0.)
                    continue;
                // 3j symbols that do not depend on lpA, lpB, k, MS: w_q[mq+q] (also the m = 0 ones, whose parity usually kills the term)
                const double w0= t3.get( 2*LA, 2*lb, 2*q, 0, 0, 0) * t3.get( 2*LB, 2*la, 2*q, 0, 0, 0 );
                if( w0 == 0. )
                    continue;
                w_q.assign( 2*q+1, 0. );
                for( int mq= -q; mq<= q; mq++ ) {
                    w_q[mq+q]= w0 * t3.get( 2*LA, 2*lb , 2*q, -2*MLA,-2*(-mq-MLA) ,-2*mq)
                               * t3.get( 2*LB, 2*la, 2*q, 2*MLB, 2*(-mq-MLB), 2*mq );
                }
                // SUM DUE TO CORRELATION OPERATORS lpA and lpB
                // NOTE THAT THE INTEGRATION IS IN NO WAY DIRECTLY AFFECTED BY CORRELATION OPERATOR
                // BUT THE ALLOWED k RANGE CAN CHANGE
                // lpA, lpB: l_p, l_q' in the master formula
                //lpA=lA due to no correlation functions acting on the bra! [first summations on line 1 in master formula]
                for( int lpB= jB-1; lpB <= jB+1; lpB++ ) {
                    if( lpB < 0 ) continue;
                    int lpA= lA;

                    double mecB, metB, mesB;
                    int mecB_check=get_central_me( lpB, lB, mecB );
                    int metB_check=get_tensor_me( lpB, lB, S, jB, TB, metB );
                    int mesB_check=get_spinisospin_me( lpB, lB, S, TB, mesB );

                    //k: l1 in the master formula
                    int kmin= max( abs(lpB-lb), abs(lpA-la) ); // (lpB lb k; 0 0 0) and (lpA la k; 0 0 0): k has the parity of lpB+lb and of lpA+la
                    if( (kmin+lpB+lb) & 1 ) kmin++;
                    const int kmax= (((lpB+lb)^(lpA+la)) & 1) ? -1 : min( lpB+lb, lpA+la );
                    for( int k= kmin; k <= kmax; k+= 2 ) {

                        double sum= 0;
                        for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                            int mlpA= mjA-MS;
                            int mlpB= mjB-MS;
                            //This restriction follows from the 4 3j-symbols with non-zero lower indices (master formula, eq:ob_master in the manual) 
                            if( MLA+ mlpA != MLB+ mlpB ) continue;
                            //third line master formula (eq:ob_master in the manual)
                            double cg= (((mjA+mjB+lpA+lpB) & 1) ? -1. : 1.)* sqrt_jAjB
                                       * t3.get( 2*lpA, 2*S, 2*jA, 2*mlpA, 2*MS, -2*mjA)
                                       * t3.get( 2*lpB, 2*S, 2*jB, 2*mlpB, 2*MS, -2*mjB);
                            if( cg == 0 ) continue;
                            double threej1= t3.get( 2*lpB, 2*lb, 2*k,0, 0, 0 )
                                            * t3.get( 2*lpA, 2*la, 2*k,0, 0, 0 );
                            if ( threej1 == 0 ) {
                                continue;
                            }
                            const double sqrts= sqrt( (2*LA+1)* (2*LB+1) * (2*lpA+1)* (2*lpB+1) )* (2*lb+1)* (2*la+1)* (2*q+1)*( 2*k+1); // independent of mq

                            // restrict m_q so that all projections obey |m| <= j: mlb=-mq-MLA, mla=-mq-MLB, mk=mq+MLA-mlpB
                        const int mqlo= max( max( -q, -lb-MLA ), max( -la-MLB, -k-MLA+mlpB ) );
                        const int mqhi= min( min( q, lb-MLA ), min( la-MLB, k-MLA+mlpB ) );
                        // the two m-dependent 3j symbols as rows (contiguous in m_q): (lpB lb k; mlpB mlb mk) at lb+mlb, (lpA la k; -mlpA -mla -mk) at la-mla
                        const double* rowB= t3.row( 2*lpB, 2*lb, 2*k, 2*mlpB );
                        const double* rowA= t3.row( 2*lpA, 2*la, 2*k, -2*mlpA );
                        for( int mq= mqlo; mq<= mqhi; mq++ ) {
                            int mlb= -mq-MLA;
                            int mla= -mq-MLB;
                            int mk= -mlb-mlpB;
                            double threej2=   w_q[mq+q] //remaining 3j-symbols line 5&6 master formula
                                                * ( rowB ? rowB[lb+mlb] : t3.get( 2*lpB, 2*lb , 2*k, 2*mlpB, 2*mlb , 2*mk ) )
                                                * ( rowA ? rowA[la-mla] : t3.get( 2*lpA, 2*la, 2*k,-2*mlpA,-2*mla,-2*mk ) );
                                if ( threej2 == 0 ) {
                                    continue;
                                }
                                sum+= threej2* threej1*cg* sqrts;
                            } //m_q
                        } //m_S
                        if( fabs(sum)< 1e-10 ) {
                            continue;
                        }

                                                {
                            if( bcentral && mecB_check ) {
                                integrand_c->add( nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k, val*(mecB*sum*ifactor));
                            }
                            if( tensor && metB_check ) {
                                integrand_t->add( nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k, val*(metB*sum*ifactor));
                            }
                            if( spinisospin && mesB_check ) {
                                integrand_s->add( nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k, val*(mesB*sum*ifactor));
                            }
                        }

                    }//k
                }//lpB
            }//la
        }//lb
    }//q

    return 0;
}

double density_iso_ob3::get_me_corr_left( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& links)
{
    threej::Table& t3 = threej::local(); // per-thread 3j table, fetched once (hot loops below)
    struct dens_ob_params* dop = (struct dens_ob_params*) params;
    int nAs= dop->nA;
    int lAs= dop->lA;
    int nBs= dop->nB;
    int lBs= dop->lB;
    int factor_right= 1;
    // If diagonal is left = right,
    // so it is not necesarry to calculate right

    if( nAs == nBs && lAs == lBs )
        factor_right*=2;

    density_iso_ob_integrand3* integrand_c = dop->ic;
    density_iso_ob_integrand3* integrand_t = dop->it;
    density_iso_ob_integrand3* integrand_s = dop->is;

    assert( (pcA.getl()+pcA.getS()+pcA.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pcB.getl()+pcB.getS()+pcB.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pcA.getl()+pcA.getL())%2 == (pcB.getl()+pcB.getL())%2 ); // parity conservation
    if( pcA.getS() != pcB.getS() ) return 0; //only correct when the obmd is summed over spin
//      if( pcA.getT() != pcB.getT() ) return 0; // projection isospin operator not diagonal in T!!!
    int nA= pcA.getn();
    int nB= pcB.getn();
    int lA= pcA.getl();
    int lB= pcB.getl();
    if( nAs > -1 && nA != nAs ) return 0;
    if( nBs > -1 && nB != nBs ) return 0;
    if( lAs > -1 && lA != lAs ) return 0;
    if( lBs > -1 && lB != lBs ) return 0;
    int NA= pcA.getN();
    int NB= pcB.getN();
    int LA= pcA.getL();
    int LB= pcB.getL();
    int MLA= pcA.getML();
    int MLB= pcB.getML();
    int jA= pcA.getj();
    int jB= pcB.getj();
    const double sqrt_jAjB= sqrt(2*jA+1)*sqrt(2*jB+1); // does not depend on the loop variables
    int mjA= pcA.getmj();
    int mjB= pcB.getmj();
    int S= pcA.getS();
    int TA= pcA.getT();
    double preifactor=1.;

    IsoMatrixElement val(links.get_pplink(),links.get_nnlink(),0.5*links.get_nplink(), 0.5*links.get_nplink()*(((pcA.getT() == pcB.getT())?1.:-1.)));


    std::vector<double> w_q; // 3j factors that depend on (q, lb, la, mq) only, see below

    for( int q= 0; q <= qmax; q++ ) {

        for( int lb = fabs( LA-q); lb <= LA+q; lb++ ) { //lb: k' in the master formula (eq:ob_master in the manual), restriction from 3j-symbol
            for( int la= fabs( LB-q); la <= LB+q; la++ ) { //la: k in the master formula (eq:ob_master in the manual), restriction from 3j-symbol
                //factor originating from the O(1)+O(2) + i factor (eq:ob_master in the manual)
                //see also the manual, section "One body operators acting on coupled states"
                double ifactor= preifactor*get_me12_factor(LA-LB+lb-la);
                if (ifactor==0.)
                    continue;
                // 3j symbols that do not depend on lpA, lpB, k, MS: w_q[mq+q] (also the m = 0 ones, whose parity usually kills the term)
                const double w0= t3.get( 2*LA, 2*lb, 2*q, 0, 0, 0) * t3.get( 2*LB, 2*la, 2*q, 0, 0, 0 );
                if( w0 == 0. )
                    continue;
                w_q.assign( 2*q+1, 0. );
                for( int mq= -q; mq<= q; mq++ ) {
                    w_q[mq+q]= w0 * t3.get( 2*LA, 2*lb , 2*q, -2*MLA,-2*(-mq-MLA) ,-2*mq)
                               * t3.get( 2*LB, 2*la, 2*q, 2*MLB, 2*(-mq-MLB), 2*mq );
                }
                // SUM DUE TO CORRELATION OPERATORS lpA and lpB
                // NOTE THAT THE INTEGRATION IS IN NO WAY DIRECTLY AFFECTED BY CORRELATION OPERATOR
                // BUT THE ALLOWED k RANGE CAN CHANGE
                // lpA, lpB: l_p, l_q' in the master formula
                for( int lpA= jA-1; lpA <= jA+1; lpA++ ) {
                    if( lpA < 0 ) continue;
                    int lpB= lB; //lpB=lB due to no correlation functions acting on the ket! [first summations on line 1 in master formula]

                    double mecA, metA, mesA;
                    int mecA_check=get_central_me( lpA, lA, mecA );
                    int metA_check=get_tensor_me( lpA, lA, S, jA, TA, metA );
                    int mesA_check=get_spinisospin_me( lpA, lA, S, TA, mesA );

                    //k: l1 in the master formula
                    int kmin= max( abs(lpB-lb), abs(lpA-la) ); // (lpB lb k; 0 0 0) and (lpA la k; 0 0 0): k has the parity of lpB+lb and of lpA+la
                    if( (kmin+lpB+lb) & 1 ) kmin++;
                    const int kmax= (((lpB+lb)^(lpA+la)) & 1) ? -1 : min( lpB+lb, lpA+la );
                    for( int k= kmin; k <= kmax; k+= 2 ) {

                        double sum= 0;
                        for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                            int mlpA= mjA-MS;
                            int mlpB= mjB-MS;
                            //This restriction follows from the 4 3j-symbols with non-zero lower indices (master formula, eq:ob_master in the manual) 
                            if( MLA+ mlpA != MLB+ mlpB ) continue;
                            //third line master formula (eq:ob_master in the manual)
                            double cg= (((mjA+mjB+lpA+lpB) & 1) ? -1. : 1.)* sqrt_jAjB
                                       * t3.get( 2*lpA, 2*S, 2*jA, 2*mlpA, 2*MS, -2*mjA)
                                       * t3.get( 2*lpB, 2*S, 2*jB, 2*mlpB, 2*MS, -2*mjB);
                            if( cg == 0 ) continue;
                            double threej1= t3.get( 2*lpB, 2*lb , 2*k,0, 0, 0 )
                                            * t3.get( 2*lpA, 2*la, 2*k,0, 0, 0 );
                            if ( threej1 == 0 ) {
                                continue;
                            }
                            const double sqrts= sqrt( (2*LA+1)* (2*LB+1) * (2*lpA+1)* (2*lpB+1) )* (2*lb+1)* (2*la+1)* (2*q+1)*( 2*k+1); // independent of mq

                            // restrict m_q so that all projections obey |m| <= j: mlb=-mq-MLA, mla=-mq-MLB, mk=mq+MLA-mlpB
                        const int mqlo= max( max( -q, -lb-MLA ), max( -la-MLB, -k-MLA+mlpB ) );
                        const int mqhi= min( min( q, lb-MLA ), min( la-MLB, k-MLA+mlpB ) );
                        // the two m-dependent 3j symbols as rows (contiguous in m_q): (lpB lb k; mlpB mlb mk) at lb+mlb, (lpA la k; -mlpA -mla -mk) at la-mla
                        const double* rowB= t3.row( 2*lpB, 2*lb, 2*k, 2*mlpB );
                        const double* rowA= t3.row( 2*lpA, 2*la, 2*k, -2*mlpA );
                        for( int mq= mqlo; mq<= mqhi; mq++ ) {
                            int mlb= -mq-MLA;
                            int mla= -mq-MLB;
                            int mk= -mlb-mlpB;
                            double threej2=   w_q[mq+q] //remaining 3j-symbols line 5&6 master formula
                                                * ( rowB ? rowB[lb+mlb] : t3.get( 2*lpB, 2*lb , 2*k, 2*mlpB, 2*mlb , 2*mk ) )
                                                * ( rowA ? rowA[la-mla] : t3.get( 2*lpA, 2*la, 2*k,-2*mlpA,-2*mla,-2*mk ) );
                                if ( threej2 == 0 ) {
                                    continue;
                                }
                                sum+= threej2* threej1*cg* sqrts;
                            } //mq
                        } //mS
                        if( fabs(sum)< 1e-10 ) {
                            continue;
                        }

                                                {
                            if( bcentral && mecA_check ) {
                                integrand_c->add( nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, val*(mecA*sum*ifactor*factor_right) );
                            }
                            if( tensor && metA_check ) {
                                integrand_t->add( nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, val*(metA*sum*ifactor*factor_right) );
                            }
                            if( spinisospin && mesA_check ) {
                                integrand_s->add( nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, val*(mesA*sum*ifactor*factor_right) );
                            }
                        }

                    }//k
                }//lpA

            }//la
        }//lb
    }//q

    return 0;
}

double density_iso_ob3::get_me_corr_both( const IsoPaircoef& pcA, const IsoPaircoef& pcB, void* params, const Isolinkstrength& links )
{
    threej::Table& t3 = threej::local(); // per-thread 3j table, fetched once (hot loops below)
    struct dens_ob_params* dop = (struct dens_ob_params*) params;
    int nAs= dop->nA;
    int lAs= dop->lA;
    int nBs= dop->nB;
    int lBs= dop->lB;

    density_iso_ob_integrand3* integrand_cc = dop->icc;
    density_iso_ob_integrand3* integrand_tt = dop->itt;
    density_iso_ob_integrand3* integrand_ss = dop->iss;
    density_iso_ob_integrand3* integrand_ct = dop->ict;
    density_iso_ob_integrand3* integrand_cs = dop->ics;
    density_iso_ob_integrand3* integrand_st = dop->ist;

    assert( (pcA.getl()+pcA.getS()+pcA.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pcB.getl()+pcB.getS()+pcB.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pcA.getl()+pcA.getL())%2 == (pcB.getl()+pcB.getL())%2 ); // parity conservation
    if( pcA.getS() != pcB.getS() ) return 0; //only correct when the obmd is summed over spin
//      if( pcA.getT() != pcB.getT() ) return 0;// projection isospin operator not diagonal in T!!!    if( pcA.getMT() != pcB.getMT() ) return 0;
    int nA= pcA.getn();
    int nB= pcB.getn();
    int lA= pcA.getl();
    int lB= pcB.getl();

    if( nAs > -1 && nA != nAs ) return 0;
    if( nBs > -1 && nB != nBs ) return 0;
    if( lAs > -1 && lA != lAs ) return 0;
    if( lBs > -1 && lB != lBs ) return 0;
    int TA= pcA.getT();
    int TB= pcB.getT();
    double preifactor=1.;


    IsoMatrixElement val(links.get_pplink(),links.get_nnlink(),0.5*links.get_nplink(), 0.5*links.get_nplink()*(((pcA.getT() == pcB.getT())?1.:-1.)));


    int NA= pcA.getN();
    int NB= pcB.getN();
    int LA= pcA.getL();
    int LB= pcB.getL();
    int MLA= pcA.getML();
    int MLB= pcB.getML();
    int jA= pcA.getj();
    int jB= pcB.getj();
    const double sqrt_jAjB= sqrt(2*jA+1)*sqrt(2*jB+1); // does not depend on the loop variables
    int mjA= pcA.getmj();
    int mjB= pcB.getmj();
    int S= pcA.getS();


    // w_q[mq+q] = 3j(LA lb q; 0 0 0) 3j(LB la q; 0 0 0) 3j(LA lb q; -MLA -mlb -mq) 3j(LB la q; MLB mla mq): the part of the m_q sum that does not depend on lpA, lpB, k, MS
    std::vector<double> w_q;

    for( int q= 0; q <= qmax; q++ ) {

        for( int lb = fabs( LA-q); lb <= LA+q; lb++ ) { //lb: k' in the master formula (eq:ob_master in the manual), restriction from 3j-symbol
            for( int la= fabs( LB-q); la <= LB+q; la++ ) { //la: k in the master formula (eq:ob_master in the manual), restriction from 3j-symbol
            //factor originating from the O(1)+O(2) + i factor (eq:ob_master in the manual)
            //see also the manual, section "One body operators acting on coupled states"
            double ifactor= preifactor*get_me12_factor(LA-LB+lb-la);
                if (ifactor==0.)
                    continue;
                // the 3j symbols in w_q do not depend on lpA, lpB, k, MS: test them (parity!) before the inner loops
                const double w0= t3.get( 2*LA, 2*lb, 2*q, 0, 0, 0) * t3.get( 2*LB, 2*la, 2*q, 0, 0, 0 );
                if( w0 == 0. )
                    continue;
                w_q.assign( 2*q+1, 0. );
                for( int mq= -q; mq<= q; mq++ ) {
                    w_q[mq+q]= w0 * t3.get( 2*LA, 2*lb , 2*q,-2*MLA,-2*(-mq-MLA) ,-2*mq)
                               * t3.get( 2*LB, 2*la, 2*q, 2*MLB, 2*(-mq-MLB), 2*mq );
                }
                // SUM DUE TO CORRELATION OPERATORS lpA and lpB
                // NOTE THAT THE INTEGRATION IS IN NO WAY DIRECTILY AFFECTED BY CORRELATION OPERATOR
                // BUT THE ALLOWED k RANGE CAN CHANGE
                // lpA, lpB: l_p, l_q' in the master formula
                //loop ranges because tensor can change the l value (but within 1 of the j value)
                for( int lpA= jA-1; lpA <= jA+1; lpA++ ) {
                    if( lpA < 0 ) continue;
                    for( int lpB= jB-1; lpB <= jB+1; lpB++ ) {
                        if( lpB < 0 ) continue;
                        if( ((lpB+lb)^(lpA+la)) & 1 ) continue; // (lpB lb k; 0 0 0) and (lpA la k; 0 0 0) need lpB+lb+k and lpA+la+k even

                        double mecA, mecB, metA, metB, mesA, mesB;
                        int mecA_check=get_central_me( lpA, lA, mecA );
                        int mecB_check=get_central_me( lpB, lB, mecB );
                        int metA_check=get_tensor_me( lpA, lA, S, jA, TA, metA );
                        int metB_check=get_tensor_me( lpB, lB, S, jB, TB, metB );
                        int mesA_check=get_spinisospin_me( lpA, lA, S, TA, mesA );
                        int mesB_check=get_spinisospin_me( lpB, lB, S, TB, mesB );

                        //k: l1 in the master formula
                        int kmin= max( abs(lpB-lb), abs(lpA-la) );
                        if( (kmin+lpB+lb) & 1 ) kmin++; // k must have the parity of lpB+lb
                        for( int k= kmin; k <= min( lpB+lb, lpA+la ); k+= 2 ) {

                            double sum= 0;
                            for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                                int mlpA= mjA-MS;
                                int mlpB= mjB-MS;
                                //This restriction follows from the 4 3j-symbols with non-zero lower indices (master formula, eq:ob_master in the manual) 
                                if( MLA+ mlpA != MLB+ mlpB ) continue;
                                //third line master formula (eq:ob_master in the manual)
                                double cg= (((mjA+mjB+lpA+lpB) & 1) ? -1. : 1.)* sqrt_jAjB
                                           * t3.get( 2*lpA, 2*S, 2*jA, 2*mlpA, 2*MS, -2*mjA)
                                           * t3.get( 2*lpB, 2*S, 2*jB, 2*mlpB, 2*MS, -2*mjB);
                                if( cg == 0 ) continue;
                                double threej1= t3.get( 2*lpB, 2*lb, 2*k,0, 0, 0 ) //part of line 5&6 master formula, the (LA lb q) and (LB la q) factors are in w_q
                                                * t3.get( 2*lpA, 2*la, 2*k,0, 0, 0 );
                                if ( threej1 == 0 ) {
                                    continue;
                                }
                                const double sqrts= sqrt( (2*LA+1)* (2*LB+1) * (2*lpA+1)* (2*lpB+1) )* (2*lb+1)* (2*la+1)* (2*q+1)*( 2*k+1); // independent of mq

                                // restrict m_q so that all projections obey |m| <= j: mlb=-mq-MLA, mla=-mq-MLB, mk=mq+MLA-mlpB
                                const int mqlo= max( max( -q, -lb-MLA ), max( -la-MLB, -k-MLA+mlpB ) );
                                const int mqhi= min( min( q, lb-MLA ), min( la-MLB, k-MLA+mlpB ) );
                                // the two m-dependent 3j symbols as rows (contiguous in m_q): (lpB lb k; mlpB mlb mk) at lb+mlb, (lpA la k; -mlpA -mla -mk) at la-mla
                                const double* rowB= t3.row( 2*lpB, 2*lb, 2*k, 2*mlpB );
                                const double* rowA= t3.row( 2*lpA, 2*la, 2*k, -2*mlpA );
                                for( int mq= mqlo; mq<= mqhi; mq++ ) {
                                    int mlb= -mq-MLA;
                                    int mla= -mq-MLB;
                                    int mk= -mlb-mlpB;
                                    double threej2=   w_q[mq+q] //remaining 3j-symbols line 5&6 master formula
                                                    * ( rowB ? rowB[lb+mlb] : t3.get( 2*lpB, 2*lb , 2*k, 2*mlpB, 2*mlb , 2*mk ) )
                                                    * ( rowA ? rowA[la-mla] : t3.get( 2*lpA, 2*la, 2*k,-2*mlpA,-2*mla,-2*mk ) );
                                    if ( threej2 == 0 ) {
                                        continue;
                                    }
                                    sum+= threej2* threej1*cg* sqrts;
                                }
                            }
                            if( fabs(sum)< 1e-10 ) {
                                continue;
                            }

                                                        {
                                if( bcentral && mecA_check && mecB_check) {
                                    integrand_cc->add( nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k,  val*(mecA*mecB*sum*ifactor) );
                                }
                                if( tensor && metA_check && metB_check) {
                                    integrand_tt->add( nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, val*(metA*metB*sum*ifactor) );
                                }
                                if( spinisospin && mesA_check && mesB_check) {
                                    integrand_ss->add( nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, val*(mesA*mesB*sum*ifactor) );
                                }
                                if( tensor && bcentral) {
                                    if( mecA_check && metB_check )
                                        integrand_ct->add( nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, val*(mecA*metB*sum*ifactor) );
                                    if( metA_check && mecB_check )
                                        integrand_ct->add( nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k , val*(metA*mecB*sum*ifactor) );
                                }
                                if( spinisospin && bcentral ) {
                                    if( mecA_check && mesB_check )
                                        integrand_cs->add( nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, val*(mecA*mesB*sum*ifactor) );
                                    if( mesA_check && mecB_check )
                                        integrand_cs->add( nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k ,val*(mesA*mecB*sum*ifactor) );
                                }
                                if( tensor && spinisospin) {
                                    if( mesA_check && metB_check )
                                        integrand_st->add( nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, val*(mesA*metB*sum*ifactor) );
                                    if( metA_check && mesB_check )
                                        integrand_st->add( nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k ,val*(metA*mesB*sum*ifactor) );
                                }
                            }
                        }//k
                    }//lpB
                }//lpA
            }//la
        }//lb
    }//q
    return 0;
}
