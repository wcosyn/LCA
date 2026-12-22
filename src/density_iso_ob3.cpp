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
        *(files[i]) << "# nBlB = " << nA << lA << endl;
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
            // this was taken care of in operator_virtual_ob::sum_me_coefs but that result isn't used here!!
            //rest of the factors is the 4\sqrt{2}/\pi in the master formula (Eq. 56 LCA manual) 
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
    typedef lca::ProjectedLinks::State State;
    const lca::ProjectedLinks& projected = nucleus->projected_links();
    const std::vector<State>& states = projected.states();
    const std::vector<lca::ProjectedLinks::Link>& links = projected.links();
    lca::logger::debug() << "[Density_ob3] : " << states.size() << " states without projections, " << links.size() << " linked pairs" << endl;

    // orbital angular momenta that a state has after no (first entry) or the tensor (all entries) correlation operator, with the tensor matrix element
    struct Orbital {
        int k;
        double met;
    };
    std::vector< std::vector<Orbital> > orbitals( states.size() );
    std::vector<double> mes( states.size(), 0. ); // spin-isospin matrix element, diagonal in l
    for( size_t i= 0; i < states.size(); i++ ) {
        const State& st = states[i];
        assert( (st.l+st.S+st.T) % 2 == 1 ); // antisymmetry requirement
        double met;
        get_tensor_me( st.l, st.l, st.S, st.j, st.T, met ); // 0 if it vanishes
        orbitals[i].push_back( { st.l, met } );
        for( int k= max( 0, st.j-1 ); tensor && k <= st.j+1; k++ ) {
            if( k != st.l && get_tensor_me( k, st.l, st.S, st.j, st.T, met ) ) {
                orbitals[i].push_back( { k, met } );
            }
        }
        get_spinisospin_me( st.l, st.l, st.S, st.T, mes[i] );
    }

    // the pairs of states selected by nA, lA, nB, lB (-1: all), in both orders
    const auto selected = [&]( const State& a, const State& b ) {
        return (dop.nA < 0 || a.n == dop.nA) && (dop.lA < 0 || a.l == dop.lA) && (dop.nB < 0 || b.n == dop.nB) && (dop.lB < 0 || b.l == dop.lB);
    };
    std::vector<const lca::ProjectedLinks::Link*> todo;
    typedef std::array<int,4> OrbitalKey; // kA, LA, kB, LB
    std::map< OrbitalKey, std::unique_ptr<lca::OrbitalTable> > tables;
    for( const lca::ProjectedLinks::Link& link : links ) {
        const State& a = states[link.a];
        const State& b = states[link.b];
        double largest= 0.;
        for( const IsoMatrixElement& s : link.s ) {
            largest= max( largest, max( max( fabs( s.pp_res ), fabs( s.nn_res ) ), max( fabs( s.np_p_res ), fabs( s.np_n_res ) ) ) );
        }
        if( largest < 1e-13 || !( selected( a, b ) || selected( b, a ) ) ) {
            continue; // (the strengths of many links cancel in the sum over the projections, e.g. for a != b in closed shells)
        }
        todo.push_back( &link );
        for( const Orbital& oa : orbitals[link.a] ) {
            for( const Orbital& ob : orbitals[link.b] ) {
                tables[ {{ oa.k, a.L, ob.k, b.L }} ];
            }
        }
    }
    std::vector< std::pair<const OrbitalKey, std::unique_ptr<lca::OrbitalTable>>* > table_list;
    for( auto& entry : tables ) {
        table_list.push_back( &entry );
    }
    lca::logger::debug() << "[Density_ob3] : " << table_list.size() << " orbital tables, " << todo.size() << " pairs with a projected strength" << endl;
    #pragma omp parallel for schedule( dynamic, 1 )
    for( size_t i= 0; i < table_list.size(); i++ ) {
        const OrbitalKey& key = table_list[i]->first;
        table_list[i]->second.reset( new lca::OrbitalTable( key[0], key[1], key[2], key[3], qmax ) );
    }

    #pragma omp parallel
    {
        // W(l, la, k) of a pair of states: without tensor operator, tensor operator on a, on b and on both
        enum { PLAIN, TENSOR_A, TENSOR_B, TENSOR_AB, PARTS };
        std::vector<IsoMatrixElement> w[PARTS];
        #pragma omp for schedule( dynamic, 4 )
        for( size_t ip= 0; ip < todo.size(); ip++ ) {
            const lca::ProjectedLinks::Link& link = *todo[ip];
            const State& a = states[link.a];
            const State& b = states[link.b];
            const int nl = a.L+qmax+1, nla = b.L+qmax+1;
            const int nk = min( b.l+2+nl-1, a.l+2+nla-1 )/2+1; // index k/2: k has the parity of lB+l (the tensor operator keeps the parity of lB)
            for( int part= 0; part < PARTS; part++ ) {
                w[part].assign( nl*nla*nk, IsoMatrixElement() );
            }
            for( const Orbital& oa : orbitals[link.a] ) {
                for( const Orbital& ob : orbitals[link.b] ) {
                    const lca::OrbitalTable& table = *tables.find( {{ oa.k, a.L, ob.k, b.L }} )->second;
                    const bool plain_a = oa.k == a.l, plain_b = ob.k == b.l;
                    const double factor[PARTS] = { plain_a && plain_b? 1. : 0., plain_b? oa.met : 0., plain_a? ob.met : 0., oa.met*ob.met };
                    for( int Lambda= table.lambda_min(); Lambda <= table.lambda_max(); Lambda++ ) {
                        IsoMatrixElement strength; // sum over J
                        for( size_t i= 0; i < link.s.size(); i++ ) {
                            const int J = link.Jmin+(int)i;
                            const double c = lca::recoupling( oa.k, a.S, a.j, a.L, Lambda, J )*lca::recoupling( ob.k, b.S, b.j, b.L, Lambda, J );
                            strength+= link.s[i]*c;
                        }
                        if( strength.is_zero() ) {
                            continue;
                        }
                        const double* g = table.values( Lambda );
                        for( int part= 0; part < PARTS; part++ ) {
                            if( factor[part] == 0. || (part != PLAIN && !tensor) ) {
                                continue;
                            }
                            const double v[4] = { factor[part]*strength.pp_res, factor[part]*strength.nn_res, factor[part]*strength.np_p_res, factor[part]*strength.np_n_res };
                            for( const lca::OrbitalTable::Block& block : table.blocks() ) {
                                IsoMatrixElement* target = &w[part][ (block.l*nla+block.la)*nk + block.kmin/2 ];
                                const double* source = g+block.offset;
                                for( int i= 0; i < block.nk; i++ ) {
                                    target[i].pp_res+= v[0]*source[i];
                                    target[i].nn_res+= v[1]*source[i];
                                    target[i].np_p_res+= v[2]*source[i];
                                    target[i].np_n_res+= v[3]*source[i];
                                }
                            }
                        }
                    }
                }
            }

            const double ab = selected( a, b )? 1. : 0., ba = selected( b, a )? 1. : 0.;
            const double mesA = mes[link.a], mesB = mes[link.b];
            const auto negligible = []( const IsoMatrixElement& x ) { // rounding noise of terms that cancel
                return max( max( fabs( x.pp_res ), fabs( x.nn_res ) ), max( fabs( x.np_p_res ), fabs( x.np_n_res ) ) ) < 1e-12;
            };
            for( int l= 0; l < nl; l++ ) {
                for( int la= 0; la < nla; la++ ) {
                    for( int i= 0; i < nk; i++ ) {
                        const int k = 2*i+((b.l+l) & 1);
                        const size_t position = (l*nla+la)*nk+i;
                        // The operator is symmetric: W(b,a; la,l,k) = W(a,b; l,la,k), with the operators on a and b interchanged. In the terms with
                        // two different sets (also: correlated and none) the first state of add() belongs to the first one; they come from both orders.
                        const auto store = [&]( density_iso_ob_integrand3* table, const IsoMatrixElement& on_ab, double weight_ab, const IsoMatrixElement& on_ba, double weight_ba ) {
                            if( weight_ab != 0. && !negligible( on_ab ) ) {
                                table->add( a.n, a.l, a.N, a.L, b.n, b.l, b.N, b.L, l, la, k, on_ab*weight_ab );
                            }
                            if( link.a != link.b && weight_ba != 0. && !negligible( on_ba ) ) {
                                table->add( b.n, b.l, b.N, b.L, a.n, a.l, a.N, a.L, la, l, k, on_ba*weight_ba );
                            }
                        };
                        const IsoMatrixElement& plain = w[PLAIN][position];
                        store( dop.i0, plain, ab, plain, ba );
                        if( bcentral ) {
                            store( dop.ic, plain, ab+ba, plain, ab+ba );
                            store( dop.icc, plain, ab, plain, ba );
                        }
                        if( spinisospin ) {
                            store( dop.is, plain, (ab+ba)*mesA, plain, (ab+ba)*mesB );
                            store( dop.iss, plain, ab*mesA*mesB, plain, ba*mesA*mesB );
                        }
                        if( bcentral && spinisospin ) {
                            store( dop.ics, plain, (ab+ba)*mesB, plain, (ab+ba)*mesA );
                        }
                        if( tensor ) {
                            const IsoMatrixElement& onA = w[TENSOR_A][position];
                            const IsoMatrixElement& onB = w[TENSOR_B][position];
                            store( dop.it, onA, ab+ba, onB, ab+ba );
                            store( dop.itt, w[TENSOR_AB][position], ab, w[TENSOR_AB][position], ba );
                            if( bcentral ) {
                                store( dop.ict, onB, ab+ba, onA, ab+ba );
                            }
                            if( spinisospin ) {
                                store( dop.ist, onB, (ab+ba)*mesA, onA, (ab+ba)*mesB );
                            }
                        }
                    }
                }
            }
        }
    }
}


double density_iso_ob3::get_me( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& links)
{
    threej::Table& t3 = threej::local(); // per-thread 3j table, fetched once (hot loops below)
    struct dens_ob_params* dop = (struct dens_ob_params*) params;
    int nAs= dop->nA;
    int lAs= dop->lA;
    int nBs= dop->nB;
    int lBs= dop->lB;
    density_iso_ob_integrand3* integrand = dop->i0;

    assert( (pc1.getl()+pc1.getS()+pc1.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pc2.getl()+pc2.getS()+pc2.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pc1.getl()+pc1.getL())%2 == (pc2.getl()+pc2.getL())%2 ); // parity conservation

    // ob-momentum operator nor correlation operators change total spin
    // only applicable when obmd is summed over spin particle
    if( pc1.getS() != pc2.getS() ) return 0; 
    int nA= pc1.getn();
    int nB= pc2.getn();
    int lA= pc1.getl();
    int lB= pc2.getl();
    if( nAs > -1 && nA != nAs ) return 0;
    if( nBs > -1 && nB != nBs ) return 0;
    if( lAs > -1 && lA != lAs ) return 0;
    if( lBs > -1 && lB != lBs ) return 0;
    double preifactor=1.;


    int NA= pc1.getN();
    int NB= pc2.getN();
    int LA= pc1.getL();
    int LB= pc2.getL();
    int MLA= pc1.getML();
    int MLB= pc2.getML();
    int jA= pc1.getj();
    int jB= pc2.getj();
    const double sqrt_jAjB= sqrt(2*jA+1)*sqrt(2*jB+1); // does not depend on the loop variables
    int mjA= pc1.getmj();
    int mjB= pc2.getmj();
    int S= pc1.getS();

    IsoMatrixElement val(links.get_pplink(),links.get_nnlink(),0.5*links.get_nplink(), 0.5*links.get_nplink()*(((pc1.getT() == pc2.getT())?1.:-1.)));
    /*
     * In general, projected mf needs a higher qmax than correlated part,
     * So or we calculate them both separate for different qmax,
     * of calculate at once with different qmax
     */

    /* this function is called for paircoefficients that originate from
     * the same pair |\alpha_1,\alpha_2 >.
     * This means that there will exist certain relations between pc1 and pc2
     * for example,. they have the same parity
     * (l_{\alpha_1} + l_{\alpha_2})%2 = (l + L)%2 = (l' + L')%2 => l-l'+L-L' is even
     * if S==S' and T==T' => l-l' is even => L-L' is even
     */
    std::vector<double> w_q; // 3j factors that depend on (q, l, la, mq) only, see below

    for( int q= 0; q <= qmax; q++ ) {
        for( int l = fabs( LA-q); l <= LA+q; l++ ) { //l->k' in master formula (Eq. 56 LCA manual), restriction from 3j-symbol
            for( int la= fabs( LB-q); la <= LB+q; la++ ) { //la->k in master formula (Eq. 56 LCA manual), restriction from 3j-symbol
                //factor originating from the O(1)+O(2) + i factor (Eq. 56 LCA manual)
                //see also Sec. 9 "One body operators acting on coupled states" in LCA manual                        
                double ifactor= preifactor*get_me12_factor(LA-LB+l-la);
                if (ifactor==0.)
                    continue;
                // 3j symbols that do not depend on kA, kB, k, MS: w_q[mq+q] (also the m = 0 ones, whose parity usually kills the term)
                const double w0= t3.get( 2*LA, 2*l, 2*q, 0, 0, 0) * t3.get( 2*LB, 2*la, 2*q, 0, 0, 0 );
                if( w0 == 0. )
                    continue;
                w_q.assign( 2*q+1, 0. );
                for( int mq= -q; mq<= q; mq++ ) {
                    w_q[mq+q]= w0 * t3.get( 2*LA, 2*l , 2*q, 2*MLA, 2*(-mq-MLA) , 2*mq)
                               * t3.get( 2*LB, 2*la, 2*q, 2*MLB, 2*(-mq-MLB), 2*mq );
                }
                // SUM DUE TO CORRELATION OPERATORS kA and kB
                // NOTE THAT THE INTEGRATION IS IN NO WAY DIRECTLY AFFECTED BY CORRELATION OPERATOR
                // BUT THE ALLOWED k RANGE CAN CHANGE
                int kA= lA;// kA->lp, kB->l'q  in master formula
                int kB= lB;//lp=l, l'q=l' due to no correlation functions! [first summations on line 1 in master formula]

                //k->l1 in master formula
                int kmin= max( abs(kB-l), abs(kA-la) ); // (kB l k; 0 0 0) and (kA la k; 0 0 0): k has the parity of kB+l and of kA+la
                    if( (kmin+kB+l) & 1 ) kmin++;
                    const int kmax= (((kB+l)^(kA+la)) & 1) ? -1 : min( kB+l, kA+la );
                    for( int k= kmin; k <= kmax; k+= 2 ) {

                    double sum= 0;
                    for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                        int mkA= mjA-MS;
                        int mkB= mjB-MS;
                        //This restriction follows from the 4 3j-symbols with non-zero lower indices (master formula LCA manual Eq. (56)) 
                        if( MLA+ mkA != MLB+ mkB ) continue;
                        //third line master formule (LCA manual Eq. (56))
                        double cg= (((mjA+mjB+kA+kB) & 1) ? -1. : 1.)* sqrt_jAjB
                                   * t3.get( 2*kA, 2*S, 2*jA, 2*mkA, 2*MS, -2*mjA)
                                   * t3.get( 2*kB, 2*S, 2*jB, 2*mkB, 2*MS, -2*mjB);
                        if( cg == 0 ) continue;
                        double threej1= t3.get( 2*kB, 2*l, 2*k,0, 0, 0 )
                                        * t3.get( 2*kA, 2*la, 2*k,0, 0, 0 );
                        if ( threej1 == 0 ) {
                            continue;
                        }
                        const double sqrts= sqrt( (2*LA+1)* (2*LB+1) * (2*kA+1)* (2*kB+1) )* (2*l+1)* (2*la+1)* (2*q+1)*( 2*k+1); // independent of mq

                        // restrict m_q so that all projections obey |m| <= j: ml=-mq-MLA, mla=-mq-MLB, mk=mq+MLA-mkB
                        const int mqlo= max( max( -q, -l-MLA ), max( -la-MLB, -k-MLA+mkB ) );
                        const int mqhi= min( min( q, l-MLA ), min( la-MLB, k-MLA+mkB ) );
                        // the two m-dependent 3j symbols as rows (contiguous in m_q): (kB l k; mkB ml mk) at l+ml, (kA la k; -mkA -mla -mk) at la-mla
                        const double* rowB= t3.row( 2*kB, 2*l, 2*k, 2*mkB );
                        const double* rowA= t3.row( 2*kA, 2*la, 2*k, -2*mkA );
                        for( int mq= mqlo; mq<= mqhi; mq++ ) {
                            int ml= -mq-MLA;
                            int mla= -mq-MLB;
                            int mk= -ml-mkB;
                            double threej2=   w_q[mq+q] //remaining 3j-symbols line 5&6 master formula
                                            * ( rowB ? rowB[l+ml] : t3.get( 2*kB, 2*l , 2*k, 2*mkB, 2*ml , 2*mk ) )
                                            * ( rowA ? rowA[la-mla] : t3.get( 2*kA, 2*la, 2*k,-2*mkA,-2*mla,-2*mk ) );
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
                        integrand->add( nA, lA, NA, LA, nB, lB, NB, LB, l, la, k, val*(sum*ifactor) );
                    }
                } //k
            } //la
        } //l
    }//q
    return 0;
}

double density_iso_ob3::get_me_corr_right( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& links)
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

    assert( (pc1.getl()+pc1.getS()+pc1.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pc2.getl()+pc2.getS()+pc2.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pc1.getl()+pc1.getL())%2 == (pc2.getl()+pc2.getL())%2 ); // parity conservation
    if( pc1.getS() != pc2.getS() ) return 0; //only correct when the obmd is summed over spin
    int nA= pc1.getn();
    int nB= pc2.getn();
    int lA= pc1.getl();
    int lB= pc2.getl();
    if( nAs > -1 && nA != nAs ) return 0;
    if( nBs > -1 && nB != nBs ) return 0;
    if( lAs > -1 && lA != lAs ) return 0;
    if( lBs > -1 && lB != lBs ) return 0;
    int NA= pc1.getN();
    int NB= pc2.getN();
    int LA= pc1.getL();
    int LB= pc2.getL();
    int MLA= pc1.getML();
    int MLB= pc2.getML();
    int jA= pc1.getj();
    int jB= pc2.getj();
    const double sqrt_jAjB= sqrt(2*jA+1)*sqrt(2*jB+1); // does not depend on the loop variables
    int mjA= pc1.getmj();
    int mjB= pc2.getmj();
    int S= pc1.getS();
    double preifactor=1.;
    int TB= pc2.getT();

    IsoMatrixElement val(links.get_pplink(),links.get_nnlink(),0.5*links.get_nplink(), 0.5*links.get_nplink()*(((pc1.getT() == pc2.getT())?1.:-1.)));

    std::vector<double> w_q; // 3j factors that depend on (q, l, la, mq) only, see below

    for( int q= 0; q <= qmax; q++ ) {

        for( int l = fabs( LA-q); l <= LA+q; l++ ) { //l->k' in master formula (Eq. 56 LCA manual), restriction from 3j-symbol
            for( int la= fabs( LB-q); la <= LB+q; la++ ) { //la->k in master formula (Eq. 56 LCA manual), restriction from 3j-symbol
                //factor originating from the O(1)+O(2) + i factor (Eq. 56 LCA manual)
                //see also Sec. 9 "One body operators acting on coupled states" in LCA manual
                double ifactor= preifactor*get_me12_factor(LA-LB+l-la);
                if (ifactor==0.)
                    continue;
                // 3j symbols that do not depend on kA, kB, k, MS: w_q[mq+q] (also the m = 0 ones, whose parity usually kills the term)
                const double w0= t3.get( 2*LA, 2*l, 2*q, 0, 0, 0) * t3.get( 2*LB, 2*la, 2*q, 0, 0, 0 );
                if( w0 == 0. )
                    continue;
                w_q.assign( 2*q+1, 0. );
                for( int mq= -q; mq<= q; mq++ ) {
                    w_q[mq+q]= w0 * t3.get( 2*LA, 2*l , 2*q, -2*MLA,-2*(-mq-MLA) ,-2*mq)
                               * t3.get( 2*LB, 2*la, 2*q, 2*MLB, 2*(-mq-MLB), 2*mq );
                }
                // SUM DUE TO CORRELATION OPERATORS kA and kB
                // NOTE THAT THE INTEGRATION IS IN NO WAY DIRECTLY AFFECTED BY CORRELATION OPERATOR
                // BUT THE ALLOWED k RANGE CAN CHANGE
                // kA->lp, kB->l'q  in master formula
                //lp=l due to no correlation functions acting on the bra! [first summations on line 1 in master formula]
                for( int kB= jB-1; kB <= jB+1; kB++ ) {
                    if( kB < 0 ) continue;
                    int kA= lA;

                    double mec1, met1, mes1;
                    int mec1_check=get_central_me( kB, lB, mec1 );
                    int met1_check=get_tensor_me( kB, lB, S, jB, TB, met1 );
                    int mes1_check=get_spinisospin_me( kB, lB, S, TB, mes1 );

                    //k->l1 in master formula
                    int kmin= max( abs(kB-l), abs(kA-la) ); // (kB l k; 0 0 0) and (kA la k; 0 0 0): k has the parity of kB+l and of kA+la
                    if( (kmin+kB+l) & 1 ) kmin++;
                    const int kmax= (((kB+l)^(kA+la)) & 1) ? -1 : min( kB+l, kA+la );
                    for( int k= kmin; k <= kmax; k+= 2 ) {

                        double sum= 0;
                        for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                            int mkA= mjA-MS;
                            int mkB= mjB-MS;
                            //This restriction follows from the 4 3j-symbols with non-zero lower indices (master formula LCA manual Eq. (56)) 
                            if( MLA+ mkA != MLB+ mkB ) continue;
                            //third line master formule (LCA manual Eq. (56))
                            double cg= (((mjA+mjB+kA+kB) & 1) ? -1. : 1.)* sqrt_jAjB
                                       * t3.get( 2*kA, 2*S, 2*jA, 2*mkA, 2*MS, -2*mjA)
                                       * t3.get( 2*kB, 2*S, 2*jB, 2*mkB, 2*MS, -2*mjB);
                            if( cg == 0 ) continue;
                            double threej1= t3.get( 2*kB, 2*l, 2*k,0, 0, 0 )
                                            * t3.get( 2*kA, 2*la, 2*k,0, 0, 0 );
                            if ( threej1 == 0 ) {
                                continue;
                            }
                            const double sqrts= sqrt( (2*LA+1)* (2*LB+1) * (2*kA+1)* (2*kB+1) )* (2*l+1)* (2*la+1)* (2*q+1)*( 2*k+1); // independent of mq

                            // restrict m_q so that all projections obey |m| <= j: ml=-mq-MLA, mla=-mq-MLB, mk=mq+MLA-mkB
                        const int mqlo= max( max( -q, -l-MLA ), max( -la-MLB, -k-MLA+mkB ) );
                        const int mqhi= min( min( q, l-MLA ), min( la-MLB, k-MLA+mkB ) );
                        // the two m-dependent 3j symbols as rows (contiguous in m_q): (kB l k; mkB ml mk) at l+ml, (kA la k; -mkA -mla -mk) at la-mla
                        const double* rowB= t3.row( 2*kB, 2*l, 2*k, 2*mkB );
                        const double* rowA= t3.row( 2*kA, 2*la, 2*k, -2*mkA );
                        for( int mq= mqlo; mq<= mqhi; mq++ ) {
                            int ml= -mq-MLA;
                            int mla= -mq-MLB;
                            int mk= -ml-mkB;
                            double threej2=   w_q[mq+q] //remaining 3j-symbols line 5&6 master formula
                                                * ( rowB ? rowB[l+ml] : t3.get( 2*kB, 2*l , 2*k, 2*mkB, 2*ml , 2*mk ) )
                                                * ( rowA ? rowA[la-mla] : t3.get( 2*kA, 2*la, 2*k,-2*mkA,-2*mla,-2*mk ) );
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
                            if( bcentral && mec1_check ) {
                                integrand_c->add( nB, lB, NB, LB, nA, lA, NA, LA, la, l, k, val*(mec1*sum*ifactor));
                            }
                            if( tensor && met1_check ) {
                                integrand_t->add( nB, lB, NB, LB, nA, lA, NA, LA, la, l, k, val*(met1*sum*ifactor));
                            }
                            if( spinisospin && mes1_check ) {
                                integrand_s->add( nB, lB, NB, LB, nA, lA, NA, LA, la, l, k, val*(mes1*sum*ifactor));
                            }
                        }

                    }//k
                }//kB
            }//la
        }//l
    }//q

    return 0;
}

double density_iso_ob3::get_me_corr_left( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& links)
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

    assert( (pc1.getl()+pc1.getS()+pc1.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pc2.getl()+pc2.getS()+pc2.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pc1.getl()+pc1.getL())%2 == (pc2.getl()+pc2.getL())%2 ); // parity conservation
    if( pc1.getS() != pc2.getS() ) return 0; //only correct when the obmd is summed over spin
//      if( pc1.getT() != pc2.getT() ) return 0; // projection isospin operator not diagonal in T!!!
    int nA= pc1.getn();
    int nB= pc2.getn();
    int lA= pc1.getl();
    int lB= pc2.getl();
    if( nAs > -1 && nA != nAs ) return 0;
    if( nBs > -1 && nB != nBs ) return 0;
    if( lAs > -1 && lA != lAs ) return 0;
    if( lBs > -1 && lB != lBs ) return 0;
    int NA= pc1.getN();
    int NB= pc2.getN();
    int LA= pc1.getL();
    int LB= pc2.getL();
    int MLA= pc1.getML();
    int MLB= pc2.getML();
    int jA= pc1.getj();
    int jB= pc2.getj();
    const double sqrt_jAjB= sqrt(2*jA+1)*sqrt(2*jB+1); // does not depend on the loop variables
    int mjA= pc1.getmj();
    int mjB= pc2.getmj();
    int S= pc1.getS();
    int TA= pc1.getT();
    double preifactor=1.;

    IsoMatrixElement val(links.get_pplink(),links.get_nnlink(),0.5*links.get_nplink(), 0.5*links.get_nplink()*(((pc1.getT() == pc2.getT())?1.:-1.)));


    std::vector<double> w_q; // 3j factors that depend on (q, l, la, mq) only, see below

    for( int q= 0; q <= qmax; q++ ) {

        for( int l = fabs( LA-q); l <= LA+q; l++ ) { //l->k' in master formula (Eq. 56 LCA manual), restriction from 3j-symbol
            for( int la= fabs( LB-q); la <= LB+q; la++ ) { //la->k in master formula (Eq. 56 LCA manual), restriction from 3j-symbol
                //factor originating from the O(1)+O(2) + i factor (Eq. 56 LCA manual)
                //see also Sec. 9 "One body operators acting on coupled states" in LCA manual
                double ifactor= preifactor*get_me12_factor(LA-LB+l-la);
                if (ifactor==0.)
                    continue;
                // 3j symbols that do not depend on kA, kB, k, MS: w_q[mq+q] (also the m = 0 ones, whose parity usually kills the term)
                const double w0= t3.get( 2*LA, 2*l, 2*q, 0, 0, 0) * t3.get( 2*LB, 2*la, 2*q, 0, 0, 0 );
                if( w0 == 0. )
                    continue;
                w_q.assign( 2*q+1, 0. );
                for( int mq= -q; mq<= q; mq++ ) {
                    w_q[mq+q]= w0 * t3.get( 2*LA, 2*l , 2*q, -2*MLA,-2*(-mq-MLA) ,-2*mq)
                               * t3.get( 2*LB, 2*la, 2*q, 2*MLB, 2*(-mq-MLB), 2*mq );
                }
                // SUM DUE TO CORRELATION OPERATORS kA and kB
                // NOTE THAT THE INTEGRATION IS IN NO WAY DIRECTLY AFFECTED BY CORRELATION OPERATOR
                // BUT THE ALLOWED k RANGE CAN CHANGE
                // kA->lp, kB->l'q  in master formula
                for( int kA= jA-1; kA <= jA+1; kA++ ) {
                    if( kA < 0 ) continue;
                    int kB= lB; //l'q=l' due to no correlation functions acting on the ket! [first summations on line 1 in master formula]

                    double mec1, met1, mes1;
                    int mec1_check=get_central_me( kA, lA, mec1 );
                    int met1_check=get_tensor_me( kA, lA, S, jA, TA, met1 );
                    int mes1_check=get_spinisospin_me( kA, lA, S, TA, mes1 );

                    //k->l1 in master formula
                    int kmin= max( abs(kB-l), abs(kA-la) ); // (kB l k; 0 0 0) and (kA la k; 0 0 0): k has the parity of kB+l and of kA+la
                    if( (kmin+kB+l) & 1 ) kmin++;
                    const int kmax= (((kB+l)^(kA+la)) & 1) ? -1 : min( kB+l, kA+la );
                    for( int k= kmin; k <= kmax; k+= 2 ) {

                        double sum= 0;
                        for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                            int mkA= mjA-MS;
                            int mkB= mjB-MS;
                            //This restriction follows from the 4 3j-symbols with non-zero lower indices (master formula LCA manual Eq. (56)) 
                            if( MLA+ mkA != MLB+ mkB ) continue;
                            //third line master formule (LCA manual Eq. (56))
                            double cg= (((mjA+mjB+kA+kB) & 1) ? -1. : 1.)* sqrt_jAjB
                                       * t3.get( 2*kA, 2*S, 2*jA, 2*mkA, 2*MS, -2*mjA)
                                       * t3.get( 2*kB, 2*S, 2*jB, 2*mkB, 2*MS, -2*mjB);
                            if( cg == 0 ) continue;
                            double threej1= t3.get( 2*kB, 2*l , 2*k,0, 0, 0 )
                                            * t3.get( 2*kA, 2*la, 2*k,0, 0, 0 );
                            if ( threej1 == 0 ) {
                                continue;
                            }
                            const double sqrts= sqrt( (2*LA+1)* (2*LB+1) * (2*kA+1)* (2*kB+1) )* (2*l+1)* (2*la+1)* (2*q+1)*( 2*k+1); // independent of mq

                            // restrict m_q so that all projections obey |m| <= j: ml=-mq-MLA, mla=-mq-MLB, mk=mq+MLA-mkB
                        const int mqlo= max( max( -q, -l-MLA ), max( -la-MLB, -k-MLA+mkB ) );
                        const int mqhi= min( min( q, l-MLA ), min( la-MLB, k-MLA+mkB ) );
                        // the two m-dependent 3j symbols as rows (contiguous in m_q): (kB l k; mkB ml mk) at l+ml, (kA la k; -mkA -mla -mk) at la-mla
                        const double* rowB= t3.row( 2*kB, 2*l, 2*k, 2*mkB );
                        const double* rowA= t3.row( 2*kA, 2*la, 2*k, -2*mkA );
                        for( int mq= mqlo; mq<= mqhi; mq++ ) {
                            int ml= -mq-MLA;
                            int mla= -mq-MLB;
                            int mk= -ml-mkB;
                            double threej2=   w_q[mq+q] //remaining 3j-symbols line 5&6 master formula
                                                * ( rowB ? rowB[l+ml] : t3.get( 2*kB, 2*l , 2*k, 2*mkB, 2*ml , 2*mk ) )
                                                * ( rowA ? rowA[la-mla] : t3.get( 2*kA, 2*la, 2*k,-2*mkA,-2*mla,-2*mk ) );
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
                            if( bcentral && mec1_check ) {
                                integrand_c->add( nA, lA, NA, LA, nB, lB, NB, LB, l, la, k, val*(mec1*sum*ifactor*factor_right) );
                            }
                            if( tensor && met1_check ) {
                                integrand_t->add( nA, lA, NA, LA, nB, lB, NB, LB, l, la, k, val*(met1*sum*ifactor*factor_right) );
                            }
                            if( spinisospin && mes1_check ) {
                                integrand_s->add( nA, lA, NA, LA, nB, lB, NB, LB, l, la, k, val*(mes1*sum*ifactor*factor_right) );
                            }
                        }

                    }//k
                }//kA

            }//la
        }//l
    }//q

    return 0;
}

double density_iso_ob3::get_me_corr_both( const IsoPaircoef& pc1, const IsoPaircoef& pc2, void* params, const Isolinkstrength& links )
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

    assert( (pc1.getl()+pc1.getS()+pc1.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pc2.getl()+pc2.getS()+pc2.getT()) % 2 == 1 ); // antisymmetry requirement
    assert( (pc1.getl()+pc1.getL())%2 == (pc2.getl()+pc2.getL())%2 ); // parity conservation
    if( pc1.getS() != pc2.getS() ) return 0; //only correct when the obmd is summed over spin
//      if( pc1.getT() != pc2.getT() ) return 0;// projection isospin operator not diagonal in T!!!    if( pc1.getMT() != pc2.getMT() ) return 0;
    int nA= pc1.getn();
    int nB= pc2.getn();
    int lA= pc1.getl();
    int lB= pc2.getl();

    if( nAs > -1 && nA != nAs ) return 0;
    if( nBs > -1 && nB != nBs ) return 0;
    if( lAs > -1 && lA != lAs ) return 0;
    if( lBs > -1 && lB != lBs ) return 0;
    int TA= pc1.getT();
    int TB= pc2.getT();
    double preifactor=1.;


    IsoMatrixElement val(links.get_pplink(),links.get_nnlink(),0.5*links.get_nplink(), 0.5*links.get_nplink()*(((pc1.getT() == pc2.getT())?1.:-1.)));


    int NA= pc1.getN();
    int NB= pc2.getN();
    int LA= pc1.getL();
    int LB= pc2.getL();
    int MLA= pc1.getML();
    int MLB= pc2.getML();
    int jA= pc1.getj();
    int jB= pc2.getj();
    const double sqrt_jAjB= sqrt(2*jA+1)*sqrt(2*jB+1); // does not depend on the loop variables
    int mjA= pc1.getmj();
    int mjB= pc2.getmj();
    int S= pc1.getS();


    // w_q[mq+q] = 3j(LA l q; 0 0 0) 3j(LB la q; 0 0 0) 3j(LA l q; -MLA -ml -mq) 3j(LB la q; MLB mla mq): the part of the m_q sum that does not depend on kA, kB, k, MS
    std::vector<double> w_q;

    for( int q= 0; q <= qmax; q++ ) {

        for( int l = fabs( LA-q); l <= LA+q; l++ ) { //l->k' in master formula (Eq. 56 LCA manual), restriction from 3j-symbol
            for( int la= fabs( LB-q); la <= LB+q; la++ ) { //la->k in master formula (Eq. 56 LCA manual), restriction from 3j-symbol
            //factor originating from the O(1)+O(2) + i factor (Eq. 56 LCA manual)
            //see also Sec. 9 "One body operators acting on coupled states" in LCA manual
            double ifactor= preifactor*get_me12_factor(LA-LB+l-la);
                if (ifactor==0.)
                    continue;
                // the 3j symbols in w_q do not depend on kA, kB, k, MS: test them (parity!) before the inner loops
                const double w0= t3.get( 2*LA, 2*l, 2*q, 0, 0, 0) * t3.get( 2*LB, 2*la, 2*q, 0, 0, 0 );
                if( w0 == 0. )
                    continue;
                w_q.assign( 2*q+1, 0. );
                for( int mq= -q; mq<= q; mq++ ) {
                    w_q[mq+q]= w0 * t3.get( 2*LA, 2*l , 2*q,-2*MLA,-2*(-mq-MLA) ,-2*mq)
                               * t3.get( 2*LB, 2*la, 2*q, 2*MLB, 2*(-mq-MLB), 2*mq );
                }
                // SUM DUE TO CORRELATION OPERATORS kA and kB
                // NOTE THAT THE INTEGRATION IS IN NO WAY DIRECTILY AFFECTED BY CORRELATION OPERATOR
                // BUT THE ALLOWED k RANGE CAN CHANGE
                // kA->lp, kB->l'q  in master formula
                //loop ranges because tensor can change the l value (but within 1 of the j value)
                for( int kA= jA-1; kA <= jA+1; kA++ ) {
                    if( kA < 0 ) continue;
                    for( int kB= jB-1; kB <= jB+1; kB++ ) {
                        if( kB < 0 ) continue;
                        if( ((kB+l)^(kA+la)) & 1 ) continue; // (kB l k; 0 0 0) and (kA la k; 0 0 0) need kB+l+k and kA+la+k even

                        double mec1, mec2, met1, met2, mes1, mes2;
                        int mec1_check=get_central_me( kA, lA, mec1 );
                        int mec2_check=get_central_me( kB, lB, mec2 );
                        int met1_check=get_tensor_me( kA, lA, S, jA, TA, met1 );
                        int met2_check=get_tensor_me( kB, lB, S, jB, TB, met2 );
                        int mes1_check=get_spinisospin_me( kA, lA, S, TA, mes1 );
                        int mes2_check=get_spinisospin_me( kB, lB, S, TB, mes2 );

                        //k->l1 in master formula
                        int kmin= max( abs(kB-l), abs(kA-la) );
                        if( (kmin+kB+l) & 1 ) kmin++; // k must have the parity of kB+l
                        for( int k= kmin; k <= min( kB+l, kA+la ); k+= 2 ) {

                            double sum= 0;
                            for( int MS= -S; MS <= S; MS++ ) { //Hurray, this one has the same name as in the master formula!
                                int mkA= mjA-MS;
                                int mkB= mjB-MS;
                                //This restriction follows from the 4 3j-symbols with non-zero lower indices (master formula LCA manual Eq. (56)) 
                                if( MLA+ mkA != MLB+ mkB ) continue;
                                //third line master formule (LCA manual Eq. (56))
                                double cg= (((mjA+mjB+kA+kB) & 1) ? -1. : 1.)* sqrt_jAjB
                                           * t3.get( 2*kA, 2*S, 2*jA, 2*mkA, 2*MS, -2*mjA)
                                           * t3.get( 2*kB, 2*S, 2*jB, 2*mkB, 2*MS, -2*mjB);
                                if( cg == 0 ) continue;
                                double threej1= t3.get( 2*kB, 2*l, 2*k,0, 0, 0 ) //part of line 5&6 master formula, the (LA l q) and (LB la q) factors are in w_q
                                                * t3.get( 2*kA, 2*la, 2*k,0, 0, 0 );
                                if ( threej1 == 0 ) {
                                    continue;
                                }
                                const double sqrts= sqrt( (2*LA+1)* (2*LB+1) * (2*kA+1)* (2*kB+1) )* (2*l+1)* (2*la+1)* (2*q+1)*( 2*k+1); // independent of mq

                                // restrict m_q so that all projections obey |m| <= j: ml=-mq-MLA, mla=-mq-MLB, mk=mq+MLA-mkB
                                const int mqlo= max( max( -q, -l-MLA ), max( -la-MLB, -k-MLA+mkB ) );
                                const int mqhi= min( min( q, l-MLA ), min( la-MLB, k-MLA+mkB ) );
                                // the two m-dependent 3j symbols as rows (contiguous in m_q): (kB l k; mkB ml mk) at l+ml, (kA la k; -mkA -mla -mk) at la-mla
                                const double* rowB= t3.row( 2*kB, 2*l, 2*k, 2*mkB );
                                const double* rowA= t3.row( 2*kA, 2*la, 2*k, -2*mkA );
                                for( int mq= mqlo; mq<= mqhi; mq++ ) {
                                    int ml= -mq-MLA;
                                    int mla= -mq-MLB;
                                    int mk= -ml-mkB;
                                    double threej2=   w_q[mq+q] //remaining 3j-symbols line 5&6 master formula
                                                    * ( rowB ? rowB[l+ml] : t3.get( 2*kB, 2*l , 2*k, 2*mkB, 2*ml , 2*mk ) )
                                                    * ( rowA ? rowA[la-mla] : t3.get( 2*kA, 2*la, 2*k,-2*mkA,-2*mla,-2*mk ) );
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
                                if( bcentral && mec1_check && mec2_check) {
                                    integrand_cc->add( nA, lA, NA, LA, nB, lB, NB, LB, l, la, k,  val*(mec1*mec2*sum*ifactor) );
                                }
                                if( tensor && met1_check && met2_check) {
                                    integrand_tt->add( nA, lA, NA, LA, nB, lB, NB, LB, l, la, k, val*(met1*met2*sum*ifactor) );
                                }
                                if( spinisospin && mes1_check && mes2_check) {
                                    integrand_ss->add( nA, lA, NA, LA, nB, lB, NB, LB, l, la, k, val*(mes1*mes2*sum*ifactor) );
                                }
                                if( tensor && bcentral) {
                                    if( mec1_check && met2_check )
                                        integrand_ct->add( nA, lA, NA, LA, nB, lB, NB, LB, l, la, k, val*(mec1*met2*sum*ifactor) );
                                    if( met1_check && mec2_check )
                                        integrand_ct->add( nB, lB, NB, LB, nA, lA, NA, LA, la, l, k , val*(met1*mec2*sum*ifactor) );
                                }
                                if( spinisospin && bcentral ) {
                                    if( mec1_check && mes2_check )
                                        integrand_cs->add( nA, lA, NA, LA, nB, lB, NB, LB, l, la, k, val*(mec1*mes2*sum*ifactor) );
                                    if( mes1_check && mec2_check )
                                        integrand_cs->add( nB, lB, NB, LB, nA, lA, NA, LA, la, l, k ,val*(mes1*mec2*sum*ifactor) );
                                }
                                if( tensor && spinisospin) {
                                    if( mes1_check && met2_check )
                                        integrand_st->add( nA, lA, NA, LA, nB, lB, NB, LB, l, la, k, val*(mes1*met2*sum*ifactor) );
                                    if( met1_check && mes2_check )
                                        integrand_st->add( nB, lB, NB, LB, nA, lA, NA, LA, la, l, k ,val*(met1*mes2*sum*ifactor) );
                                }
                            }
                        }//k
                    }//kB
                }//kA
            }//la
        }//l
    }//q
    return 0;
}
