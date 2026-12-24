#include "distribution_iso_ob.h"

#include "density_iso_ob_integrand3.h"
#include "density_ob_integrand_cf.h"
#include "lca_error.h"
#include "log.h"
#include "projected_links.h"
#include "provenance.h"
#include "threej.h"
#include "wigner_iso_ob_integrand3.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <limits>
#include <omp.h>
using std::max;
using std::min;

namespace {

/// The differences between the two distributions
template <class Integrand>
struct Traits;

/// Momentum distribution n(k): the strengths are summed over q, the slices are ranges of the order k of the Bessel function with the one-body momentum
template <>
struct Traits<density_iso_ob_integrand3> {
    typedef density_iso_ob_integrand3 Integrand;
    static constexpr const char* PREFIX = "dens_iso_ob5"; ///< start of the historical file names
    static constexpr const char* NORM_LABEL = "# norm = ";
    static constexpr const char* QMAX_NOTE = " (not used, no sum over multipoles is cut off)";
    static Integrand table(int /*A*/, double nu) { return Integrand(nu); }
    static lca::MultipoleRange range(int first, int last, int qmax) { return {0, qmax, false, first, last}; }
    static int all(int /*qmax*/) { return std::numeric_limits<int>::max(); }
    static void add(Integrand& table, int nA, int lA, int NA, int LA, int nB, int lB, int NB, int LB, int lb, int la, int k, int /*q*/, const IsoMatrixElement& val) {
        table.add(nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, val);
    }
    static IsoMatrixElement get(Integrand& table, double /*r*/, density_ob_integrand_cf& a, density_ob_integrand_cf& b) { return table.get(a, b); }
};

/// Wigner distribution w(k,r): the strengths depend on q, the order of the Bessel function with r; the slices are ranges of q
template <>
struct Traits<wigner_iso_ob_integrand3> {
    typedef wigner_iso_ob_integrand3 Integrand;
    static constexpr const char* PREFIX = "wigner_iso_ob2"; ///< start of the historical file names
    static constexpr const char* NORM_LABEL = "# norms ";
    static constexpr const char* QMAX_NOTE = " (not used, no sum over multipoles is cut off)";
    static Integrand table(int A, double nu) { return Integrand(A, nu); }
    static lca::MultipoleRange range(int first, int last, int /*qmax*/) { return {first, last, true}; }
    static int all(int qmax) { return qmax; }
    static void add(Integrand& table, int nA, int lA, int NA, int LA, int nB, int lB, int NB, int LB, int lb, int la, int k, int q, const IsoMatrixElement& val) {
        table.add(nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val);
    }
    static IsoMatrixElement get(Integrand& table, double r, density_ob_integrand_cf& a, density_ob_integrand_cf& b) { return table.get(r, a, b); }
};

/// Sums over the slices of one grid point, without the norm and the factors in front
struct Sums {
    IsoMatrixElement mf, c, t, s, ct, cs, st;
};

/// Current time for the first line of the files
std::string timestamp(time_t now) {
    const struct tm local = *localtime(&now);
    char buffer[100];
    strftime(buffer, sizeof(buffer), "%Y-%m-%d.%X", &local);
    return buffer;
}

} // namespace

template <class Integrand>
distribution_iso_ob<Integrand>::distribution_iso_ob(NucleusIso* nucleus, const IsoMatrixElement& norm, const options::Settings& s)
    : operator_virtual_iso_ob<Params>(nucleus, norm, s), qmax(s.qmax), grid(s.grid) {
}

template <class Integrand>
void distribution_iso_ob<Integrand>::select(const lca::StateSelection& wanted) {
    selection = wanted;
    selected_links = wanted.any() ? std::make_shared<const lca::ProjectedLinks>(nucleus->projected_links(), wanted) : nullptr;
}

template <class Integrand>
void distribution_iso_ob<Integrand>::check_selection(int nA, int lA, int nB, int lB) const {
    if (selection.any() && (nA >= 0 || lA >= 0 || nB >= 0 || lB >= 0)) throw lca::Error("one-body distribution: give the selection either to select() or as arguments nA, lA, nB, lB");
}

template <class Integrand>
void distribution_iso_ob<Integrand>::write(const std::string& outputdir, const std::string& name, double& intmf, double& intcorr, int nA, int lA, int nB, int lB) {
    std::ostringstream start, end;
    start << outputdir << "/" << Traits<Integrand>::PREFIX << ".hard" << options::is_hard(central_type) << ".nu" << std::to_string(nu) << ".";
    end << "." << bcentral << tensor << spinisospin << "." << name << "." << nA << lA << nB << lB;
    // isospin label and extension of pp, nn, np_p, np_n, all_p, all_n, all
    const char* const channels[][2] = {{"11", ""}, {"-1-1", ""}, {"-11", ".p"}, {"-11", ".n"}, {"00", ".p"}, {"00", ".n"}, {"00", ""}};
    std::vector<std::string> files;
    for (const auto& channel : channels) files.push_back(start.str() + channel[0] + end.str() + channel[1]);
    write_files(files, intmf, intcorr, nA, lA, nB, lB);
}

template <class Integrand>
void distribution_iso_ob<Integrand>::write_files(const std::vector<std::string>& names, double& intmf, double& intcorr, int nA, int lA, int nB, int lB) {
    write_result(names, [&] { return compute_on_grid(nA, lA, nB, lB); }, intmf, intcorr, nA, lA, nB, lB);
}

template <class Integrand>
void distribution_iso_ob<Integrand>::write_result(const std::vector<std::string>& names, const std::function<lca::ObDistribution()>& calculate, double& intmf, double& intcorr, int nA, int lA, int nB, int lB) {
    typedef lca::ObDistribution D;
    const time_t now = time(nullptr);
    const int mass = nucleus->getA(), Z = nucleus->getZ();
    std::ofstream files[D::CHANNELS]; // opened before the calculation, so that a wrong directory is noticed at once
    for (int i = 0; i < D::CHANNELS; i++) lca::open_out(files[i], names[i]);

    const D result = calculate();
    const bool has_k = !result.k.empty(), has_r = has_k && !result.r.empty(); // without k: a density, r is the first column
    const std::vector<double>& first = has_k ? result.k : result.r;
    const size_t nr = has_r ? result.r.size() : 1;
    const double kstep = first[1]; // the grids start at 0
    const int kdigits = options::grid_precision(first);
    const int rdigits = !has_r || grid.default_r() ? 3 : options::grid_precision(result.r); // the default step is not a round number, its files have 4 digits

    for (int i = 0; i < D::CHANNELS; i++) {
        std::ofstream& out = files[i];
        out << "# " << timestamp(now) << "\n"
            << provenance::header()
            << "# omp_get_max_threads = " << omp_get_max_threads() << "\n"
            << "# qmax = " << qmax << Traits<Integrand>::QMAX_NOTE << "\n"
            << "# nAlA = " << std::max(nA, selection.nA) << std::max(lA, selection.lA) << "\n"
            << "# nBlB = " << std::max(nB, selection.nB) << std::max(lB, selection.lB) << "\n";
        if (selection.any()) out << "# selection of the pair states:" << selection.describe() << " (A bra, B ket, before the correlation operator; the norms are those of all states)\n";
        out
            << "# A = " << mass << "  Z = " << Z << "# central = " << bcentral << "    tensor = " << tensor << "    spinisospin = " << spinisospin << "\n"
            << "# correlations = " << options::describe(options::Correlations(bcentral, tensor, spinisospin), options::name(central_type)) << "\n"
            << Traits<Integrand>::NORM_LABEL;
        for (int j = 0; j < 4; j++) out << norm.getValue(j) << " ";
        out << norm.norm_p(mass, Z) << " " << norm.norm_n(mass, Z) << " " << norm.norm(mass, Z) << "\n";
        if (!has_k) out << "# the integral of r^2 rho(r) dr is the number of nucleons: divide by 4 pi for nucleons per fm^3\n";
        out << "#  " << std::setw(6) << (has_r ? "k[fm^-1]" : has_k ? "k " : "r[fm]");
        if (has_r) out << "   " << std::setw(10) << "r[fm]";
        for (const char* column : {"mf", "corr", "total", "central", "tensor", "spin/iso", "ce/te", "ce/si", "te/si "}) out << "   " << std::setw(10) << column;
        out << "\n"
            << std::scientific << std::setprecision(3);

        double integrals[3] = {0., 0., 0.}; // sums over the grid: mf, corr, total
        for (size_t point = 0; point < first.size() * nr; point++) {
            const double k = first[point / nr];
            double weight = kstep * k * k;
            out << std::setprecision(kdigits) << std::setw(10) << k;
            if (has_r) {
                const double r = result.r[point % nr];
                weight = weight * result.r[1] * r * r;
                out << (rdigits > 3 ? " " : "") << std::setprecision(rdigits) << std::setw(10) << r;
            }
            out << std::setprecision(3);
            for (int c = 0; c < D::COLUMNS; c++) out << "   " << std::setw(10) << result.values[i][c][point];
            out << "\n";
            for (int c = D::MF; c <= D::TOTAL; c++) integrals[c] += weight * result.values[i][c][point];
        }
        out << "# mf  integral is: " << integrals[D::MF] << "\n"
            << "# cor integral is: " << integrals[D::CORR] << "\n"
            << "# tot integral is: " << integrals[D::TOTAL] << "\n"
            << "# elapsed time is: " << std::fixed << difftime(time(nullptr), now) << " s \n";
        lca::close_out(out, names[i]);
        if (i == D::CHANNELS - 1) {
            intmf = integrals[D::MF];
            intcorr = integrals[D::CORR];
        }
    }
}

template <class Integrand>
lca::ObDistribution distribution_iso_ob<Integrand>::sum_slices(const std::vector<double>& momenta, const std::vector<double>& positions, int nA, int lA, int nB, int lB,
                                                               int largest, int width, double factor, bool normalised_mf) {
    typedef Traits<Integrand> T;
    lca::ObDistribution result(momenta, positions);
    const int nk = momenta.size(), nr = positions.empty() ? 1 : positions.size();
    std::vector<Sums> sums(nk * nr);

    for (int first = 0; first <= largest; first += width) {
        /*
         * The integrals are not calculated while the pairs are summed: their quantum numbers and prefactors are stored in the integrand tables. The
         * sums over the angular momentum projections of the pairs are done first (fill_projected()); fill_direct() is the term by term sum with
         * the sum_me_.. functions of operator_virtual_iso_ob, it gives the same tables and is kept as reference (test_projected_links).
         */
        Integrand i0 = T::table(A, nu), ic = T::table(A, nu), it = T::table(A, nu), is = T::table(A, nu), icc = T::table(A, nu);
        Integrand ict = T::table(A, nu), itt = T::table(A, nu), iss = T::table(A, nu), ics = T::table(A, nu), ist = T::table(A, nu);
        Params dop = {0, nA, lA, nB, lB, &i0, &ic, &it, &is, &icc, &ict, &itt, &iss, &ics, &ist};
        const int last = min(first + width - 1, largest);
        fill_projected(dop, first, last);
        lca::logger::debug() << "[" << T::PREFIX << "] slice " << first << " to " << last << ": initialization done" << std::endl;

// All the to-be-calculated integrals and their prefactors are known: do the integrations for all momenta
#pragma omp parallel for schedule(dynamic, 1) num_threads(omp_get_max_threads())
        for (int ik = 0; ik < nk; ik++) {
            const double k = momenta[ik];
            density_ob_integrand_cf cf0(A, k, lca::no_correlation, nu);
            density_ob_integrand_cf cfc(A, k, options::is_hard(central_type) ? lca::min_central_fit_Hard : lca::min_central_fit_VMC, nu);
            density_ob_integrand_cf cft(A, k, lca::tensor_fit, nu);
            density_ob_integrand_cf cfs(A, k, lca::spinisospin_fit, nu);
            for (int ir = 0; ir < nr; ir++) {
                const double r = positions.empty() ? 0. : positions[ir];
                Sums& sum = sums[ik * nr + ir];
                sum.mf += T::get(i0, r, cf0, cf0);
                sum.c += T::get(ic, r, cfc, cf0) + T::get(icc, r, cfc, cfc);
                sum.t += T::get(it, r, cft, cf0) + T::get(itt, r, cft, cft);
                sum.s += T::get(is, r, cfs, cf0) + T::get(iss, r, cfs, cfs);
                sum.ct += T::get(ict, r, cfc, cft);
                sum.cs += T::get(ics, r, cfc, cfs);
                sum.st += T::get(ist, r, cfs, cft);
            }
        }
    }

    for (size_t point = 0; point < sums.size(); point++) {
        const Sums& x = sums[point];
        // factor 1/(A-1) because a one-body operator is calculated as 2-body (operator_virtual_iso_ob::sum_me_coefs, which has it, is not used
        // here); norm is the normalisation supplied with the object (denominator matrix element)
        const IsoMatrixElement mf = x.mf / norm * (factor / (A - 1));
        const IsoMatrixElement corr = (x.c + x.t + x.s + x.ct + x.cs + x.st) / norm * factor;
        result.store(point, normalised_mf ? mf : mf * norm, corr, mf + corr, {x.c / norm, x.t / norm, x.s / norm, x.ct / norm, x.cs / norm, x.st / norm}, factor);
    }
    return result;
}

template <class Integrand>
void distribution_iso_ob<Integrand>::fill_direct(Params& dop) {
    this->sum_me_coefs(dop);
    this->sum_me_corr(dop);
}

template <class Integrand>
void distribution_iso_ob<Integrand>::fill_projected(Params& dop) {
    fill_projected(dop, 0, Traits<Integrand>::all(qmax));
}

template <class Integrand>
void distribution_iso_ob<Integrand>::fill_projected(Params& dop, int first, int last) {
    // in the order of lca::Term
    Integrand* const tables[] = {dop.i0, dop.ic, dop.it, dop.is, dop.icc, dop.ict, dop.itt, dop.iss, dop.ics, dop.ist};
    typedef lca::ProjectedLinks::State State;
    lca::project_strengths(links(), Traits<Integrand>::range(first, last, qmax), {bcentral, tensor, spinisospin}, {dop.nA, dop.lA, dop.nB, dop.lB},
                           [&](lca::Term term, const State& a, const State& b, int lb, int la, int k, int q, const IsoMatrixElement& val) {
                               Traits<Integrand>::add(*tables[(int)term], a.n, a.l, a.N, a.L, b.n, b.l, b.N, b.L, lb, la, k, q, val);
                           });
}

template <class Integrand>
double distribution_iso_ob<Integrand>::get_me( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& links)
{
    threej::Table& t3 = threej::local(); // per-thread 3j table, fetched once (hot loops below)
    int nAs= params.nA;
    int lAs= params.lA;
    int nBs= params.nB;
    int lBs= params.lB;
    Integrand* integrand = params.i0;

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
                    Traits<Integrand>::add( *integrand, nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val*(sum*ifactor) );
                } //k
            } //la
        } //lb
    }//q
    return 0;
}

template <class Integrand>
double distribution_iso_ob<Integrand>::get_me_corr_right( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& links)
{
    threej::Table& t3 = threej::local(); // per-thread 3j table, fetched once (hot loops below)
    int nAs= params.nA;
    int lAs= params.lA;
    int nBs= params.nB;
    int lBs= params.lB;
    // If diagonal is left = right,
    // so it is not necesarry to calculate right

    if( nAs == nBs && lAs == lBs )
        return 0;

    Integrand* integrand_c = params.ic;
    Integrand* integrand_t = params.it;
    Integrand* integrand_s = params.is;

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
                                Traits<Integrand>::add( *integrand_c, nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k, q, val*(mecB*sum*ifactor));
                            }
                            if( tensor && metB_check ) {
                                Traits<Integrand>::add( *integrand_t, nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k, q, val*(metB*sum*ifactor));
                            }
                            if( spinisospin && mesB_check ) {
                                Traits<Integrand>::add( *integrand_s, nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k, q, val*(mesB*sum*ifactor));
                            }
                        }

                    }//k
                }//lpB
            }//la
        }//lb
    }//q

    return 0;
}

template <class Integrand>
double distribution_iso_ob<Integrand>::get_me_corr_left( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& links)
{
    threej::Table& t3 = threej::local(); // per-thread 3j table, fetched once (hot loops below)
    int nAs= params.nA;
    int lAs= params.lA;
    int nBs= params.nB;
    int lBs= params.lB;
    int factor_right= 1;
    // If diagonal is left = right,
    // so it is not necesarry to calculate right

    if( nAs == nBs && lAs == lBs )
        factor_right*=2;

    Integrand* integrand_c = params.ic;
    Integrand* integrand_t = params.it;
    Integrand* integrand_s = params.is;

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
                                Traits<Integrand>::add( *integrand_c, nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val*(mecA*sum*ifactor*factor_right) );
                            }
                            if( tensor && metA_check ) {
                                Traits<Integrand>::add( *integrand_t, nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val*(metA*sum*ifactor*factor_right) );
                            }
                            if( spinisospin && mesA_check ) {
                                Traits<Integrand>::add( *integrand_s, nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val*(mesA*sum*ifactor*factor_right) );
                            }
                        }

                    }//k
                }//lpA

            }//la
        }//lb
    }//q

    return 0;
}

template <class Integrand>
double distribution_iso_ob<Integrand>::get_me_corr_both( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const Params& params, const Isolinkstrength& links )
{
    threej::Table& t3 = threej::local(); // per-thread 3j table, fetched once (hot loops below)
    int nAs= params.nA;
    int lAs= params.lA;
    int nBs= params.nB;
    int lBs= params.lB;

    Integrand* integrand_cc = params.icc;
    Integrand* integrand_tt = params.itt;
    Integrand* integrand_ss = params.iss;
    Integrand* integrand_ct = params.ict;
    Integrand* integrand_cs = params.ics;
    Integrand* integrand_st = params.ist;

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
                // NOTE THAT THE INTEGRATION IS IN NO WAY DIRECTILY AFFECTED BY CORRELATION OPERATOR
                // BUT THE ALLOWED k RANGE CAN CHANGE
                // lpA, lpB: l_p, l_q' in the master formula
                //loop ranges because tensor can change the l value (but within 1 of the j value)
                for( int lpA= jA-1; lpA <= jA+1; lpA++ ) {
                    if( lpA < 0 ) continue;
                    for( int lpB= jB-1; lpB <= jB+1; lpB++ ) {
                        if( lpB < 0 ) continue;

                        double mecA, mecB, metA, metB, mesA, mesB;
                        int mecA_check=get_central_me( lpA, lA, mecA );
                        int mecB_check=get_central_me( lpB, lB, mecB );
                        int metA_check=get_tensor_me( lpA, lA, S, jA, TA, metA );
                        int metB_check=get_tensor_me( lpB, lB, S, jB, TB, metB );
                        int mesA_check=get_spinisospin_me( lpA, lA, S, TA, mesA );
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
                                }
                            }
                            if( fabs(sum)< 1e-10 ) {
                                continue;
                            }

                            {
                                if( bcentral && mecA_check && mecB_check) {
                                    Traits<Integrand>::add( *integrand_cc, nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val*(mecA*mecB*sum*ifactor) );
                                }
                                if( tensor && metA_check && metB_check) {
                                    Traits<Integrand>::add( *integrand_tt, nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val*(metA*metB*sum*ifactor) );
                                }
                                if( spinisospin && mesA_check && mesB_check) {
                                    Traits<Integrand>::add( *integrand_ss, nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val*(mesA*mesB*sum*ifactor) );
                                }
                                if( tensor && bcentral) {
                                    if( mecA_check && metB_check )
                                        Traits<Integrand>::add( *integrand_ct, nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val*(mecA*metB*sum*ifactor) );
                                    if( metA_check && mecB_check )
                                        Traits<Integrand>::add( *integrand_ct, nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k , q, val*(metA*mecB*sum*ifactor) );
                                }
                                if( spinisospin && bcentral ) {
                                    if( mecA_check && mesB_check )
                                        Traits<Integrand>::add( *integrand_cs, nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val*(mecA*mesB*sum*ifactor) );
                                    if( mesA_check && mecB_check )
                                        Traits<Integrand>::add( *integrand_cs, nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k, q, val*(mesA*mecB*sum*ifactor) );
                                }
                                if( tensor && spinisospin) {
                                    if( mesA_check && metB_check )
                                        Traits<Integrand>::add( *integrand_st, nA, lA, NA, LA, nB, lB, NB, LB, lb, la, k, q, val*(mesA*metB*sum*ifactor) );
                                    if( metA_check && mesB_check )
                                        Traits<Integrand>::add( *integrand_st, nB, lB, NB, LB, nA, lA, NA, LA, la, lb, k, q, val*(metA*mesB*sum*ifactor) );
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

template class distribution_iso_ob<density_iso_ob_integrand3>;
template class distribution_iso_ob<wigner_iso_ob_integrand3>;
