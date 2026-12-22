#include "wigner_iso_ob_integrand3.h"
#include "memory_util.h"
#include "integration_params.h"
#include "sphbessel.h"
#include "norm_laguerre.h"
#include "dot.h"
#include "log.h"

#include <map>
using std::map;
#include <string>
using std::string;
using std::stoi;
#include <gsl/gsl_sf_gamma.h>
#include <sstream>
using std::stringstream;
#include <omp.h>
#include <algorithm>
#include <cassert>
#include <mutex>
#include <vector>
using std::vector;
#include <iostream>
using std::cerr;
using std::endl;
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_math.h>
#include <cmath>

wigner_iso_ob_integrand3::wigner_iso_ob_integrand3( const int A, double nu)
    : A(A),nu(nu), merged(true)
{
}

wigner_iso_ob_integrand3::~wigner_iso_ob_integrand3()
{
}

void wigner_iso_ob_integrand3::add( int nA, int lA, int NA, int LA, 
                                    int nB, int lB, int NB, int LB, 
                                    int lb, int la, int k, int q, const IsoMatrixElement& val )
{
    // The different integrals are saved in a map with a packed integer key
    // The key is independent of NA LA NB and LB.
    // In order to keep the number of integrals less, the cm wf |NALA> and |NBLB>
    // are expanded in powers of P.
    assert( nA < 64 && lA < 64 && la < 64 && nB < 64 && lB < 64 && lb < 64 && k < 64 && q < 64 );
    assert( LA+2*NA < 64 && LB+2*NB < 64 );
    const Key key = (((((((Key(nA)*64+lA)*64+la)*64+nB)*64+lB)*64+lb)*64+k)*64+q);

    if( merged.load( std::memory_order_relaxed ) ) {
        merged= false; // (written only when it changes: a store on every call would bounce the cache line between the threads)
    }

    //Calculation prefactor integral, see Eq. (eq:cm_mom_integral) of the manual, second line.  Factors nu are absorbed in dimensionless variable X=P/sqrt(nu)
    std::vector<double> scratchA, scratchB;
    const std::vector<double>& cA = lca::norm_laguerre( NA, LA, scratchA ); //normalisation factors of the HO wf (dimensionless) times Laguerre coefficients
    const std::vector<double>& cB = lca::norm_laguerre( NB, LB, scratchB );
    const double phase = ((NA+NB) & 0b01)? -1 : 1; // = (-1)^{NA+NB}, -1 if NA+NB is odd, 1 if even

    // the powers of P go into the key: only the strengths that occur are stored (a table of all powers per key is mostly zero). The shard
    // is that of the key without the powers, so one lock is enough
    lca::ShardedKeyMap< IsoMatrixElement >::Shard& shard = shards.shard_of( key );
    std::lock_guard<std::mutex> lock( shard.mutex ); // only the threads that add to a key of this shard wait for each other
    for (int i=0; i<=NA;i++){
        for (int j=0; j<=NB;j++){
            const Key power_key = (key*64+(LA+2*i))*64+(LB+2*j);
            const IsoMatrixElement strength = val*(phase*cA[i]*cB[j]); //[dimensionless]
            IsoMatrixElement* entry = shard.map.find( power_key );
            if( entry ) {
                *entry += strength;
            } else {
                shard.map.insert( power_key, strength );
            }
        }
    }
}

namespace {
/// Key of one radial integral in the memo: n, l (wave function), la (correlation order k of the grid), k, q, index (power), 8 bits each
inline uint64_t memo_key( int n, int l, int la, int k, int q, size_t index ) {
    return ((((( (uint64_t)n*256 + (uint64_t)l )*256 + (uint64_t)la )*256 + (uint64_t)k )*256 + (uint64_t)q )*65536 + (uint64_t)index);
}
}

std::vector<wigner_iso_ob_integrand3::StrengthMap::Entry> wigner_iso_ob_integrand3::keyed_strengths() const
{
    std::vector<StrengthMap::Entry> list;
    list.reserve( entries.size() );
    for( size_t left= 0; left < lefts.size(); left++ ) {
        const Radial& b = lefts[left];
        for( size_t e= row_start[left]; e < row_start[left+1]; e++ ) {
            const Radial& a = rights[entries[e].right];
            const Key key = (((((((((Key(a.n)*64+a.l)*64+a.la)*64+b.n)*64+b.l)*64+b.la)*64+b.k)*64+b.q)*64+b.index)*64+a.index);
            const double* v = entries[e].v;
            list.push_back( { key, IsoMatrixElement( v[0], v[1], v[2], v[3] ) } );
        }
    }
    return list;
}

void wigner_iso_ob_integrand3::merge()
{
    if( merged ) {
        return;
    }
    std::lock_guard<std::mutex> lock( merge_mutex );
    if( merged ) {
        return;
    }
    // all strengths in one list, every shard is released as soon as it is done; those of an earlier merge are added again
    std::vector<StrengthMap::Entry> list = keyed_strengths();
    size_t total = list.size();
    for( size_t sh= 0; sh < shards.shard_count(); sh++ ) {
        total+= shards.shard( sh ).map.size();
    }
    list.reserve( total );
    for( size_t sh= 0; sh < shards.shard_count(); sh++ ) {
        StrengthMap& part = shards.shard( sh ).map;
        for( const StrengthMap::Entry& item : part ) {
            if( !item.value.is_zero() ) {
                list.push_back( item );
            }
        }
        StrengthMap().swap( part );
    }
    // in key order, so that the summation order in get() does not depend on the threads; equal keys can only come from an earlier merge,
    // they simply become two entries
    std::sort( list.begin(), list.end(), []( const StrengthMap::Entry& a, const StrengthMap::Entry& b ) { return a.key < b.key; } );

    // the sparse matrix between the different radial integrals of the two sides, ordered by left integral
    lefts.clear();
    rights.clear();
    std::vector<Entry>().swap( entries );
    std::map<uint64_t, size_t> left_positions, right_positions;
    std::vector<uint32_t> left_of( list.size() ), right_of( list.size() );
    std::vector<size_t> count;
    for( size_t e= 0; e < list.size(); e++ ) {
        int field[10]; // nA, lA, la, nB, lB, lb, k, q, power A side, power B side
        Key rest = list[e].key;
        for( int f= 9; f >= 0; f-- ) {
            field[f]= rest%64;
            rest/= 64;
        }
        left_of[e]= radial_position( lefts, left_positions, field[3], field[4], field[5], field[6], field[7], field[8] );
        right_of[e]= radial_position( rights, right_positions, field[0], field[1], field[2], field[6], field[7], field[9] );
        count.resize( lefts.size(), 0 );
        count[left_of[e]]++;
    }
    row_start.assign( 1, 0 );
    for( size_t n : count ) {
        row_start.push_back( row_start.back()+n );
    }
    entries.resize( list.size() );
    std::vector<size_t> next( row_start.begin(), row_start.end()-1 );
    for( size_t e= 0; e < list.size(); e++ ) {
        const IsoMatrixElement& x = list[e].value;
        entries[next[left_of[e]]++]= { { x.pp_res, x.nn_res, x.np_p_res, x.np_n_res }, right_of[e] };
    }
    lca::logger::debug() << "[Wigner_ob] " << lefts.size() << " x " << rights.size() << " radial integrals, " << entries.size() << " strengths" << endl;
    std::vector<StrengthMap::Entry>().swap( list );
    lca::release_free_memory(); // the memory of the shards goes back to the system
    merged= true;
}

std::map< unsigned long long, std::vector<IsoMatrixElement> > wigner_iso_ob_integrand3::strengths()
{
    merge();
    std::map< unsigned long long, std::vector<IsoMatrixElement> > result;
    for( const StrengthMap::Entry& item : keyed_strengths() ) {
        const size_t i = item.key/64%64, j = item.key%64;
        assert( j < 32 );
        std::vector<IsoMatrixElement>& values = result[item.key/4096];
        if( values.size() <= 32*i+j ) {
            values.resize( 32*i+j+1 );
        }
        values[32*i+j]+= item.value;
    }
    return result;
}

size_t wigner_iso_ob_integrand3::radial_position( std::vector<Radial>& list, std::map<uint64_t, size_t>& positions, int n, int l, int la, int k, int q, size_t index )
{
    const uint64_t key= memo_key( n, l, la, k, q, index );
    const std::pair<std::map<uint64_t, size_t>::iterator, bool> position= positions.insert( std::make_pair( key, list.size() ) );
    if( position.second ) {
        list.push_back( { n, l, la, k, q, (unsigned) index, key } );
    }
    return position.first->second;
}

void wigner_iso_ob_integrand3::evaluate( const std::vector<Radial>& list, double r_dimless, density_ob_integrand_cf& doic, std::vector<double>& values )
{
    lca::RadialMemo& memo= doic.radial_memo( r_dimless, nu );
    values.resize( list.size() );
    for( size_t i= 0; i < list.size(); i++ ) {
        const Radial& x= list[i];
        const double* hit= memo.find( x.key );
        if( hit ) {
            values[i]= *hit;
        } else {
            values[i]= radial_fixed( r_dimless, x.n, x.l, x.la, x.k, x.q, x.index, doic );
            memo.insert( x.key, values[i] );
        }
    }
}

IsoMatrixElement wigner_iso_ob_integrand3::get( const double r, density_ob_integrand_cf& doicA, density_ob_integrand_cf& doicB)
{
    merge();
    const double r_dimless= r*sqrt(nu);
    static thread_local std::vector<double> left_values, right_values; // scratch buffers, reused between the calls
    std::vector<double>& left= left_values; // (a thread_local name is looked up at every use, a reference is not)
    std::vector<double>& right= right_values;
    evaluate( lefts, r_dimless, doicB, left );
    evaluate( rights, r_dimless, doicA, right );
    double sum[4]= { 0., 0., 0., 0. };
    for( size_t i= 0; i < lefts.size(); i++ ) {
        double row[4]= { 0., 0., 0., 0. };
        for( size_t e= row_start[i]; e < row_start[i+1]; e++ ) {
            const double w= right[entries[e].right];
            for( int channel= 0; channel < 4; channel++ ) {
                row[channel]+= entries[e].v[channel]*w;
            }
        }
        for( int channel= 0; channel < 4; channel++ ) {
            sum[channel]+= left[i]*row[channel];
        }
    }
    const double nu32= pow(sqrt(nu),3.);
    return IsoMatrixElement( sum[0]*nu32, sum[1]*nu32, sum[2]*nu32, sum[3]*nu32 );//[]
}

namespace {
/**
 * @brief Per-thread cache of the coefficients w_m X_m^{index+2} exp(-X_m^2/2) j_q(sqrt2 r X_m) of the radial integrals of the Wigner distribution.
 *
 * Dropped when the rule changes (only in the tests).
 */
struct WignerCoefficients {
    integration::FixedGL rule = { 0., 0., 0 };
    /// all coefficient vectors of one r: table[index*QSTRIDE+q], an empty vector = not computed yet
    struct Context {
        std::vector< std::vector<double> > table;
    };
    static const int QSTRIDE = 64;
    std::map< double, Context > cache; ///< key r (dimensionless) -> Context (node pointers stay valid)
    double last_r = 0.;
    Context* last = nullptr; ///< context of the previous call: the get() of the integrand keeps r fixed, so this almost always hits
    const std::vector<double>& get( const density_ob_integrand_cf& doic, double r_dimless, uint index, int q ) {
        const integration::FixedGL& wanted = doic.com_rule();
        if( rule.upper != wanted.upper || rule.panel != wanted.panel || rule.order != wanted.order ) {
            cache.clear();
            last= nullptr;
            rule= wanted;
        }
        if( !last || r_dimless != last_r ) {
            last= &cache[r_dimless];
            last_r= r_dimless;
        }
        assert( q >= 0 && q < QSTRIDE );
        const size_t pos = (size_t)index*QSTRIDE + q;
        if( last->table.size() <= pos ) {
            last->table.resize( (index+1)*QSTRIDE );
        }
        std::vector<double>& c = last->table[pos];
        if( c.empty() ) {
            const std::vector<double>& x = doic.com_nodes();
            const std::vector<double>& w = doic.com_weights();
            c.resize( x.size() );
            for( size_t m= 0; m < x.size(); m++ ) {
                c[m]= w[m]*gsl_pow_uint( x[m], index+2 )*std::exp( -0.5*x[m]*x[m] )*lca::sph_bessel_jl( q, r_dimless*x[m]*M_SQRT2 );
            }
        }
        return c;
    }
};
thread_local WignerCoefficients wigner_coefficients;
}

double wigner_iso_ob_integrand3::radial_fixed( double r_dimless, int n, int lw, int la, int k, int q, uint index, density_ob_integrand_cf& doic )
{
    const std::vector<double>& y = doic.get_com_values( k, la, n, lw );
    const std::vector<double>& c = wigner_coefficients.get( doic, r_dimless, index, q );
    assert( y.size() == c.size() );
    return lca::dot( &c[0], &y[0], y.size() );
}

double wigner_iso_ob_integrand3::radial_adaptive( double r_dimless, int n, int lw, int la, int k, int q, uint index, density_ob_integrand_cf& doic )
{
    gsl_integration_workspace* w = gsl_integration_workspace_alloc( integration::obwd_radial.limit );
    gsl_function F ;
    struct params_int2 params= {n, lw, la, k, q, index, sqrt(nu), r_dimless, &doic};
    F.function = &integrand;
    F.params = &params;
    double abserr, result; //[]
    int succes = gsl_integration_qag( &F, 0, integration::radial_upper/sqrt(nu), integration::obwd_radial.epsabs, integration::obwd_radial.epsrel, integration::obwd_radial.limit, integration::obwd_radial.key, w, &result, &abserr );
    if( succes ) {
        cerr << "integration failed: " << succes << __FILE__ << __LINE__ << endl;
        cerr << "n l la k q index r " << endl;
        cerr << n << lw << la << k << q << " " << index << " " << r_dimless << " " << r_dimless/sqrt(nu) << "\t" << result << "\t" << abserr << endl;
    }
    gsl_integration_workspace_free(w);
    return result;
}

double wigner_iso_ob_integrand3::integrand( double X, void* params )
{
    struct params_int2* p= (struct params_int2*) params;
 
    double exp= std::exp( -X*X/2. );

    if( exp== 0) {
        return 0;
    }

    double res1= p->doic->evaluate( p->k, p->la, p->nA, p->lA, X*p->sqrtnu); //[fm^3/2] chi integral

    return gsl_pow_uint(X, p->index+2) *res1 *exp*lca::sph_bessel_jl(p->q,p->r_dimless*X*M_SQRT2); //[fm^3/2]
}


