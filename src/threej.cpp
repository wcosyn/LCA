#include "threej.h"

#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_math.h>
#include <cmath>
#include <utility> // for swap method
#include <vector>
#include <algorithm>


// The cache of computed 3j symbols is thread_local: every OpenMP thread fills its own map, so
// lookups and inserts never race (a shared unordered_map with an unlocked find() next to a locked
// insert segfaults/loses data when an insert rehashes). Cost: memory scales with the thread count.
threej threej::threejs; // static object threejs
threej::threej_logger threej::my3jlogger;
thread_local std::unordered_map< threejobj, double> threej::threejsmap;

const double threej::Table::EMPTY = 10.;
const int threej::Table::DIM;

threej::Table& threej::local()
{
    static thread_local Table table;
    return table;
}

double* threej::Table::allocate_block( int two_j1, int two_j2, int two_j3 )
{
    const size_t nvalues = (size_t)(two_j1+1)*(two_j2+1);
    storage.push_back( std::vector<double>( nvalues + (two_j1+1), 0. ) );
    std::vector<double>& s = storage.back();
    std::fill( s.begin(), s.begin() + nvalues, EMPTY ); // the row flags behind the values stay 0
    blocks[ (two_j1*DIM + two_j2)*DIM + two_j3 ] = &s[0];
    return &s[0];
}

const double* threej::Table::row( int two_j1, int two_j2, int two_j3, int two_m1 )
{
    if( two_j1 < 0 || two_j2 < 0 || two_j3 < 0 || two_j1 >= DIM || two_j2 >= DIM || two_j3 >= DIM ) {
        return nullptr;
    }
    const int a = two_m1 + two_j1;
    if( (a & 1) || a < 0 || a > 2*two_j1 || threej::threejs.triangle_selection_fails( two_j1, two_j2, two_j3 ) ) {
        return nullptr;
    }
    double*& blk = blocks[ (two_j1*DIM + two_j2)*DIM + two_j3 ];
    if( !blk ) {
        blk = allocate_block( two_j1, two_j2, two_j3 );
    }
    double* r = blk + (size_t)(a/2)*(two_j2+1);
    double* flag = blk + (size_t)(two_j1+1)*(two_j2+1) + a/2;
    if( *flag == 0. ) {
        for( int b= 0; b <= 2*two_j2; b+= 2 ) { // b = two_m2 + two_j2
            if( r[b/2] == EMPTY ) {
                compute( two_j1, two_j2, two_j3, two_m1, b - two_j2, -two_m1 - (b - two_j2) );
            }
        }
        *flag= 1.;
    }
    return r;
}

double threej::Table::compute( int two_j1, int two_j2, int two_j3, int two_m1, int two_m2, int two_m3 )
{
    const bool fails = threej::threejs.triangle_selection_fails(two_j1, two_j2, two_j3)
                    || threej::threejs.m_selection_fails(two_j1, two_j2, two_j3, two_m1, two_m2, two_m3);
    if( two_j1 >= 0 && two_j2 >= 0 && two_j3 >= 0 && two_j1 < DIM && two_j2 < DIM && two_j3 < DIM ) {
        // dense range: here the fast path of get() already checked the m sum, the m parities and |m| <= j, so the arguments
        // are valid indices; failed selection rules (triangle, integer sum) are stored as 0
        double*& blk = blocks[ (two_j1*DIM + two_j2)*DIM + two_j3 ];
        if( !blk ) {
            blk = allocate_block( two_j1, two_j2, two_j3 );
        }
        const int a = two_m1 + two_j1;
        const int b = two_m2 + two_j2;
        double& v = blk[ (a/2)*(two_j2+1) + b/2 ];
        v = fails ? 0. : gsl_sf_coupling_3j( two_j1, two_j2, two_j3, two_m1, two_m2, two_m3 );
        return v;
    }
    if( fails ) {
        return 0.;
    }
    // large arguments: hash map
    threejobj c(two_j1,two_j2,two_j3,two_m1,two_m2,two_m3);
    std::unordered_map<threejobj,double>::const_iterator it = threejsmap.find(c);
    if (it != threejsmap.end()){ // key is in the map
        return it->second;
    } else { // key is not in map
        double t = gsl_sf_coupling_3j( two_j1, two_j2, two_j3, two_m1, two_m2, two_m3);
        threejsmap[c] = t;
        return t;
    }
}

double threej::get(int two_j1,int two_j2, int two_j3, int two_m1,int two_m2, int two_m3){
    return local().get( two_j1, two_j2, two_j3, two_m1, two_m2, two_m3 );
}

// this method uses less memory but takes considerably longer
double threej::get_sorted(int two_j1,int two_j2, int two_j3, int two_m1,int two_m2, int two_m3){
    if ( triangle_selection_fails(two_j1, two_j2, two_j3)
      || m_selection_fails(two_j1, two_j2, two_j3, two_m1, two_m2, two_m3))
        return 0.;
    int s = 0b00;

    if (two_j1 > two_j2){ std::swap(two_j1,two_j2); std::swap(two_m1,two_m2); s^= 0b01; }
    if (two_j1 > two_j3){ std::swap(two_j1,two_j3); std::swap(two_m1,two_m3); s^= 0b01; }
    if (two_j2 > two_j3){ std::swap(two_j2,two_j3); std::swap(two_m2,two_m3); s^= 0b01; }

    const int swapphase = s ? (((two_j1 + two_j2 + two_j3) & 0b10) ? -1 : 1) : 1;
    threejobj c(two_j1,two_j2,two_j3,two_m1,two_m2,two_m3);
    std::unordered_map<threejobj,double>::const_iterator it = threejsmap.find(c);
    if (it != threejsmap.end()){ // key is in the map
        return swapphase*(it->second);
    } else { // key is not in map
        double t = gsl_sf_coupling_3j( two_j1, two_j2, two_j3, two_m1, two_m2, two_m3);
        threejsmap[c] = t;
        return swapphase*t;
    }
}

int threej::triangle_selection_fails(int two_ja, int two_jb, int two_jc)
{
    /*
     * enough to check the triangle condition for one spin vs. the other two
     */
    return ( (two_jb < std::abs(two_ja - two_jc)) || (two_jb > two_ja + two_jc) ||
             GSL_IS_ODD(two_ja + two_jb + two_jc) );
}

int threej::m_selection_fails(int two_ja, int two_jb, int two_jc,
                              int two_ma, int two_mb, int two_mc)
{
    return (
                  std::abs(two_ma) > two_ja
               || std::abs(two_mb) > two_jb
               || std::abs(two_mc) > two_jc
               || GSL_IS_ODD(two_ja + two_ma)
               || GSL_IS_ODD(two_jb + two_mb)
               || GSL_IS_ODD(two_jc + two_mc)
               || (two_ma + two_mb + two_mc)
           );
}
