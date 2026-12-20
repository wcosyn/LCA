#include "threej.h"

#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_math.h>
#include <cmath>
#include <utility> // for swap method
#include <vector>


// The cache of computed 3j symbols is thread_local: every OpenMP thread fills its own map, so
// lookups and inserts never race (a shared unordered_map with an unlocked find() next to a locked
// insert segfaults/loses data when an insert rehashes). Cost: memory scales with the thread count.
threej threej::threejs; // static object threejs
threej::threej_logger threej::my3jlogger;
thread_local std::unordered_map< threejobj, double> threej::threejsmap;

namespace {
/**
 * @brief Per-thread dense cache of 3j symbols.
 *
 * Two levels: a table of block pointers indexed by (2j1, 2j2, 2j3) and per triple a block of (2j1+1)(2j2+1) values
 * indexed by the m quantum numbers ((2m+2j)/2 = 0..2j); m3 follows from m1 + m2 + m3 = 0. Blocks are allocated on first
 * use and filled with a sentinel (the 3j symbols are <= 1 in magnitude). Two array reads replace the hash lookups;
 * arguments with 2j >= DIM fall back to the hash map.
 */
struct DenseCache {
    static const int DIM = 48;           ///< 2j below this are cached densely (j <= 23.5)
    static const double EMPTY;           ///< sentinel of a value not computed yet
    std::vector<double*> blocks;         ///< DIM^3 block pointers, 0 = not allocated
    std::vector< std::vector<double> > storage; ///< owner of the blocks
    DenseCache() : blocks( DIM*DIM*DIM, (double*)0 ) {}
};
const double DenseCache::EMPTY = 10.;
thread_local DenseCache dense_cache;
}

double threej::get(int two_j1,int two_j2, int two_j3, int two_m1,int two_m2, int two_m3){
    if( two_m1 + two_m2 + two_m3 != 0 ) {
        return 0.;
    }
    if( two_j1 >= 0 && two_j2 >= 0 && two_j3 >= 0 && two_j1 < DenseCache::DIM && two_j2 < DenseCache::DIM && two_j3 < DenseCache::DIM ) {
        const int a = two_m1 + two_j1; // 2*(m index), must be even and in 0..2*2j1
        const int b = two_m2 + two_j2;
        if( (a & 1) || (b & 1) || a < 0 || b < 0 || a > 2*two_j1 || b > 2*two_j2 ) {
            return 0.; // m of the wrong parity or |m| > j
        }
        DenseCache& c = dense_cache;
        double*& blk = c.blocks[ (two_j1*DenseCache::DIM + two_j2)*DenseCache::DIM + two_j3 ];
        if( !blk ) {
            c.storage.push_back( std::vector<double>( (two_j1+1)*(two_j2+1), DenseCache::EMPTY ) );
            blk = &c.storage.back()[0];
        }
        double& v = blk[ (a/2)*(two_j2+1) + b/2 ];
        if( v == DenseCache::EMPTY ) {
            v = ( triangle_selection_fails(two_j1, two_j2, two_j3)
                  || m_selection_fails(two_j1, two_j2, two_j3, two_m1, two_m2, two_m3) )
                ? 0. : gsl_sf_coupling_3j( two_j1, two_j2, two_j3, two_m1, two_m2, two_m3 );
        }
        return v;
    }
    // large arguments: hash map
    if ( triangle_selection_fails(two_j1, two_j2, two_j3)
      || m_selection_fails(two_j1, two_j2, two_j3, two_m1, two_m2, two_m3))
        return 0.;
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
