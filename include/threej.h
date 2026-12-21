#ifndef THREEJ_H
#define THREEJ_H


#include <unordered_map>
#include <vector>

/**
 * @brief Class that calculates and saves 3j-coefficients (per thread).
 *
 * This is faster than calculating the same one over and over again. get() uses a dense two-level table (block per
 * (2j1,2j2,2j3), indexed by m1, m2; no symmetries exploited, as index calculations taking them into account are
 * expensive and the 3j's are called a lot), see threej.cpp; arguments with 2j >= 48 fall back to an unordered (hash)
 * map, which get_sorted() always uses.
 */

struct threejobj{
    threejobj(int two_j1, int two_j2, int two_j3, int two_m1, int two_m2, int two_m3) :
        two_j1(two_j1), two_j2(two_j2) , two_j3(two_j3), two_m1(two_m1) , two_m2(two_m2) , two_m3(two_m3){}
    bool operator==(const threejobj& rhs) const {
        return (two_j1 == rhs.two_j1 && two_j2 == rhs.two_j2 && two_j3 == rhs.two_j3 && two_m1 == rhs.two_m1 && two_m2 == rhs.two_m2 && two_m3 == rhs.two_m3);
    }
    int two_j1,two_j2,two_j3,two_m1,two_m2,two_m3;
};

namespace std {
    template<>
    struct hash<threejobj>{
    public:
        size_t operator()(const threejobj &t) const{
            //return (t.two_j1 << 24) + (t.two_j2 << 18) + (t.two_j3 << 12) + (t.two_m1 << 6) + t.two_m2;
            // lhs^= rhs + 0x9e3779b9 + (lhs << 6) + (lhs >> 2); try this from boost::hash_combine?
            /*
            size_t h1 = t.two_j1;
            size_t h2 = t.two_j2;
            h1^= t.two_j3 + 0x9e3779b9 + (h1 << 6) + (h1 >> 2);
            h1^= t.two_m1 + 0x9e3779b9 + (h1 << 6) + (h1 >> 2);
            h2^= t.two_m2 + 0x9e3779b9 + (h2 << 6) + (h2 >> 2);
            h1^= h2 + 0x9e3779b9 + (h1 << 6) + (h1 >> 2);
            return h1;*/
            return size_t(int((unsigned(t.two_j1) << 24) ^ (unsigned(t.two_j2) << 18) ^ (unsigned(t.two_j3) << 12) ^ (unsigned(t.two_m1) << 6) ^ unsigned(t.two_m2))); // unsigned shifts (shifting negative m is undefined behaviour); same value as the signed version // this is considerably faster (~15% for Fe)
        }
    };
}
class threej
{
public:
    /**
     * @brief Per-thread dense table of 3j symbols with an inline lookup.
     *
     * Two levels: a table of block pointers indexed by (2j1, 2j2, 2j3) and per triple a block of (2j1+1)(2j2+1) values indexed
     * by the m quantum numbers ((2m+2j)/2 = 0..2j); m3 follows from m1 + m2 + m3 = 0. Blocks are allocated on first use and filled
     * with a sentinel (the 3j symbols are <= 1 in magnitude). Arguments with 2j >= DIM use the hash map.
     * Get the handle of the calling thread once with threej::local() and call get() on it in hot loops (the thread-local access
     * costs more than the lookup itself); a handle must not be passed to another thread.
     */
    class Table {
    public:
        static const int DIM = 48;           ///< 2j below this are cached densely (j <= 23.5)
        Table() : blocks(DIM * DIM * DIM, (double*)nullptr) {}
        /**
         * @brief The 3j symbol (j1 j2 j3; m1 m2 m3), all arguments doubled.
         * @return the value, 0 when the selection rules fail
         */
        inline double get( int two_j1, int two_j2, int two_j3, int two_m1, int two_m2, int two_m3 ) {
            if( two_m1 + two_m2 + two_m3 != 0 ) {
                return 0.;
            }
            if( (unsigned)two_j1 < (unsigned)DIM && (unsigned)two_j2 < (unsigned)DIM && (unsigned)two_j3 < (unsigned)DIM ) {
                const int a = two_m1 + two_j1; // 2*(m index), must be even and in 0..2*2j1
                const int b = two_m2 + two_j2;
                if( (a & 1) || (b & 1) || a < 0 || b < 0 || a > 2*two_j1 || b > 2*two_j2 ) {
                    return 0.; // m of the wrong parity or |m| > j
                }
                double* blk = blocks[ (two_j1*DIM + two_j2)*DIM + two_j3 ];
                if( blk ) {
                    const double v = blk[ (a/2)*(two_j2+1) + b/2 ];
                    if( v != EMPTY ) {
                        return v;
                    }
                }
            }
            return compute( two_j1, two_j2, two_j3, two_m1, two_m2, two_m3 );
        }
        /**
         * @brief Pointer to a whole row of the table: all 3j symbols (j1 j2 j3; m1 m2 -m1-m2) for fixed m1, as a function of m2.
         *
         * The row is computed completely on first use. Entry m2 is `row[(two_m2 + two_j2)/2]` (= m2 + j2 in units of the
         * actual quantum numbers), 0 where |m3| > j3. It replaces get() in a loop over m2 with fixed (j1, j2, j3, m1): the
         * lookup is then one contiguous array read. The pointer stays valid for the lifetime of the table.
         * @return the row, or 0 if the arguments are outside the dense range (2j >= DIM), violate the selection rules of j1 j2 j3
         *         or m1 (the caller then falls back on get(), which returns 0 or uses the hash map)
         */
        const double* row( int two_j1, int two_j2, int two_j3, int two_m1 );
    private:
        static const double EMPTY;           ///< sentinel of a value not computed yet
        /// allocate the block of a triple (values filled with EMPTY, then one flag per row: row computed completely), @return its start
        double* allocate_block( int two_j1, int two_j2, int two_j3 );
        std::vector<double*> blocks;         ///< DIM^3 block pointers, 0 = not allocated
        std::vector< std::vector<double> > storage; ///< owner of the blocks
        /// slow path: allocate the block, compute with GSL and store, or use the hash map for large arguments
        double compute( int two_j1, int two_j2, int two_j3, int two_m1, int two_m2, int two_m3 );
    };
    /// @return the table of the calling thread (see Table)
    static Table& local();

    double get( int two_j1, int two_j2, int two_j3, int two_m1, int two_m2, int two_m3 );
    double get_sorted( int two_j1, int two_j2, int two_j3, int two_m1, int two_m2, int two_m3 );
    static threej threejs;
    static thread_local std::unordered_map< threejobj, double> threejsmap;

    int triangle_selection_fails(int two_ja, int two_jb, int two_jc);
    int m_selection_fails(int two_ja, int two_jb, int two_jc,
                          int two_ma, int two_mb, int two_mc);

    /** if you want to investigate what 3j's get called and
     *  how many times, you can use something like the logger
     *  below. Remember omp critical block when writing to the map (add)
     */

    struct threej_logger {
        std::unordered_map< threejobj, unsigned int> threejmap;
        void add(const threejobj& c){
            threejmap[c]++;
        }
    };
    static threej_logger my3jlogger;

};


#endif // THREE_J

