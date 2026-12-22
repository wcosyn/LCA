#ifndef LCA_RADIAL_MEMO_H
#define LCA_RADIAL_MEMO_H
/**
 * @file radial_memo.h
 * @brief Small hash table (key -> double) that is emptied in O(1), for values that are valid for one r only.
 *
 * `wigner_iso_ob_integrand3::get` evaluates the same radial integral for many integrals (keys) and for several integrand objects at the same r;
 * the table remembers them for the duration of one r. `reset()` only bumps a generation counter, so the table keeps its (grown) capacity
 * from one r to the next and is never reallocated in the steady state. Not thread safe (one table per object and thread).
 */
#include <cstdint>
#include <vector>

namespace lca {

/** @brief Open-addressing hash table from 64-bit keys to doubles with O(1) `reset()`. */
class RadialMemo
{
public:
    /// Empty table
    RadialMemo() : keys( 1024, 0 ), vals( 1024, 0. ), gen( 1024, 0 ), mask( 1023 ), cur( 1 ), count( 0 ) {}

    /// Forget all entries (O(1): the generation counter is incremented, the storage is kept)
    void reset() {
        count= 0;
        if( ++cur == 0 ) { // wrapped around after 2^32 resets: really clear
            gen.assign( gen.size(), 0 );
            cur= 1;
        }
    }

    /**
     * @brief Look up a key.
     * @param key the key
     * @return pointer to the value, 0 if the key is not stored (valid until the next insert)
     */
    const double* find( uint64_t key ) const {
        size_t i= hash( key ) & mask;
        while( gen[i] == cur ) {
            if( keys[i] == key ) {
                return &vals[i];
            }
            i= ( i+1 ) & mask;
        }
        return nullptr;
    }

    /**
     * @brief Store a value (the key must not be present).
     * @param key the key
     * @param value the value
     */
    void insert( uint64_t key, double value ) {
        if( 2*( count+1 ) > keys.size() ) {
            grow();
        }
        place( key, value );
        count++;
    }

    /// @return number of stored entries
    size_t size() const { return count; }

private:
    static size_t hash( uint64_t key ) {
        key*= 0x9E3779B97F4A7C15ull;
        return (size_t)( key >> 29 );
    }
    void place( uint64_t key, double value ) {
        size_t i= hash( key ) & mask;
        while( gen[i] == cur ) {
            i= ( i+1 ) & mask;
        }
        keys[i]= key;
        vals[i]= value;
        gen[i]= cur;
    }
    void grow() {
        std::vector<uint64_t> ok;
        std::vector<double> ov;
        for( size_t i= 0; i < keys.size(); i++ ) {
            if( gen[i] == cur ) {
                ok.push_back( keys[i] );
                ov.push_back( vals[i] );
            }
        }
        const size_t n= keys.size()*2;
        keys.assign( n, 0 );
        vals.assign( n, 0. );
        gen.assign( n, 0 );
        mask= n-1;
        cur= 1;
        for( size_t i= 0; i < ok.size(); i++ ) {
            place( ok[i], ov[i] );
        }
    }
    std::vector<uint64_t> keys; ///< stored keys
    std::vector<double> vals;   ///< stored values
    std::vector<uint32_t> gen;  ///< generation of the slot: occupied if it equals cur
    size_t mask;                ///< size - 1 (size is a power of two)
    uint32_t cur;               ///< current generation
    size_t count;               ///< occupied slots
};

} // namespace lca

#endif
