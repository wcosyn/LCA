/**
 * @file flat_key_map.h
 * @brief Open-addressing hash map from 64 bit integer keys to values, used by the integrand `add()` methods.
 */
#ifndef FLAT_KEY_MAP_H
#define FLAT_KEY_MAP_H

#include <cstddef>
#include <cstdint>
#include <algorithm>
#include <utility>
#include <vector>

namespace lca {

/**
 * @brief Flat hash map with 64 bit keys (linear probing, power-of-two table, load factor <= 1/2).
 *
 * Replaces `std::map<unsigned long long, V>` in the hot `add()` methods: a lookup is one multiplicative hash and
 * usually one cache line instead of a walk through a red-black tree. The entries are stored contiguously in insertion
 * order (so iteration is cheap), `sort_by_key()` gives the same deterministic order as a `std::map`.
 * Not thread safe; no erase. Pointers/references to values are invalidated by `insert` and `sort_by_key`.
 * @tparam V mapped type (copy- or move-constructible)
 */
template< class V >
class FlatKeyMap
{
public:
    /// Key type
    typedef unsigned long long Key;
    /// Stored entry
    struct Entry {
        Key key; ///< the key
        V value; ///< the mapped value
    };
    /// Entries in insertion order (or key order after sort_by_key())
    typedef typename std::vector<Entry>::const_iterator const_iterator;
    /// Same, to move the values out of a map that is emptied afterwards (the keys must not be changed)
    typedef typename std::vector<Entry>::iterator iterator;

    /// Empty map
    FlatKeyMap() : slots( 16, emptyslot() ), mask( 15 ) {}

    /// @return number of entries
    size_t size() const { return entries.size(); }
    /// @return true if there are no entries
    bool empty() const { return entries.empty(); }
    /// @return iterator to the first entry
    const_iterator begin() const { return entries.begin(); }
    /// @return iterator past the last entry
    const_iterator end() const { return entries.end(); }
    /// @return iterator to the first entry (the values may be modified or moved from, not the keys)
    iterator begin() { return entries.begin(); }
    /// @return iterator past the last entry
    iterator end() { return entries.end(); }

    /**
     * @brief Look up a key.
     * @param key the key
     * @return pointer to the value, 0 if the key is not present
     */
    V* find( Key key ) {
        size_t i = hash( key ) & mask;
        while( slots[i] != emptyslot() ) {
            Entry& e = entries[slots[i]];
            if( e.key == key ) {
                return &e.value;
            }
            i = (i+1) & mask;
        }
        return nullptr;
    }

    /**
     * @brief Insert a key that is not yet present.
     * @param key the key (must not be present, not checked)
     * @param value the value
     * @return reference to the stored value
     */
    V& insert( Key key, const V& value ) {
        return place_new( key, Entry{ key, value } );
    }

    /// Insert a key that is not yet present, moving the value into the map (see the copying overload)
    V& insert( Key key, V&& value ) {
        return place_new( key, Entry{ key, std::move( value ) } );
    }

    /// Sort the entries by key (the order of a std::map) and rebuild the table
    void sort_by_key() {
        std::sort( entries.begin(), entries.end(), []( const Entry& a, const Entry& b ) { return a.key < b.key; } );
        rebuild( slots.size() );
    }

    /// Remove all entries
    void clear() {
        entries.clear();
        slots.assign( 16, emptyslot() );
        mask = 15;
    }

    /// Exchange the contents with another map
    void swap( FlatKeyMap& other ) noexcept {
        entries.swap( other.entries );
        slots.swap( other.slots );
        std::swap( mask, other.mask );
    }

private:
    /// append the entry and enter it in the table (the table grows first so that its load stays <= 1/2)
    V& place_new( Key key, Entry&& e ) {
        if( 2*(entries.size()+1) > slots.size() ) {
            rebuild( 2*slots.size() );
        }
        size_t i = hash( key ) & mask;
        while( slots[i] != emptyslot() ) {
            i = (i+1) & mask;
        }
        slots[i] = (uint32_t)entries.size();
        entries.push_back( std::move( e ) );
        return entries.back().value;
    }
    static uint32_t emptyslot() { return 0xFFFFFFFFu; } ///< marker of a free slot (function: no out-of-class definition needed in C++11)
    std::vector<Entry> entries;
    std::vector<uint32_t> slots; ///< index into entries, emptyslot() if free
    size_t mask;

    static size_t hash( Key key ) {
        return (size_t)( (key * 0x9E3779B97F4A7C15ULL) >> 29 ); // high bits of the product are well mixed
    }

    void rebuild( size_t nslots ) {
        slots.assign( nslots, emptyslot() );
        mask = nslots-1;
        for( size_t j= 0; j < entries.size(); j++ ) {
            size_t i = hash( entries[j].key ) & mask;
            while( slots[i] != emptyslot() ) {
                i = (i+1) & mask;
            }
            slots[i] = (uint32_t)j;
        }
    }
};

} // namespace lca

#endif // FLAT_KEY_MAP_H
