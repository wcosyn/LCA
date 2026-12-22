/**
 * @file sharded_key_map.h
 * @brief A `FlatKeyMap` split into shards with one mutex each, for accumulation from several threads into ONE container.
 */
#ifndef SHARDED_KEY_MAP_H
#define SHARDED_KEY_MAP_H

#include <cstddef>
#include <memory>
#include <mutex>
#include "flat_key_map.h"

namespace lca {

/**
 * @brief Hash map from 64 bit keys that threads can fill concurrently: the key picks one of `shard_count()` independent
 * `FlatKeyMap`s, and a thread locks only the mutex of that shard while it works on an entry.
 *
 * It replaces one container per thread (each thread then holds a copy of nearly every key: for the integrand tables of
 * `density_iso_ob_integrand3` / `wigner_iso_ob_integrand3` with 4 threads 3.4 times the entries of the merged result, which was the
 * peak of the memory use of the large nuclei). With 256 shards two threads rarely want the same mutex, so the locking costs
 * little compared with the work done per entry.
 *
 * Usage: `Shard& s = map.shard_of(key); std::lock_guard<std::mutex> lock(s.mutex); V* v = s.map.find(key); ...`.
 * Reading the shards (`shard(i)`) must not overlap with writing.
 * @tparam V mapped type (see FlatKeyMap)
 */
template< class V >
class ShardedKeyMap
{
public:
    /// Key type
    typedef typename FlatKeyMap<V>::Key Key;
    /// One shard: a mutex (to be held while the entry is used) and the map; aligned to a cache line (no false sharing of the mutexes)
    struct alignas(64) Shard {
        std::mutex mutex; ///< protects `map`
        FlatKeyMap<V> map; ///< the entries of the keys of this shard
    };

    /// Number of shards (a power of two)
    static const size_t SHARDS = 256;

    ShardedKeyMap() : shards( new Shard[SHARDS] ) {}

    /// @return the shard of a key (a function of the key only)
    Shard& shard_of( Key key ) { return shards[ (size_t)( (key * 0x9E3779B97F4A7C15ULL) >> 56 ) ]; }
    /// @return number of shards
    size_t shard_count() const { return SHARDS; }
    /// @return shard number i (0 <= i < shard_count())
    Shard& shard( size_t i ) { return shards[i]; }

private:
    std::unique_ptr<Shard[]> shards;
};

} // namespace lca

#endif // SHARDED_KEY_MAP_H
