// Unit test of lca::FlatKeyMap (include/flat_key_map.h) against std::map: random inserts and lookups with growth,
// colliding keys, sorted iteration, swap and clear.
#include <vector>
#include "check.h"
#include "flat_key_map.h"
#include "sharded_key_map.h"
#include <map>
#include <cstdlib>

int main()
{
    typedef lca::FlatKeyMap<int> Map;
    Map m;
    std::map<unsigned long long, int> ref;
    CHECK( m.empty() );
    CHECK( m.find( 5 ) == 0 );

    // keys packed like the integrand keys (6 bit fields), many more than the initial table size
    srand( 12345 );
    for( int i= 0; i < 20000; i++ ) {
        unsigned long long key = 0;
        for( int f= 0; f < 8; f++ ) {
            key= key*64 + rand() % 7; // few distinct values per field: many repeated keys
        }
        int* p = m.find( key );
        if( p ) {
            CHECK( ref.count( key ) == 1 );
            *p += 1;
            ref[key] += 1;
        } else {
            CHECK( ref.count( key ) == 0 );
            m.insert( key, 1 );
            ref[key] = 1;
        }
    }
    CHECK( m.size() == ref.size() );
    for( std::map<unsigned long long, int>::const_iterator it = ref.begin(); it != ref.end(); ++it ) {
        int* p = m.find( it->first );
        CHECK( p != 0 );
        if( p ) CHECK( *p == it->second );
    }
    CHECK( m.find( ~0ULL ) == 0 ); // absent key

    // keys that differ only in the high bits, and key 0
    Map h;
    for( unsigned long long i= 0; i < 1000; i++ ) {
        h.insert( i << 40, (int)i );
    }
    for( unsigned long long i= 0; i < 1000; i++ ) {
        int* p = h.find( i << 40 );
        CHECK( p != 0 );
        if( p ) CHECK( *p == (int)i );
    }

    // sorted iteration reproduces the order of std::map, lookups keep working
    m.sort_by_key();
    std::map<unsigned long long, int>::const_iterator r = ref.begin();
    size_t n = 0;
    for( Map::const_iterator it = m.begin(); it != m.end(); ++it, ++r, ++n ) {
        CHECK( it->key == r->first );
        CHECK( it->value == r->second );
    }
    CHECK( n == ref.size() );
    for( std::map<unsigned long long, int>::const_iterator it = ref.begin(); it != ref.end(); ++it ) {
        int* p = m.find( it->first );
        CHECK( p != 0 && *p == it->second );
    }
    m.insert( ~0ULL, 7 ); // insertion after sorting
    CHECK( m.find( ~0ULL ) != 0 && *m.find( ~0ULL ) == 7 );

    // swap and clear
    Map e;
    e.swap( m );
    CHECK( m.empty() && m.find( ~0ULL ) == 0 );
    CHECK( e.size() == ref.size()+1 && e.find( ~0ULL ) != 0 );
    e.clear();
    CHECK( e.empty() && e.find( ~0ULL ) == 0 );
    e.insert( 3, 9 );
    CHECK( e.size() == 1 && *e.find( 3 ) == 9 );

    // values inserted by move, and moved out through the non-const iterators
    {
        lca::FlatKeyMap< std::vector<int> > v;
        for( unsigned long long key= 0; key < 1000; key++ ) {
            std::vector<int> val( 3, (int)key );
            v.insert( key, std::move( val ) );
            CHECK( val.empty() ); // the value was moved from
        }
        CHECK( v.size() == 1000 && v.find( 999 ) != 0 && (*v.find( 999 ))[2] == 999 );
        lca::FlatKeyMap< std::vector<int> > w;
        for( lca::FlatKeyMap< std::vector<int> >::iterator it = v.begin(); it != v.end(); ++it ) {
            w.insert( it->key, std::move( it->value ) );
        }
        CHECK( w.size() == 1000 && w.find( 500 ) != 0 && (*w.find( 500 ))[0] == 500 );
        lca::FlatKeyMap< std::vector<int> >().swap( v );
        CHECK( v.empty() && v.find( 500 ) == 0 );
    }

    // sharded map: a key always goes to the same shard, every key is found in its shard, the shards partition the keys
    {
        lca::ShardedKeyMap<int> sm;
        const unsigned long long n = 20000;
        for( unsigned long long key= 0; key < n; key++ ) {
            lca::ShardedKeyMap<int>::Shard& sh = sm.shard_of( key * 7919ULL );
            std::lock_guard<std::mutex> lock( sh.mutex );
            sh.map.insert( key * 7919ULL, (int)key );
        }
        size_t total = 0, nonempty = 0;
        for( size_t i= 0; i < sm.shard_count(); i++ ) {
            total += sm.shard( i ).map.size();
            if( sm.shard( i ).map.size() > 0 ) nonempty++;
        }
        CHECK( total == n );
        CHECK( nonempty == sm.shard_count() ); // the keys are spread over all shards
        for( unsigned long long key= 0; key < n; key+= 13 ) {
            int* p = sm.shard_of( key * 7919ULL ).map.find( key * 7919ULL );
            CHECK( p != 0 );
            if( p ) CHECK( *p == (int)key );
        }
    }
    return test_report();
}
