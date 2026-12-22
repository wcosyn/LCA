/**
 * @file memory_util.h
 * @brief Give freed heap memory back to the operating system.
 */
#ifndef LCA_MEMORY_UTIL_H
#define LCA_MEMORY_UTIL_H

#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace lca {

/**
 * @brief Return the free memory of the malloc arenas to the system (glibc `malloc_trim(0)`, nothing elsewhere).
 *
 * Freed memory stays in the arenas of the threads and counts in the resident size; after a phase that built large temporary
 * containers (the merge of the per-thread integrand maps) this releases it, so that the resident size follows the live data.
 * Safe to call at any time and from any thread, but it takes the arena locks: not for hot loops.
 */
inline void release_free_memory()
{
#if defined(__GLIBC__)
    malloc_trim( 0 );
#endif
}

} // namespace lca

#endif // LCA_MEMORY_UTIL_H
