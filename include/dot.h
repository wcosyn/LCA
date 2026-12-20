/**
 * @file dot.h
 * @brief Dot product with several independent accumulators.
 *
 * A plain `for` loop with one accumulator is bound by the latency of the floating point addition (the compiler may not reorder
 * the sum without -ffast-math); eight partial sums let the processor (and the vectoriser) overlap them. The summation order
 * differs from the naive loop, so results agree with it to rounding (1e-16 relative), not bit for bit.
 */
#ifndef LCA_DOT_H
#define LCA_DOT_H

#include <cstddef>

namespace lca {

/**
 * @brief sum_i a[i] b[i]
 *
 * @param a first vector
 * @param b second vector
 * @param n length of both
 * @return the dot product
 */
inline double dot( const double* a, const double* b, size_t n )
{
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, s5 = 0, s6 = 0, s7 = 0;
    size_t i = 0;
    for( ; i + 8 <= n; i+= 8 ) {
        s0+= a[i]*b[i];
        s1+= a[i+1]*b[i+1];
        s2+= a[i+2]*b[i+2];
        s3+= a[i+3]*b[i+3];
        s4+= a[i+4]*b[i+4];
        s5+= a[i+5]*b[i+5];
        s6+= a[i+6]*b[i+6];
        s7+= a[i+7]*b[i+7];
    }
    for( ; i < n; i++ ) {
        s0+= a[i]*b[i];
    }
    return ((s0+s1)+(s2+s3))+((s4+s5)+(s6+s7));
}

} // namespace lca

#endif // LCA_DOT_H
