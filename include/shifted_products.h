#ifndef SHIFTED_PRODUCTS_H
#define SHIFTED_PRODUCTS_H
/**
 * @file shifted_products.h
 * @brief Products of two oscillator functions shifted by -xi/2 and +xi/2 along z, times correlation functions at the two shifted points.
 *
 * Shared by WignerDensity and OneBodyDensity, not meant for other code. The operator exp(i xi.kappa) shifts the two functions of a matrix element against each
 * other. Their product is a finite sum of oscillator functions chi_nl Theta_lm (calligraphic R in the manual) with the parameter 2 nu, and only the correlation functions are left
 * for a numerical integral (manual, appendix "Products of shifted functions").
 */
#include "options.h"
#include "pair_waves.h"
#include <array>
#include <cstddef>
#include <map>
#include <vector>

namespace lca {
namespace shifted {

const int CHANNELS = 4;               // pp, nn, np_p, np_n
const int TYPES = 3;                  // operator on one side: 1 or central (the same strengths), tensor, spin-isospin
const int CLASSES = TYPES * TYPES;    // types of bra and ket
const int WIDTH = CLASSES * CHANNELS; // numbers per c.m. pair

/*
 * Interchanging bra and ket gives the coefficient of chi_tq Theta_qm (relative) chi_kb Theta_bm (c.m.) a sign (-1)^(q+b). So the types (i,j) and (j,i) are
 * needed only as S_ij + (-1)^(q+b) S_ji. For even q+b these are 6 numbers per channel, for odd q+b 3, because the other integrals vanish. "Slots" of a strength:
 * 0-2 (i,i), 3-5 S_ij + S_ji for (i,j) = (0,1), (0,2), (1,2), 6-8 S_ij - S_ji.
 */
constexpr int SLOTS[2] = {6, 3}, FIRST_SLOT[2] = {0, 6}; // for even and odd q+b
const double NEGLIGIBLE = 1e-60; // smaller values in the angular integrals are zero
constexpr int ANGULAR = 8; // different angular integrals of the products of correlation functions

/// @param n a number @return (-1)^n
inline double sign(int n) {
    return n & 1 ? -1. : 1.;
}

/// @param l, m quantum numbers @return position of (l, m >= 0) in a list of spherical harmonics
inline int harmonic(int l, int m) {
    return l * (l + 1) / 2 + m;
}
/// Theta_lm(c): spherical harmonics Y_lm at phi = 0. @param lmax largest l @param c cosine @param[out] out [harmonic(l,m)]
void harmonics(int lmax, double c, double* out);
/**
 * @brief The same functions at several points together.
 * @param lmax largest l
 * @param number number of points
 * @param c cosines
 * @param out [m], for every m that is wanted: Theta_lm in out[m][(l-m)*number + j]
 */
void harmonics(int lmax, int number, const double* c, const std::vector<double*>& out);

/// Coefficient of an oscillator function chi_nl Theta_lm
struct Index {
    int l; ///< angular momentum
    int n; ///< radial quantum number
    /// @return number of quanta
    int degree() const { return l + 2 * n; }
};
/// @param m projection @param degree largest number of quanta @return all (l, n) with l >= m, sorted by the number of quanta
std::vector<Index> indices(int m, int degree);
/// @param m projection @param degree largest number of quanta @return length of indices(m, degree)
int count(int m, int degree);
/// @param m projection @param degree largest number of quanta @param odd 0 or 1 @return number of indices with even (odd) number of quanta
int count(int m, int degree, int odd);

/// One radial function with its angular momentum: R_nl(r), times r^2 for the tensor operator (its correlation function is divided by r^2)
struct Function {
    int n, l, lp, tensor;
    int degree() const { return 2 * n + l + 2 * tensor; }
    bool operator<(const Function& o) const { return std::array<int, 4>{{n, l, lp, tensor}} < std::array<int, 4>{{o.n, o.l, o.lp, o.tensor}}; }
};

/**
 * @brief r^2 R_nl(r) as a sum of functions R_n'l'(r), l' = l or l+-2.
 * @param f function with the factor r^2 (tensor)
 * @param nu oscillator parameter
 * @return [n'] coefficients
 */
std::vector<double> tensor_expansion(const Function& f, double nu);

/// Four numbers at a time. Only used by pointer or as a local variable, never as an argument by value (its ABI depends on the compiler flags)
typedef double Four __attribute__((vector_size(32), aligned(8), may_alias));

inline Four* four(double* p) {
    return reinterpret_cast<Four*>(p);
}
inline const Four* four(const double* p) {
    return reinterpret_cast<const Four*>(p);
}

/// sum[i][e] = sum_j weights[i*stride + j] rows[j][e] for N numbers e of four channels and P points i together; the sums stay in registers
template <int N, int P>
void product_sum(int number, const double* weights, size_t stride, const double* rows, Four* sum) {
    Four a[P * N] = {};
    for (int j = 0; j < number; j++) {
        const Four* x = four(rows + (size_t)j * (N * CHANNELS));
        for (int i = 0; i < P; i++) {
            const double w = weights[i * stride + j];
            for (int e = 0; e < N; e++)
                a[i * N + e] += w * x[e];
        }
    }
    for (int e = 0; e < P * N; e++)
        sum[e] = a[e];
}

/// out[t][e] += sum_j weights[t*stride + j] rows[j][e] for t < points
template <int N, int P>
void add_products(int points, int number, const double* weights, size_t stride, const double* rows, double* out) {
    Four sum[P * N];
    int t = 0;
    for (; t + P <= points; t += P) {
        product_sum<N, P>(number, weights + t * stride, stride, rows, sum);
        for (int e = 0; e < P * N; e++)
            four(out)[t * N + e] += sum[e];
    }
    for (; t < points; t++) {
        product_sum<N, 1>(number, weights + t * stride, stride, rows, sum);
        for (int e = 0; e < N; e++)
            four(out)[t * N + e] += sum[e];
    }
}

/**
 * sum[i][e] = sum_n value[i*stride + n] coefficients[place[n]][e] for N numbers e of four channels and P points i together, so that the sums stay in
 * registers and do not wait for each other.
 */
template <int N, int P>
void radial_sum(int number, const double* value, size_t stride, const double* coefficients, const int* place, Four* sum) {
    Four a[P * N] = {};
    for (int n = 0; n < number; n++) {
        const Four* x = four(coefficients + (size_t)place[n] * (N * CHANNELS));
        for (int i = 0; i < P; i++) {
            const double v = value[i * stride + n];
            for (int e = 0; e < N; e++)
                a[i * N + e] += v * x[e];
        }
    }
    for (int e = 0; e < P * N; e++)
        sum[e] = a[e];
}

/// Two dimensional grid for the coefficients of products of shifted oscillator functions
class Shifted {
public:
    /// @param degree largest number of quanta of a product @param lmax largest angular momentum of a function @param nu oscillator parameter
    Shifted(int degree, int lmax, double nu);

    /// The functions at one shift, before the use of couple() and project()
    struct Values {
        std::vector<double> minus, plus;                     ///< distances |r -+ xi/2|
        std::vector<std::vector<double>> Yminus, Yplus;      ///< harmonics at these points
        std::map<std::array<int, 3>, std::vector<double>> B; ///< angular functions for one projection
        int projection = -1;
    };

    /// @param xi shift @return the harmonics and distances at the nodes
    Values values(double xi) const;

    /// Radial function at the points of one side
    std::vector<double> function(const Function& f, const std::vector<double>& r) const;

    /**
     * @brief Component m of rank K of Y*_la(r - xi/2) Y_lb(r + xi/2): (2K+1) sum over ma-mb = m of (-1)^(la-ma) (la K lb; -ma m mb) Y*_la,ma Y_lb,mb.
     *
     * The matrix elements between states with projections are these components times those of a tensor operator with reduced matrix element 1.
     */
    const std::vector<double>& coupled(Values& v, int la, int lb, int K, int m) const;

    /// Coefficients of f g B in the functions chi_nl Theta_lm (a list from indices(m, ...), the first number of them)
    void project(const std::vector<double>& f, const std::vector<double>& g, const std::vector<double>& B, int m, const std::vector<Index>& list, int number, double* out) const;

private:
    double nu;
    int lmax, stride;
    Nodes radial, angle;
    size_t points;
    std::vector<std::vector<double>> chi; ///< chi_nl at the radial nodes with weight and the factor 2 pi of the azimuth
    std::vector<double> theta;            ///< Theta_lm at the angular nodes with weight, [m][angle][l-m]
};

/**
 * @brief The products of the correlation functions at the two shifted points, for the integral over the relative coordinate rho.
 *
 * u = |rho-xi/2| <= v = |rho+xi/2| are the distances in the two correlation functions for cos = c > 0; c < 0 is the mirror image, u and v interchanged. For
 * given rho the integral over c does not depend on the radial quantum number of the coefficients. It is done in the variable u, 2u du = -rho xi dc, in
 * which the odd powers of a correlation function are smooth; the result has a kink at rho = xi/2 (u = 0 inside the range), where the integral
 * over rho is split.
 */
class CorrelationProducts {
public:
    /// The products at the nodes for one shift
    struct Values {
        std::vector<double> rho, weight;          ///< nodes and weights of the integral over rho
        std::vector<double> cosines;              ///< [rho][angle]
        std::array<std::vector<double>, 2> W;     ///< for even and odd parity of the harmonics in the integral over the angle: [rho][angle][ANGULAR], with weights and 2 pi
    };
    /// @param s correlation functions @param degree largest number of quanta @param refine factor for the numbers of nodes
    CorrelationProducts(const options::Settings& s, int degree, double refine);
    /// @param xi shift @param[out] out the products
    void at(double xi, Values& out) const;
    /// @return number of nodes of the angle
    int angles() const { return v.x.size(); }
    /// @return largest distance in a correlation function
    double range() const { return umax; }

    /**
     * @brief The ANGULAR products of two correlation functions, summed over both orders.
     * @param f central, tensor, spin-isospin function of the bra
     * @param g of the ket
     * @param weight factor for this order
     * @param mirror factor for bra and ket interchanged
     * @param[out] out the products
     */
    static void products(const std::array<double, 3>& f, const std::array<double, 3>& g, double weight, double mirror, double* out);
    /// @param r distance @return central, tensor (divided by r^2), spin-isospin function
    std::array<double, 3> functions(double r) const;

private:
    options::Settings settings;
    double refine, umax;
    Nodes v;
};

/**
 * @brief Adds integrals times strengths to the six columns of a distribution.
 * @param part 0 (even q+b) or 1
 * @param a the ANGULAR integrals
 * @param sum strengths of the slots of this part
 * @param[in,out] column six columns of four channels
 */
inline void add_columns(int part, const double* a, const Four* sum, Four* column) {
    const double mirror = part ? -1. : 1.;
    const Four* mixed = part ? sum : sum + 3; // types (0,1), (0,2), (1,2)
    if (!part) {
        column[0] += a[0] * sum[0];
        column[1] += a[2] * sum[1];
        column[2] += a[4] * sum[2];
    }
    column[1] += mirror * a[1] * mixed[0];
    column[2] += mirror * a[3] * mixed[1];
    column[3] += a[5] * mixed[0];
    column[4] += a[6] * mixed[1];
    column[5] += a[7] * mixed[2];
}

} // namespace shifted
} // namespace lca
#endif // SHIFTED_PRODUCTS_H
