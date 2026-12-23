/**
 * @file wavefunctionp.h
 * @brief Oscillator wave functions in momentum space, without and with a correlation function (closed forms).
 */
#ifndef WAVEFUNCTIONP_H
#define WAVEFUNCTIONP_H
#include "options.h"

/**
 * @brief HO parameter and correlation function of one kind of momentum-space wave function.
 *
 * get() returns \f$ \sqrt{2/\pi}\int dr\, r^2 f(r) R_{nl}(r) j_k(pr) \f$ (thesis Eq. C.3) from its closed form (Eq. C.6, C.11). Nothing is
 * interpolated. The values are kept in a table of fixed size per thread, because the sums over pairs ask for the same few many times.
 */
class MapWavefunctionP
{
public:
    /**
     * @brief Constructor.
     * @param f correlation function: lca::no_correlation, min_central_fit_Hard, min_central_fit_VMC, tensor_fit or spinisospin_fit
     * @param nu [fm^-2] HO parameter, options::Settings::nu()
     * @throws lca::Error for any other function (there is no closed form) or if nu is not positive
     */
    MapWavefunctionP( double(*f)(double), double nu );
    /// @return [fm^-2] HO parameter nu
    double getNu() const { return nu; }
    /**
     * @brief Wave function in momentum space, from the table of the thread or calculated. Can be called from parallel regions.
     * @param n HO quantum number n
     * @param l HO quantum number l
     * @param k order of the spherical Bessel function (differs from l by 0, +-2 because of the tensor operator)
     * @param p [fm^-1] momentum
     * @return [fm^{3/2}] value of the integral
     * @throws lca::Error for |k - l| > 2
     */
    double get( int n, int l, int k, double p ) const;
    /// Same as get(), always calculated
    double calculate( int n, int l, int k, double p ) const;

private:
    int kind;  ///< which correlation function (index in the list of the constructor)
    double nu; ///< [fm^-2] HO parameter
};

/**
 * @brief The momentum-space wave functions used by the two-body momentum distributions: without and with each of the correlation functions.
 */
struct WavefunctionP
{
    /**
     * @brief Constructor.
     * @param type central correlation function
     * @param nu [fm^-2] HO parameter
     */
    WavefunctionP( options::Central type, double nu );
    MapWavefunctionP bare;        ///< no correlation function
    MapWavefunctionP central;     ///< central correlation function, including its minus sign: -g_c
    MapWavefunctionP tensor;      ///< tensor correlation function
    MapWavefunctionP spinisospin; ///< spin-isospin correlation function
};

#endif // WAVEFUNCTIONP_H
