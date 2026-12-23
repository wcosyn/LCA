/**
 * @file wavefunctionp.h
 * @brief Oscillator wave functions in momentum space, without and with a correlation function (closed forms).
 */
#ifndef WAVEFUNCTIONP_H
#define WAVEFUNCTIONP_H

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
     * @brief Constructor; A and nu are unset until setA() is called.
     * @param f correlation function: lca::no_correlation, min_central_fit_Hard, min_central_fit_VMC, tensor_fit or spinisospin_fit
     * @throws lca::Error for any other function (there is no closed form)
     */
    explicit MapWavefunctionP( double(*f)(double) );
    /**
     * @brief Set the nucleus and with it the HO parameter nu = 938 hbar_omega / 197.327^2, hbar_omega = a A^(-1/3) - b A^(-2/3).
     *
     * Serial use only (not while other threads call get()).
     * @param A mass number
     * @param a [MeV] coefficient of A^(-1/3), e.g. 45
     * @param b [MeV] coefficient of A^(-2/3), e.g. 25
     * @throws lca::Error if A is not positive
     */
    void setA( int A, double a, double b );
    /// @return [fm^-2] HO parameter nu
    double getNu() const { return nu; }
    /**
     * @brief Wave function in momentum space, from the table of the thread or calculated. Can be called from parallel regions.
     * @param n HO quantum number n
     * @param l HO quantum number l
     * @param k order of the spherical Bessel function (differs from l by 0, +-2 because of the tensor operator)
     * @param p [fm^-1] momentum
     * @return [fm^{3/2}] value of the integral
     * @throws lca::Error before setA() and for |k - l| > 2
     */
    double get( int n, int l, int k, double p ) const;
    /// Same as get(), always calculated
    double calculate( int n, int l, int k, double p ) const;

private:
    int kind;  ///< which correlation function (index in the list of the constructor)
    int A;     ///< mass number, 0 before setA()
    double nu; ///< [fm^-2] HO parameter
};

/**
 * @brief The momentum-space wave functions used by the two-body momentum distributions, for the standard correlation functions.
 *
 * Call MapWavefunctionP::setA for the maps first (driver::setup_wavefunctions). All functions have the arguments of MapWavefunctionP::get.
 */
class WavefunctionP
{
public:
    static MapWavefunctionP mapwfp;             ///< no correlation function
    static MapWavefunctionP mapwfcentralp_Hard; ///< hard central correlation function
    static MapWavefunctionP mapwfcentralp_VMC;  ///< soft central correlation function
    static MapWavefunctionP mapwftensorp;       ///< tensor correlation function
    static MapWavefunctionP mapwfspinisospinp;  ///< spin-isospin correlation function

    /// Without correlation function
    static double wf_p( int n, int l, int k, double p ) { return mapwfp.get( n, l, k, p ); }
    /// Hard central correlation function (including its minus sign: -g_c)
    static double wf_central_Hard_p( int n, int l, int k, double p ) { return mapwfcentralp_Hard.get( n, l, k, p ); }
    /// Soft (VMC) central correlation function (including its minus sign: -g_c)
    static double wf_central_VMC_p( int n, int l, int k, double p ) { return mapwfcentralp_VMC.get( n, l, k, p ); }
    /// Tensor correlation function
    static double wf_tensor_p( int n, int l, int k, double p ) { return mapwftensorp.get( n, l, k, p ); }
    /// Spin-isospin correlation function
    static double wf_spinisospin_p( int n, int l, int k, double p ) { return mapwfspinisospinp.get( n, l, k, p ); }
};

#endif // WAVEFUNCTIONP_H
