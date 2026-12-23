#ifndef NORM_TB_H
#define NORM_TB_H
#include "operator_virtual.h"
#include <vector>


/**
 * @struct norm_tb_params
 * \brief Structure used by the norm_tb class.
 *
 * @var norm_tb_params::nA
 * \brief Selects correlated pairs with certain qn.
 *
 * -1 if you want all.
 * correlated pairs = pairs on which subject to the correlation operator
 * @var norm_tb_params::lA
 * \brief Selects correlated pairs with certain qn.
 *
 * -1 if you want all.
 * correlated pairs = pairs on which subject to the correlation operator
 * @var norm_tb_params::nB
 * \brief Selects correlated pairs with certain qn.
 *
 * -1 if you want all.
 * correlated pairs = pairs on which subject to the correlation operator
 * @var norm_tb_params::lB
 * \brief Selects correlated pairs with certain qn.
 *
 * -1 if you want all.
 * correlated pairs = pairs on which subject to the correlation operator
 * @var norm_tb_params::S
 * \brief Select tagged pairs with certain qn.
 *
 * tagged pair= pair on wich the norm_tb operator acts
 * @var norm_tb_params::T
 * \brief Select tagged pairs with certain qn.
 *
 * tagged pair= pair on wich the norm_tb operator acts
 */
struct norm_tb_params {
    int nA;
    int lA;
    int nB;
    int lB;
    int S;
    int T;
};

/**
 * \brief calculates the two-nucleon norm
 *
 * See appendix D2 of my thesis for information about the formulas.
 */
class norm_tb : public operator_virtual<norm_tb_params>
{
public:
    /**
     * \brief Constructor.
     *
     * Before you have a renormalization factor for the norm parameter,
     * you will have to calculate a
     *
     * @param nucleus
     * @param s central correlation function, correlations switched on, a and b (default: hard core, all, 45, 25)
     */
    explicit norm_tb(Nucleus* nucleus, const options::Settings& s = options::Settings());
    /**
     * \brief Destructor
     */
    virtual ~norm_tb() {};

    virtual double get_me( Pair* pair, const norm_tb_params& params ) override;
    virtual double get_me_corr_left( Pair* pair, const norm_tb_params& params) override;
    virtual double get_me_corr_right( Pair* pair, const norm_tb_params& params) override;
    virtual double get_me_corr_both( Pair* pair, const norm_tb_params& params) override;

    virtual double get_me_corr_left( Paircoef* pc1, Paircoef* pc2, const norm_tb_params& params, double val= 1) override;
    virtual double get_me_corr_right( Paircoef* pc1, Paircoef* pc2, const norm_tb_params& params, double val= 1) override;
    virtual double get_me_corr_both( Paircoef* pc1, Paircoef* pc2, const norm_tb_params& params, double val= 1) override;

    virtual double get_me_3b_corr_left( Triplet* triplet, const norm_tb_params& params) override;
    virtual double get_me_3b_corr_both( Triplet* triplet, const norm_tb_params& params) override;

    virtual double get_me_3b_corr_left( Tripletcoef* tc1, Tripletcoef* tc2, const norm_tb_params& params, double val= 1) override;
    virtual double get_me_3b_corr_both( Tripletcoef* tc1, Tripletcoef* tc2, const norm_tb_params& params, double val= 1) override;

private:
    static const int POWERS= 11; ///< number of powers of r in the correlation functions

    /// A function sum_i power[i] x^i exp(-exponent x^2) of x = sqrt(nu) r
    struct Function {
        double exponent;           ///< []
        std::vector<double> power; ///< []
    };
    Function linear[CORRELATIONS];                ///< the correlation functions, central with its minus sign: -g_c
    Function product[CORRELATIONS][CORRELATIONS]; ///< their products

    /**
     * @brief Radial integral of two oscillator functions with a correlation function or a product of two.
     * @param nA, lA first oscillator function
     * @param nB, lB second oscillator function
     * @param f the function in between
     * @return [] the integral
     */
    static double radial( int nA, int lA, int nB, int lB, const Function& f );

    /// 3 pairs that can be correlated and 2 measured pairs with one of its nucleons, times 2/(A(A-1))
    double three_body_factor() const { return 3*2*2./A/( A-1 ); }

    /// Two-body matrix element with the correlation operator on one state only
    template <class State> double linear_me( const State& correlated, const State& bare ) const;
    /// Two-body matrix element with the correlation operators on both states
    template <class State> double quadratic_me( const State& a, const State& b ) const;
    /// Three-body matrix element with the correlation operator on A, average over the two orders of a selection with different A and B
    template <class State> double three_linear( const State& a, const State& b, const norm_tb_params& params ) const;
    /// Three-body matrix element with the correlation operators on both states
    template <class State> double three_quadratic( const State& a, const State& b, const norm_tb_params& params ) const;
};


#endif // NORM_H
