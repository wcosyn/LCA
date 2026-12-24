#ifndef DENS_REL_H
#define DENS_REL_H
#include "operator_virtual.h"
#include "density_rel_integrand2.h"
#include "wavefunctionp.h"
#include <array>
#include <vector>



/**
 * @struct dens_rel_params
 * \brief Structure used by the density_rel class
 *
 * Select correlated pairs ( = pairs subject to the correlation operator) with
 * certain quantum numbers nAlA, nBlB And selected tagged pairs (= pairs on
 * which the norm_tb operators acts) with quantum numbers S and T
 *
 * @var density_rel_params::k
 * \brief relative momentum of nucleon pairs
 * @var density_rel_params::nA
 * \brief Selects correlated pairs (= pairs subject to the correlation
 * operator) with certain qn. -1 if you want all pairs.
 * @var density_rel_params::lA
 * \brief Selects correlated pairs (= pairs subject to the correlation
 * operator) with certain qn. -1 if you want all pairs.
 * @var density_rel_params::nB
 * \brief Selects correlated pairs (= pairs subject to the correlation
 * operator) with certain qn. -1 if you want all pairs.
 * @var density_rel_params::lB
 * \brief Selects correlated pairs (= pairs subject to the correlation
 * operator) with certain qn. -1 if you want all pairs.
 * @var density_rel_params::S
 * \brief Selects tagged pairs (= pairs on which tb operator acts) with
 * certain qn number.
 * @var density_rel_params::T
 * \brief Selects tagged pairs (= pairs on which tb operator acts) with
 * certain qn number.
 * @var density_rel_params::ic
 * \brief integral for system with one pair correlated by central correlation
 * @var density_rel_params::it
 * \brief integral for system with one pair correlated by tensor correlation
 * @var density_rel_params::is
 * \brief integral for system with one pair correlated by spin-isospin correlation
 * @var density_rel_params::icc
 * \brief integral for system with both pairs correlated by central correlation
 * @var density_rel_params::itt
 * \brief integral for system with both pairs correlated by tensor correlation
 * @var density_rel_params::iss
 * \brief integral for system with both pairs correlated by spin-isospin correlation
 * @var density_rel_params::ict
 * \brief integral for system with one pair correlated by central and one by tensor correlation.
 * @var density_rel_params::ist
 * \brief integral for system with one pair correlated by spin-isospin and one by tensor correlation.
 * @var density_rel_params::its
 * \brief integral for system with one pair correlated by tensor and one by spin-isospin correlation.
 */
struct dens_rel_params {
    double k;
    int nA;
    int lA;
    int nB;
    int lB;
    int S;
    int T;
    density_rel_integrand2* ic;
    density_rel_integrand2* it;
    density_rel_integrand2* is;
    density_rel_integrand2* icc;
    density_rel_integrand2* ict;
    density_rel_integrand2* ics;
    density_rel_integrand2* itt;
    density_rel_integrand2* its;
    density_rel_integrand2* iss;
};

/**
 * \brief Calculates the relative two-nucleon momentum distribution \f$ n_2(k_{12}) \f$
 *
 * See appendix D4 of my thesis for information about the formulas
 */
class density_rel : public operator_virtual<dens_rel_params>
{
public:

    /**
     * \brief Constructor.
     *
     * \param nucleus
     * @param s central correlation function, correlations switched on, a and b, largest multipole qmax of the three-body part, grid of k
     * \param norm the distribution is divided by it, see driver::pair_norm()
     */
    explicit density_rel(Nucleus* nucleus, const options::Settings& s, double norm=1 );
    static constexpr int QMAX = 10; ///< largest multipole q of the three-body part that the driver uses if none is given
    static constexpr double K_LIMIT = 10.; ///< [fm^-1] largest k: the integrals chi are needed at 2k, their rule was checked up to 20 fm^-1
    /**
     * \brief Destructor
     */
    virtual ~density_rel() {};

    /**
     * \brief Write the distribution to `<outputdir>/dens_rel.<T1><T2>.<correlation switches>.<name>.<nA><lA><nB><lB>.<S><T>[.<settings that are not the default>]`.
     *
     * REMARK different pairs: na, la, nb, lb select qn of correlated pairs,
     * S, T selects qn of tagged pairs
     *
     * \param outputdir outputdir
     * \param name name of the nucleus
     * \param nA, lA, nB, lB Selects correlated pairs with certain qn. -1 if you want all
     * \param  S Selects tagged pairs with certain qn. -1 if you want all
     * \param  T Selects tagged pairs with certain qn. -1 if you want all
     * \param intmf return integral over mf part
     * \param int2b return integral over 2-body part
     * \param int3b return integral over 3-body part
     * \param two_body calculate the mean field and the two-body part (otherwise 0 in the file)
     * \param three_body calculate the three-body part (otherwise 0 in the file); it takes most of the time
     * \throws lca::Error for a grid beyond K_LIMIT
     */
    void write(const char* outputdir, const char* name, int nA, int lA, int nB, int lB, int S, int T, double* intmf = nullptr, double* int2b = nullptr, double* int3b = nullptr, bool two_body = true, bool three_body = true);

    virtual double get_me( Pair* pair, const dens_rel_params& params ) override;
    virtual double get_me_corr_left( Pair* pair, const dens_rel_params& params) override;
    virtual double get_me_corr_right( Pair* pair, const dens_rel_params& params) override;
    virtual double get_me_corr_both( Pair* pair, const dens_rel_params& params) override;

    virtual double get_me_corr_left( Paircoef* pc1, Paircoef* pc2, const dens_rel_params& params, double val= 1) override;
    virtual double get_me_corr_right( Paircoef* pc1, Paircoef* pc2, const dens_rel_params& params, double val= 1) override;
    virtual double get_me_corr_both( Paircoef* pc1, Paircoef* pc2, const dens_rel_params& params, double val= 1) override;

    virtual double get_me_3b_corr_left( Triplet* triplet, const dens_rel_params& params) override;
    virtual double get_me_3b_corr_both( Triplet* triplet, const dens_rel_params& params) override;

    virtual double get_me_3b_corr_left( Tripletcoef* tc1, Tripletcoef* tc2, const dens_rel_params& params, double val= 1) override;
    virtual double get_me_3b_corr_both( Tripletcoef* tc1, Tripletcoef* tc2, const dens_rel_params& params, double val= 1) override;


private:
    int qmax; ///< largest multipole q of the three-body part
    WavefunctionP wf; ///< wave functions in momentum space for the settings

    /// Two-body matrix element at the momentum p with the correlation operator on one state only
    template <class State> double linear( const State& correlated, const State& bare, double p ) const;
    /// Two-body matrix element at the momentum p with the correlation operators on both states
    template <class State> double quadratic( const State& a, const State& b, double p ) const;

    /// @return matrix elements of the three correlation operators between the state of the pair (1,2) and the partial wave lp (0 if switched off)
    template <class State> std::array<double, 3> operators( const State& s, int lp ) const;
    /// @return the partial waves of the pair (1,2) after the correlation operators that are switched on
    template <class State> std::vector<int> partial_waves( const State& s ) const;
    /**
     * @brief Three-body part for two states: sum over the multipoles of the plane wave and the orders of the Bessel functions.
     *
     * @param a, b states of the triplet
     * @param S spin of the measured pair, -1: all
     * @param val strength of the two states
     * @param partial_waves orbital momenta {lpA, lpB} of the pair (1,2) in A and B after the correlation operators
     * @param add_term `void( int lpA, int lpB, const Orders&, double value )`, called for every term that does not vanish
     */
    template <class State, class Partial, class Add>
    void sum_multipoles( const State& a, const State& b, int S, double val, const Partial& partial_waves, const Add& add_term ) const;
    /// Add the terms with the correlation operator on A to the integrals ic, it, is of the parameters
    template <class State> void three_linear( const State& a, const State& b, const dens_rel_params& params, double val ) const;
    /// Add the terms with the correlation operators on both states to the integrals icc ... iss of the parameters
    template <class State> void three_quadratic( const State& a, const State& b, const dens_rel_params& params, double val ) const;
};
#endif // DENS_REL_H
