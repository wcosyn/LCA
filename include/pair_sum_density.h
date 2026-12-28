#ifndef PAIR_SUM_DENSITY_H
#define PAIR_SUM_DENSITY_H
#include "operator_virtual.h"
#include "wavefunctionp.h"

namespace lca {

/**
 * @struct PairSumParams
 * \brief Structure used by the PairSumDensity class
 *
 *
 * @var PairSumParams::k
 * \brief relative momentum of nucleon pairs
 * @var PairSumParams::P
 * \brief center-of-mass momentum of nucleon pairs
 */
struct PairSumParams {
    double k;
    double P;
};

/**
 * \brief Calculates the two-dimensional two-nucleon momentum distribution \f$ n_2(k_{12}, P_{12}) \f$
 *
 * Mean field and two-body part as a sum over all pairs for every (k, P). Slow: `tbmd_td` uses lca::PairDensity, which has this as its K = 0 term and is
 * tested against it (`test_pair_density`). Until December 2026 the class was called `density_td`.
 */

class PairSumDensity : public operator_virtual<PairSumParams>
{
public:
    /**
     * \brief Constructor.
     *
     * \param nucleus
     * @param s central correlation function, correlations switched on, a and b (default: hard core, all, 45, 25)
     * \param norm the distribution is divided by it, see driver::pair_norm()
     */
    explicit PairSumDensity(Nucleus* nucleus, const options::Settings& s = options::Settings(), double norm=1);

    /**
     * \brief Destructor
     */
    virtual ~PairSumDensity() {};

    virtual double get_me( Pair* pair, const PairSumParams& params ) override;

    virtual double get_me_corr_left( Pair* pair, const PairSumParams& params) override;
    virtual double get_me_corr_right( Pair* pair, const PairSumParams& params) override;
    virtual double get_me_corr_both( Pair* pair, const PairSumParams& params) override;

    virtual double get_me_corr_left( Paircoef* pc1, Paircoef* pc2, const PairSumParams& params, double val= 1) override;
    virtual double get_me_corr_right( Paircoef* pc1, Paircoef* pc2, const PairSumParams& params, double val= 1) override;
    virtual double get_me_corr_both( Paircoef* pc1, Paircoef* pc2, const PairSumParams& params, double val= 1) override;

    virtual double get_me_3b_corr_left( Triplet* triplet, const PairSumParams& params) override;
    virtual double get_me_3b_corr_both( Triplet* triplet, const PairSumParams& params) override;

    virtual double get_me_3b_corr_left( Tripletcoef* tc1, Tripletcoef* tc2, const PairSumParams& params, double val= 1) override;
//  virtual double get_me_3b_corr_right( Tripletcoef* tc1, Tripletcoef* tc2, const PairSumParams& params, double val= 1);
    virtual double get_me_3b_corr_both( Tripletcoef* tc1, Tripletcoef* tc2, const PairSumParams& params, double val= 1) override;

private:
    WavefunctionP wf; ///< wave functions in momentum space for the settings

    /// @return [fm^3] product of the c.m. wave functions (NA, L) and (NB, L) at P
    double com( int NA, int NB, int L, double P ) const;
    /// @return [fm^6] matrix element with the correlation operator on one state only
    template <class State> double linear( const State& correlated, const State& bare, const PairSumParams& params ) const;
    /// @return [fm^6] matrix element with the correlation operators on both states
    template <class State> double quadratic( const State& a, const State& b, const PairSumParams& params ) const;
};

} // namespace lca

#endif // PAIR_SUM_DENSITY_H
