#ifndef DENS_TD_H
#define DENS_TD_H
#include "operator_virtual.h"
#include "wavefunctionp.h"



/**
 * @struct dens_td_params
 * \brief Structure used by the density_td class
 *
 *
 * @var density_td_params::k
 * \brief relative momentum of nucleon pairs
 * @var density_td_params::P
 * \brief center-of-mass momentum of nucleon pairs
 */
struct dens_td_params {
    double k;
    double P;
};

/**
 * \brief Calculates the two-dimensional two-nucleon momentum distribution \f$ n_2(k_{12}, P_{12}) \f$
 *
 * Mean field and two-body part as a sum over all pairs for every (k, P). Slow: `tbmd_td` uses lca::PairDensity, which has this as its K = 0 term and is
 * tested against it (`test_pair_density`).
 */

class density_td : public operator_virtual<dens_td_params>
{
public:
    /**
     * \brief Constructor.
     *
     * \param nucleus
     * @param s central correlation function, correlations switched on, a and b (default: hard core, all, 45, 25)
     * \param norm the distribution is divided by it, see driver::pair_norm()
     */
    explicit density_td(Nucleus* nucleus, const options::Settings& s = options::Settings(), double norm=1);

    /**
     * \brief Destructor
     */
    virtual ~density_td() {};

    virtual double get_me( Pair* pair, const dens_td_params& params ) override;

    virtual double get_me_corr_left( Pair* pair, const dens_td_params& params) override;
    virtual double get_me_corr_right( Pair* pair, const dens_td_params& params) override;
    virtual double get_me_corr_both( Pair* pair, const dens_td_params& params) override;

    virtual double get_me_corr_left( Paircoef* pc1, Paircoef* pc2, const dens_td_params& params, double val= 1) override;
    virtual double get_me_corr_right( Paircoef* pc1, Paircoef* pc2, const dens_td_params& params, double val= 1) override;
    virtual double get_me_corr_both( Paircoef* pc1, Paircoef* pc2, const dens_td_params& params, double val= 1) override;

    virtual double get_me_3b_corr_left( Triplet* triplet, const dens_td_params& params) override;
    virtual double get_me_3b_corr_both( Triplet* triplet, const dens_td_params& params) override;

    virtual double get_me_3b_corr_left( Tripletcoef* tc1, Tripletcoef* tc2, const dens_td_params& params, double val= 1) override;
//  virtual double get_me_3b_corr_right( Tripletcoef* tc1, Tripletcoef* tc2, const dens_td_params& params, double val= 1);
    virtual double get_me_3b_corr_both( Tripletcoef* tc1, Tripletcoef* tc2, const dens_td_params& params, double val= 1) override;

private:
    WavefunctionP wf; ///< wave functions in momentum space for the settings
};
#endif // DENS_TD_H
