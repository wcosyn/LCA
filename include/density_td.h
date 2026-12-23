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
 * TODO:
 * - optimize: every (k, P) point is a full sum over all pairs (16O: about 0.05 s per point on one core, 10^4 points)
 * - implement 3-body terms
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

    /**
     * \brief Write the distribution to `<outputdir>/dens_td.<T1><T2>.<correlation switches>.<name>[.<settings that are not the default>]`.
     *
     * \param outputdir outputdir
     * \param name name of the nucleus
     * \param grid the values of k and P
     * \throws std::invalid_argument for a grid out of range
     */
    void write( const char* outputdir , const char* name, const options::PairGrid& grid = options::PairGrid() );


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
