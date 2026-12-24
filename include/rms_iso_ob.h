#ifndef RMS_ISO_H
#define RMS_ISO_H
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include "nucleus_iso.h"
#include "operator_virtual_iso_ob.h"
#include "relative_selection.h"


/**
 * @brief Class that calculates expectation values of r_1^2 and returns all isospin separated contributions.  Derived from operator_virual_iso_ob.
 * 
 */
class rms_iso_ob : public operator_virtual_iso_ob<lca::RelativeSelection>
{
public:
    /**
     * \brief Constructor from a Settings object: a, b, the central type and the correlation switches (and qmax where the class has it) are taken from it
     * \param nucleus nucleus the operator is evaluated for
     * \param norm normalisation (pair counts) of the isospin channels
     * \param s the settings
     */
    rms_iso_ob(NucleusIso* nucleus, const IsoMatrixElement &norm, const options::Settings& s);

    /**
     * @brief destructor
     * 
     */
    virtual ~rms_iso_ob() {};
    
    //commented in base class
    virtual double get_me( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& link) override;
    virtual double get_me_corr_left( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& link) override;
    virtual double get_me_corr_right( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& link) override;
    virtual double get_me_corr_both( const IsoPaircoef& pcA, const IsoPaircoef& pcB, const lca::RelativeSelection& params, const Isolinkstrength& link) override;
    
    

    double central_pow_norm[11]; ///< array with normalized dimensionless expansion coefficients for central corr function
    double tensor_pow_norm[11]; ///< array with normalized dimensionless expansion coefficients for tensor corr function
    double spinisospin_pow_norm[11]; ///< array with normalized dimensionless expansion coefficients for spin-isospin corr function
    
    static constexpr int POWERS = 160; ///< size of the tables below: largest power of r + 1 (2(n+n')+l+l'+15)
    double exp_c_norm[POWERS]; ///< array with powers (1+B) entering Eq. D.19 PhD Vanhalst for single central
    double exp_t_norm[POWERS]; ///< array with powers (1+B) entering Eq. D.19 PhD Vanhalst for single tensor
    double exp_s_norm[POWERS]; ///< array with powers (1+B) entering Eq. D.19 PhD Vanhalst for single spinisospin
    double exp_cc_norm[POWERS]; ///< array with powers (1+B) entering Eq. D.19 PhD Vanhalst for quadratic central
    double exp_tt_norm[POWERS]; ///< array with powers (1+B) entering Eq. D.19 PhD Vanhalst for quadratic tensor
    double exp_ss_norm[POWERS]; ///< array with powers (1+B) entering Eq. D.19 PhD Vanhalst for quadratic spinisospin
    double exp_ct_norm[POWERS]; ///< array with powers (1+B) entering Eq. D.19 PhD Vanhalst for central+tensor interference
    double exp_cs_norm[POWERS]; ///< array with powers (1+B) entering Eq. D.19 PhD Vanhalst for central+spinisospin interference
    double exp_ts_norm[POWERS]; ///< array with powers (1+B) entering Eq. D.19 PhD Vanhalst for single tensor+spinisospin interference

    /**
     * @brief returns (1+B)^i appearing in Eq D.19 PhD Vanhalst
     * 
     * @param i power
     * @return double [] dimensionless
     */
    double getExp_c(const int i) const;
    double getExp_t(const int i) const;
    double getExp_s(const int i) const;
    double getExp_cc(const int i) const;
    double getExp_tt(const int i) const;
    double getExp_ss(const int i) const;
    double getExp_ct(const int i) const;
    double getExp_cs(const int i) const;
    double getExp_ts(const int i) const;

protected:
    /// The operator is scalar in the pair states (see the base class): the sums over the projections are done first
    virtual bool projects_on_J() const override { return true; }
    /// <r^2>/A
    virtual bool one_nucleon( const lca::MeanField::Expansion& c, int l, double& value ) const override
    {
        value= lca::mean_square( c, l, -1 )/nu/A;
        return true;
    }
    /// <NA L|R^2|NB L>, in units of 1/nu
    virtual double centre_scalar( int NA, int NB, int L ) const override
    {
        const int N = std::max( NA, NB );
        return NA == NB? 2*NA+L+1.5 : std::abs( NA-NB ) == 1? -std::sqrt( N*( N+L+0.5 ) ) : 0.;
    }
    /// Radial part of R, in units of nu^-1/2: <N L|R|N L+1> = sqrt(N+L+3/2), <N L|R|N-1 L+1> = -sqrt(N)
    virtual double centre_vector( int NA, int LA, int NB, int LB ) const override
    {
        if( LA > LB ) return centre_vector( NB, LB, NA, LA );
        return LB != LA+1? 0. : NA == NB? std::sqrt( NA+LA+1.5 ) : NB == NA-1? -std::sqrt( double( NA ) ) : 0.;
    }
};

#endif // RMS_ISO_H
