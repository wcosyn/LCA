#ifndef KINE_OB_H
#define KINE_OB_H
#include "nucleus.h"
#include "operator_virtual_ob.h"


/*
 * DEPRECATED Class that calculates the one-body kinetic energy
 * Isn't updated any more because it is not usefull to calculate the
 * kinetic energy above 4.5 fm^-1 (relativistic region in a non-relativistic approach)
 * The kinetic energy up to 4.5 can be easier calculated by integrating
 * the one-nucleon momentum distribution.
 * This kinetic energy class did the full integral up to k = \inf.
 * This can be done analytically.
 * I think it is worth it to still update this class.
 * Deprecated because it doesn't contain the virtual function with
 * Paircoef* arguments
 * Central, tensor and spin-isospin correlations are implemented (spin-isospin added later, validated against the
 * momentum distribution, see test/test_kinenergy.cpp). The isospin flag switches the spin-isospin correlation on.
 * Pair-based (legacy non-iso) only: no per-isospin-channel (pp/nn/np) result.
 * Units: results are in hbar^2/(2m) fm^-2, multiply by 20.7498 MeV fm^2 for MeV.
 */
class kinenergy_ob : public operator_virtual_ob
{
public:
    kinenergy_ob(Nucleus* nucleus, bool central= true, bool tensor=true, bool isospin=true, double norm= 1);
    virtual ~kinenergy_ob() {};
    /*
     * The parameters is an integer.
     * int E >=0: select in the correlated part, the pairs subjected
     * by the correlated operator with qn 2n+l=E.
     * in get_me_corr_left is this only the left pair (qn n1l1)
     * in get_me_corr_right is this only the right pair (qn n2l2) in
     * get_me_corr_both is this both pairs (qn n1l1 and n2l2) + 0.5 when only
     * one pair (left or right) has E= 2n+l
     * E= -1: select protons
     * E= -2: select neutrons
     */
    virtual double get_me( Pair* pair, void* params) override;
    virtual double get_me_corr_left( Pair* pair, void* params) override;
    virtual double get_me_corr_right( Pair* pair, void* params) override;
    virtual double get_me_corr_both( Pair* pair, void* params) override;

    /// Coef-based (Paircoef) versions are NOT implemented for the kinetic energy: they abort with an error.
    /// Use the pair-based sums sum_me_pairs() / sum_me_corr_pairs() (needed only to make the class concrete).
    virtual double get_me( Paircoef* pc1, Paircoef* pc2, void* params, double val= 1) override;
    virtual double get_me_corr_left( Paircoef* pc1, Paircoef* pc2, void* params, double val= 1) override;
    virtual double get_me_corr_both( Paircoef* pc1, Paircoef* pc2, void* params, double val= 1) override;
    virtual double get_me_corr_right( Paircoef* pc1, Paircoef* pc2, void* params, double val= 1) override;


};

#endif // KINE_OB_H
