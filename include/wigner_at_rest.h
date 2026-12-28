/**
 * @file wigner_at_rest.h
 * @brief The Wigner distribution of the nucleons relative to the centre of mass, without correlations and for any mean field (manual, sections "Center-of-mass motion" and "Wigner distribution relative to the c.o.m.").
 */
#ifndef WIGNER_AT_REST_H
#define WIGNER_AT_REST_H

#include "mean_field.h"

#include <array>
#include <cstddef>
#include <vector>

namespace lca {

/**
 * @brief The factor that replaces exp(l) for functions that are not those of the oscillator: exp(l/(1+l/2)).
 * @param l exponent of the oscillator, nu x^2/(4A) or y^2/(4 A nu) @return the same for small l, at most exp(2)
 */
double bounded_factor(double l);

/**
 * @brief Wigner distributions of protons and neutrons in the variables p - P/A and r - R of the Slater determinant of a mean field.
 *
 * The Fourier transform F(x, y) = < sum over the protons of exp(i(x.(p_i - P/A) + y.(r_i - R))) > is an expectation value of a product of one-body operators, exp(-i(x.p + y.r)/A) for every
 * nucleon and exp(i(1-1/A)(x.p + y.r)) for the measured one, so it is a determinant as in DensityAtRest; nothing is approximated. With two directions m_j is not conserved. The operators
 * factorise in Cartesian oscillator functions, with the axis of m_j perpendicular to x and y: the reflection in the plane of x and y then divides the states into two blocks. F is
 * averaged over the angle between x and y, and w follows from an expansion in oscillator functions of x and y. A partially filled shell is averaged over all choices of its occupied projections.
 * The integral over r is the momentum distribution of DensityAtRest, the one over p the density.
 */
class WignerAtRest {
public:
    /**
     * @brief Does the whole calculation.
     * @param field the mean field
     * @param A mass number, at least 2
     * @param Z number of protons
     * @param nu [fm^-2] parameter of the oscillator functions (field.nu(), or the one of the settings for the oscillator mean field)
     * @param p [fm^-1] momenta
     * @param r [fm] positions
     * @param reference_nu [fm^-2] parameter of the oscillator in the factor of bounded()
     * @param refine factor for the numbers of nodes (1: the standard rules; larger to check them)
     * @throws lca::Error for A < 2
     */
    WignerAtRest(const MeanField& field, int A, int Z, double nu, const std::vector<double>& p, const std::vector<double>& r, double reference_nu, double refine = 1.);

    /**
     * @brief The distribution relative to the centre of mass.
     * @param species protons or neutrons
     * @param ip index of the momentum
     * @param ir index of the position
     * @return normalised to one nucleon, int p^2 dp r^2 dr w = 1; 0 if there are none
     */
    double at_rest(Species species, std::size_t ip, std::size_t ir) const { return rest[int(species)][ip * nr + ir]; }
    /**
     * @brief The ordinary distribution, its Fourier transform multiplied by bounded_factor() of x and of y: the operation D of the correction for correlated parts (wigner_iso_ob3).
     * @param species protons or neutrons
     * @param ip index of the momentum
     * @param ir index of the position
     * @return normalised as at_rest()
     */
    double bounded(Species species, std::size_t ip, std::size_t ir) const { return change[int(species)][ip * nr + ir]; }

    /**
     * @brief F(x, y) at one point.
     * @param field the mean field @param A mass number @param Z number of protons @param nu [fm^-2] parameter of the oscillator functions
     * @param x [fm] @param y [fm^-1] the variables @param cosine of the angle between them
     * @return for protons and neutrons, per nucleon
     */
    static std::array<double, 2> form_factor(const MeanField& field, int A, int Z, double nu, double x, double y, double cosine);

private:
    std::size_t nr;
    std::array<std::vector<double>, 2> rest, change;
};

} // namespace lca

#endif // WIGNER_AT_REST_H
