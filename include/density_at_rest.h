/**
 * @file density_at_rest.h
 * @brief The density and the momentum distribution of the nucleons relative to the centre of mass, without correlations and for any mean field (manual, sections "Center-of-mass motion" and "Density relative to the c.o.m.").
 */
#ifndef DENSITY_AT_REST_H
#define DENSITY_AT_REST_H

#include "mean_field.h"
#include "one_body_density.h"
#include "pair_waves.h"

#include <array>
#include <vector>

namespace lca {

/**
 * @brief Form factors and densities of protons and neutrons relative to the centre of mass R of the nucleus, in the Slater determinant of a mean field.
 *
 * F_p(q) = < sum over the protons of exp(i q.(r_i - R)) > is an expectation value of products of one-body operators, exp(-i q.r/A) for every nucleon and exp(i q.r (1-1/A)) for the
 * measured one, so it is a determinant of matrix elements between the occupied states. Nothing is approximated. A partially filled shell is averaged over all choices of its occupied
 * projections. In momentum space r, R and q are replaced by p, P/A and a distance x: n(p) of p - P/A, averaged over P. The second moments are the radii with MeanField::centre_of_mass(); for the oscillator F(q) = exp(q^2/(4 A nu)) times the ordinary form factor.
 */
class DensityAtRest {
public:
    /**
     * @brief Calculates the form factors.
     * @param field the mean field
     * @param A mass number, at least 2
     * @param Z number of protons
     * @param nu [fm^-2] parameter of the oscillator functions (field.nu(), or the one of the settings for the oscillator mean field)
     * @param space density or momentum distribution
     */
    DensityAtRest(const MeanField& field, int A, int Z, double nu, Space space = Space::Coordinate);

    /**
     * @brief The density of a species.
     * @param species protons or neutrons
     * @param r [fm] distance from the centre of mass, or [fm^-1] the momentum
     * @return [fm^-3] (momentum: [fm^3]) normalised to one nucleon, int r^2 rho dr = 1; 0 if there are none. The absolute error is about 1e-14
     */
    double density(Species species, double r) const;
    /// @return [fm^-1] the momenta q of form_factor(), [fm] distances for the momentum distribution
    const std::vector<double>& q() const { return rule.x; }
    /// @param species protons or neutrons @return the form factor per nucleon at q(), 1 for q = 0
    const std::vector<double>& form_factor(Species species) const { return F[int(species)]; }

private:
    Nodes rule;
    std::array<std::vector<double>, 2> F;
};

} // namespace lca

#endif // DENSITY_AT_REST_H
