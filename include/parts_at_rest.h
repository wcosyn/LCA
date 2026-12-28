/**
 * @file parts_at_rest.h
 * @brief Momentum distributions and densities relative to the centre of mass for a mean field that is not an oscillator: the whole distribution and its parts (manual, section "Center-of-mass motion").
 */
#ifndef PARTS_AT_REST_H
#define PARTS_AT_REST_H

#include "density_at_rest.h"
#include "nucleus_iso.h"
#include "oscillator_reference.h"

#include <array>
#include <vector>

namespace lca {

/**
 * @brief The correction for the motion of the centre of mass of a part of the one-body momentum distribution or density, such as a correlated term, a selection of pair states or a pair of shells.
 *
 * A part c with integral w is w times the mean field I of its channel (integral 1), plus the rest. The mean field relative to the centre of mass I_int is exact (DensityAtRest). The rest, which has
 * the integral 0, is corrected with the oscillator of OscillatorReference: c_int = w I_int + (h_int - w' H_int) + D, with h, w', H the same quantities of the oscillator.
 * D is (c - w I) - (h - w' H), its Fourier transform multiplied by exp(l/(1+l/2)), l = q^2/(4 A nu) (momentum distribution: nu x^2/(4A)): the factor exp(l) of the oscillator for small q,
 * but bounded, because functions that are not Gaussians would be enhanced without limit. The correction is linear, so parts that add up to the distribution still do so, and the whole mean
 * field is exact. For the oscillator every part is exact. The integral of c_int is w plus the change of the integral of h, which is 0 except for pairs of shells.
 *
 * D changes a function at large p or r by a small part of its maximum. This is far below the correlated terms, but not below the mean field there, so the parts of the mean field have another
 * form: c_int = c I_int/I + (h_int - h H_int/H) + d I_int, the number d from the same integral. It has all the properties above, and a part has the same share in the tail as before.
 */
class PartsAtRest {
public:
    /**
     * @brief Prepares the integrals.
     * @param nucleus the nucleus with its mean field, at least three nucleons
     * @param reference the oscillator with the same radius
     * @param points [fm^-1] momenta or [fm] radii, more points than wanted are added
     * @param space momentum distribution or density
     * @throws lca::Error for A < 3
     */
    PartsAtRest(const NucleusIso& nucleus, const OscillatorReference& reference, const std::vector<double>& points, Space space);

    /// @return the points at which all functions have to be given, ascending
    const std::vector<double>& points() const { return all; }
    /// @param x one of the wanted points @return its index in points()
    std::size_t position(double x) const;
    /// @param values a function at points() @return the integral of x^2 f(x)
    double integral(const std::vector<double>& values) const;

    /// A function and its integral
    struct Part {
        const std::vector<double>& values; ///< at points()
        double integral;                   ///< of x^2 f(x)
    };
    /// The mean field of one channel, for all pair states: in the nucleus and in the oscillator with and without the motion
    struct MeanFields {
        Species species; ///< the measured nucleon
        Part own, moving, at_rest;
    };
    /**
     * @brief The corrected part.
     * @param mean_field the whole mean field of the channel
     * @param own the part, with the functions of the nucleus
     * @param moving the part for the oscillator, with the motion
     * @param at_rest the part for the oscillator, without it
     * @return its values at points()
     */
    std::vector<double> correct(const MeanFields& mean_field, const Part& own, const Part& moving, const std::vector<double>& at_rest) const;
    /**
     * @brief The same for a part of the mean field.
     * @param mean_field the whole mean field of the channel
     * @param sum the sum over the parts of the mean field of the nucleus. It is mean_field.own, except for the small links that are left out in the parts
     * @param own the part, with the functions of the nucleus
     * @param moving the part for the oscillator, with the motion
     * @param at_rest the part for the oscillator, without it
     * @return its values at points()
     */
    std::vector<double> correct_mean_field(const MeanFields& mean_field, const Part& sum, const Part& own, const Part& moving, const Part& at_rest) const;

private:
    std::vector<double> all;
    Nodes rule;                       // part of the points
    std::vector<std::size_t> node;    // position of the nodes of the rule
    std::vector<double> bessel;       // j0(qr) [q][point]
    std::vector<double> factor;       // of the Fourier transform of the change
    std::vector<double> weight;       // of the rule, with a smooth end
    std::array<std::vector<double>, 2> exact; // mean field relative to the centre of mass
};

} // namespace lca

#endif // PARTS_AT_REST_H
