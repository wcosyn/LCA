/**
 * @file oscillator_reference.h
 * @brief Approximate removal of the motion of the centre of mass for a mean field that is not an oscillator (manual, section "Center-of-mass motion").
 *
 * For oscillator functions the c.m. of the nucleus is in the state 0s and its motion can be removed exactly. For other functions the wave function does not factorise. The correction is
 * then taken from the oscillator with the same mean square radius. For the pair distributions (tbmd_td), with x the result of the mean field, h and h_int the ones of this oscillator with and without the motion,
 *   x_int = h_int + (x - h) q,
 * where q is the ratio without / with the motion of a positive quantity of the oscillator: the mean field (IPM) for the mean-field columns, the total for all correlated columns. For a
 * column that is q itself this is x q. With a selection of the correlated or measured pair q is still the ratio for all pairs, so selections add up. All values are divided by the norm of their own mean field, and columns that add up still do so afterwards. For an oscillator the result is exact.
 */
#ifndef OSCILLATOR_REFERENCE_H
#define OSCILLATOR_REFERENCE_H

#include "nucleus_iso.h"
#include "options.h"

#include <memory>

namespace lca {

/// The oscillator that gives the correction for the motion of the centre of mass
struct OscillatorReference {
    options::Settings settings;          ///< those of the calculation, with the oscillator mean field and its parameter; cm is false
    std::unique_ptr<NucleusIso> nucleus; ///< the same nucleus with oscillator functions

    /**
     * @brief The oscillator with the same mean square radius of all nucleons without correlations.
     * @param nucleus the nucleus with its mean field
     * @param s settings of the calculation
     */
    OscillatorReference(const NucleusIso& nucleus, const options::Settings& s);

    /// @param cm remove the motion @return the settings with this value of cm
    options::Settings with(bool cm) const;

    /**
     * @brief Whether this correction is the one to use.
     * @param nucleus the nucleus
     * @param s settings
     * @return true if s.cm is set and the nucleus has other functions than those of the oscillator
     */
    static bool needed(const NucleusIso& nucleus, const options::Settings& s) { return s.cm && !nucleus.mean_field().oscillator(); }
    /**
     * @brief The ratio q.
     * @param at_rest value of the oscillator without the motion of the centre of mass
     * @param moving value with it
     * @return at_rest / moving, 1 if one of them is not positive (or too small for a double)
     */
    static double ratio(double at_rest, double moving) { return at_rest > 0. && moving > 0. ? at_rest / moving : 1.; }
    /**
     * @brief A part of a distribution times the ratio of two values of the whole one, without overflow.
     *
     * At large p or r the whole distribution can be a number close to the smallest double, and value / whole overflows if value is the noise of a numerical integral (1e-15 / 1e-323).
     * The part is as small as the whole, so part / whole is calculated first.
     * @param part a part of the distribution, not much larger than whole
     * @param value, whole the ratio
     * @return part value / whole, or part if value or whole is not positive, as with ratio()
     */
    static double scale(double part, double value, double whole) { return value > 0. && whole > 0. ? part / whole * value : part; }
    /**
     * @brief The corrected value.
     * @param value result of the mean field with the motion
     * @param at_rest value of the oscillator without the motion
     * @param moving value of the oscillator with it
     * @param ratio see ratio()
     * @return at_rest + (value - moving) ratio
     */
    static double correct(double value, double at_rest, double moving, double ratio) { return at_rest + (value - moving) * ratio; }
};

} // namespace lca

#endif // OSCILLATOR_REFERENCE_H
