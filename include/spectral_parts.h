#ifndef SPECTRAL_PARTS_H
#define SPECTRAL_PARTS_H

#include "distribution_iso_ob.h"
#include "isomatrixelement.h"
#include "nucleus_iso.h"
#include "options.h"
#include "two_hole_density.h"

#include <vector>

/**
 * @file spectral_parts.h
 * @brief One-hole and two-hole parts of the momentum distribution without the motion of the centre of mass, for a mean field that is not an oscillator (manual, app:sf_wscm).
 */

namespace lca {

/**
 * @brief The parts of the spectral function relative to the centre of mass, for functions that are not those of the oscillator.
 *
 * With kappa = p - P/A and rho = r - R(A-1) the density matrix of one nucleon relative to the A-1 others is an expectation value of determinants. Its natural occupations are those of the
 * oscillator to 0.3%, so the strength that goes from one shell to another is taken from the oscillator with the same mean square radius (OscillatorReference). For one channel:
 *  - mean field: c_h t^(-3/2) R_h(p/sqrt(t))^2, t = 1-1/A, with the numbers c_h of the oscillator and the functions R_h of the mean field, times the factor (the same for all shells) that
 *    makes the sum the exact distribution of DensityAtRest;
 *  - correlated part x of a hole or of two holes: h_int + (x - h) q, with h and h_int the same part of the oscillator with and without the motion and q the ratio of the sums over all
 *    parts of the oscillator (one hole: the complete n(p); two holes: the sum over the pairs of shells at p, q);
 *  - everything times the factor that makes the sum the momentum distribution of `obmd`.
 * For oscillator functions nothing is approximated.
 *
 * @param nucleus the nucleus with its mean field, at least three nucleons
 * @param s settings, with cm
 * @param norms norm of every channel
 * @param p [fm^-1] momenta of the measured nucleon
 * @param q [fm^-1] momenta of the second nucleon, multiples of 0.1 from 0 on
 * @param complete the momentum distribution at p, density_iso_ob3::compute() with the same settings
 * @return the parts as TwoHoleDensity::parts(). The one-hole parts of a channel are all in its first entry, with the correlated part in OneHole::linear and partner -1
 */
std::vector<TwoHolePart> spectral_parts_at_rest(const NucleusIso& nucleus, const options::Settings& s, const IsoMatrixElement& norms, const std::vector<double>& p, const std::vector<double>& q,
                                                const ObDistribution& complete);

} // namespace lca
#endif // SPECTRAL_PARTS_H
