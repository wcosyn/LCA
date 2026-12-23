/**
 * @file relative_density.h
 * @brief Relative two-nucleon momentum distribution n2(k): n2(k, P, theta) of lca::PairDensity and lca::SpectatorDensity integrated over P and the angle.
 *
 * k = |k1 - k2|/2; pairs per k^2 dk, per type of the measured pair. The former calculation with three-nucleon states (density_rel) is the reference of the tests.
 */
#ifndef RELATIVE_DENSITY_H
#define RELATIVE_DENSITY_H

#include "nucleus_iso.h"
#include "options.h"
#include "pair_density.h"
#include "relative_selection.h"
#include "spectator_density.h"
#include <array>
#include <string>
#include <vector>

namespace lca {

/// The parts of n2(k) of one nucleus on a grid
class RelativeDensity
{
public:
    /**
     * @brief Calculates the distribution.
     * @param nucleus the nucleus
     * @param s central correlation function, correlations switched on, a and b
     * @param k [fm^-1] relative momenta, the largest one last
     * @param three_body calculate the three-body part
     * @param selection selection of the states of the correlated pair by n, l, S, T
     */
    RelativeDensity( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& k, bool three_body, const StateSelection& selection = StateSelection() );

    /// @return the relative momenta [fm^-1]
    const std::vector<double>& k() const { return ks; }
    /**
     * @brief Mean field or two-body part, not divided by a norm.
     * @param type pp, nn, np or all pairs
     * @param part mean field or two-body correlated part
     * @param ik index of k
     * @return [fm^3]
     */
    double get( PairDensity::Type type, PairDensity::Part part, size_t ik ) const;
    /**
     * @brief Three-body part, not divided by a norm.
     * @param type pp, nn, np or all pairs
     * @param ik index of k
     * @return [fm^3], 0 if it was not calculated
     */
    double three_body( PairDensity::Type type, size_t ik ) const;
    /// @param ik index of k @return the three-body part per correlated pair and spectator [fm^3]
    const SpectatorDensity::Channels& channels( size_t ik ) const { return spectator.at( ik ); }

private:
    std::vector<double> ks;
    std::array<std::array<std::vector<double>, 2>, 3> pair; ///< [pp, nn, np][part][k]
    std::vector<SpectatorDensity::Channels> spectator; ///< [k]
};

/// Correlated part (two-body and three-body) per pair of correlation functions: central, tensor, spin-isospin, and the interference central-tensor, central-spin-isospin, tensor-spin-isospin
class CorrelationTerms
{
public:
    static constexpr int COUNT = 6; ///< number of terms
    /// @return the column names: central, tensor, spiniso, ce/te, ce/si, te/si
    static const std::array<std::string, COUNT>& names();
    /**
     * @brief Calculates the terms from distributions with one or two correlation functions. The correlated parts are quadratic in the correlation operator, so the terms add up to them.
     * @param nucleus the nucleus
     * @param s the settings; the terms of correlations that are switched off are 0
     * @param k [fm^-1] relative momenta
     * @param two_body include the two-body part
     * @param three_body include the three-body part
     * @param selection selection of the states of the correlated pair
     */
    CorrelationTerms( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& k, bool two_body, bool three_body, const StateSelection& selection = StateSelection() );
    /// @param type PP, NN or NP @param term index in names() @param ik index of k @return [fm^3], not divided by a norm
    double get( PairDensity::Type type, int term, size_t ik ) const { return values[type-PairDensity::PP][term].at( ik ); }

private:
    std::array<std::array<std::vector<double>, COUNT>, 3> values; ///< [pp, nn, np][term][k]
};

/**
 * @brief Name of the file of `tbmd_rel`: `<outputdir>/dens_rel.<T1><T2>.<correlation switches>.<name>[.<settings that are not the default>]`.
 * @param outputdir directory
 * @param name name of the nucleus
 * @param s the settings with the grid of k
 * @param out what is written (Kmax and angles are not used)
 * @param three_body the three-body part is included
 * @param terms the columns per correlation function are included
 * @return the name
 */
std::string relative_density_file( const std::string& outputdir, const std::string& name, const options::Settings& s, const PairOutput& out, bool three_body, bool terms );

/**
 * @brief Writes one pair type to a file: k, the columns mf, corr, 3b, total, with out.triplets 3b[pp+p], ..., and with terms central ... te/si; the integrals at the end.
 *
 * Without the three-body part its columns are left out, without the two-body part (out.two_body) only those of the three-body part are written.
 * @param file name of the file
 * @param density the distribution
 * @param three_body the three-body part was calculated
 * @param terms columns per correlation function, or nullptr
 * @param out what is written
 * @param s the settings, for the header
 * @param A mass number
 * @param Z number of protons
 * @throws lca::Error if out.type is ALL or the file cannot be written
 */
void write_relative_density( const std::string& file, const RelativeDensity& density, bool three_body, const CorrelationTerms* terms, const PairOutput& out, const options::Settings& s, int A, int Z );

}
#endif
