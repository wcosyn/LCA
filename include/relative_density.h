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
     * @param terms also calculate term()
     * @param measured only measured pairs with this total spin and isospin
     */
    RelativeDensity( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& k, bool three_body, const StateSelection& selection = StateSelection(), bool terms = false,
                     const MeasuredPair& measured = MeasuredPair() );
    /**
     * @brief As the other constructor, with a three-body part that is there already (SpectatorDensity::calculate()).
     * @param nucleus the nucleus
     * @param s the settings
     * @param k [fm^-1] relative momenta, the largest one last
     * @param three the three-body part for pmax = SpectatorDensity::largest_momentum() at least, the same selections and split = terms; null: leave it out
     * @param selection selection of the states of the correlated pair
     * @param terms also calculate term()
     * @param measured selection of the measured pair
     */
    RelativeDensity( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& k, const SpectatorDensity* three, const StateSelection& selection, bool terms, const MeasuredPair& measured );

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

    /// @return the integral of every channel over k, 0 without the three-body part
    const SpectatorDensity::Channels& channel_norms() const { return norms; }

    static constexpr int TERMS = PairTerms::COUNT; ///< terms of the correlated part (PairTerms::names())
    /// @return true if term() was calculated
    bool has_terms() const { return !term_two[0][0].empty(); }
    /**
     * @brief One term of the correlated part; the terms add up to the two-body and to the three-body part. 0 for correlations that are switched off.
     * @param type PP, NN or NP
     * @param term index in PairTerms::names()
     * @param ik index of k
     * @param two_body include the two-body part
     * @return [fm^3], with the three-body part if it was calculated
     */
    double term( PairDensity::Type type, int term, size_t ik, bool two_body = true ) const;

private:
    /// Adds the three-body part @param three it @param terms also per correlation function
    void add_three_body( const SpectatorDensity& three, bool terms );
    std::vector<double> ks;
    std::array<std::array<std::vector<double>, TERMS>, 3> term_two; ///< [pp, nn, np][term][k], two-body part; empty if not asked for
    std::vector<SpectatorDensity::TermChannels> term_three; ///< [k]
    std::array<std::array<std::vector<double>, 2>, 3> pair; ///< [pp, nn, np][part][k]
    std::vector<SpectatorDensity::Channels> spectator; ///< [k]
    SpectatorDensity::Channels norms = {}; ///< integrals of spectator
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
 * @brief The columns of n2(k) of one pair type, see write_relative_density() for their names.
 * @param density the distribution
 * @param three_body the three-body part was calculated
 * @param out which columns (type, two_body, triplets, norm)
 * @return the columns
 * @throws lca::Error if out.type is ALL
 */
PairTable relative_table(const RelativeDensity& density, bool three_body, const PairOutput& out);

/**
 * @brief Writes one pair type to a file: k, the columns mf, corr, 3b, total, with out.triplets 3b[pp+p], ..., and central ... te/si if density has them; the integrals at the end.
 *
 * Without the three-body part its columns are left out, without the two-body part (out.two_body) only those of the three-body part are written.
 * @param file name of the file
 * @param density the distribution
 * @param three_body the three-body part was calculated
 * @param out what is written
 * @param s the settings, for the header
 * @param A mass number
 * @param Z number of protons
 * @throws lca::Error if out.type is ALL or the file cannot be written
 */
void write_relative_density( const std::string& file, const RelativeDensity& density, bool three_body, const PairOutput& out, const options::Settings& s, int A, int Z );

}
#endif
