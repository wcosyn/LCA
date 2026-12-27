/**
 * @file pair_density.h
 * @brief Two-nucleon momentum distribution n2(k, P, theta) as multipoles in the angle between k and P (manual, section "Angle between the relative and the pair momentum").
 *
 * k = (k1 - k2)/2, P = k1 + k2. The number of pairs per k^2 dk P^2 dP dcos(theta), summed over spin, is
 *   n2(k, P, theta) = 1/2 sum_K n_K(k, P) P_K(cos theta),   K = 0, 2, 4, ...
 * n_0 is n2(k, P), the distribution integrated over the angle. The sum ends: K is at most twice the largest c.m. orbital momentum, the largest relative one
 * and the largest j of the pair states.
 * For an np pair with k = (k_n - k_p)/2, neutron minus proton, there are also odd K (option odd): |k_n|^2 - |k_p|^2 = 2 k P cos(theta), so they tell which of the
 * two nucleons is the faster one. They come from the interference of T = 0 with T = 1 and vanish if protons and neutrons fill the same shells.
 * Mean field and two-body part (the measured pair is the correlated one). The three-body part is in lca::SpectatorDensity (spectator_density.h).
 *
 * With Settings::cm the motion of the nucleus is removed (exact for oscillator functions, A > 2): P is then the pair momentum relative to the nucleus at rest,
 * k does not change (manual, section "Pairs without the motion of the centre of mass").
 *
 * It uses the link strengths projected on the total angular momentum of the pair (lca::ProjectedLinks), like the one-body distributions, for all pair types in one
 * pass. The class density_td does the K = 0 term as a sum over the pairs for every (k, P); it is kept as the reference of the tests.
 */
#ifndef PAIR_DENSITY_H
#define PAIR_DENSITY_H

#include "nucleus_iso.h"
#include "options.h"
#include "relative_selection.h"
#include <array>
#include <string>
#include <vector>

namespace lca {

/// The multipoles n_K(k, P) of one nucleus on a grid
class PairDensity
{
public:
    /// Type of the pair, in the order of names()
    enum Type { ALL, PP, NN, NP };
    /// The parts that are calculated
    enum Part { MF, TWO_BODY };
    /// @return "all", "pp", "nn", "np"
    static const std::vector<std::string>& names();

    /**
     * @brief Calculates the multipoles.
     * @param nucleus the nucleus
     * @param s central correlation function, correlations switched on, a and b (grid and qmax are not used)
     * @param k [fm^-1] relative momenta |k1 - k2|/2
     * @param P [fm^-1] pair momenta |k1 + k2|
     * @param Kmax largest multipole, even unless odd is set; multipoles above largest_multipole() vanish
     * @param selection selection of pair states by n, l, S, T
     * @param odd also the odd multipoles, with k = (k_n - k_p)/2 for np pairs (they vanish for pp and nn); without it the np pairs are averaged over k and -k
     * @param split also the two-body part for K = 0 per correlation function, see term()
     * @param separation [fm] also the part of the pairs with |r1-r2| below this value, see close(); 0: not calculated
     * @throws lca::Error for a negative separation, for a negative Kmax, or an odd one without odd, and for A = 2 without the motion of the centre of mass (s.cm), where P = 0
     */
    PairDensity( const NucleusIso& nucleus, const options::Settings& s, const std::vector<double>& k, const std::vector<double>& P, int Kmax, const StateSelection& selection = StateSelection(), bool odd = false, bool split = false, double separation = 0. );

    /**
     * @brief n_K(k, P), not divided by a norm.
     * @param type pp, nn, np or all pairs
     * @param part mean field or two-body correlated part
     * @param K multipole, 0, 2, ..., Kmax, with has_odd() 0, 1, 2, ..., Kmax
     * @param iP index of P
     * @param ik index of k
     * @return [fm^6]
     */
    double get( Type type, Part part, int K, size_t iP, size_t ik ) const;
    /**
     * @brief n2(k, P, theta) = 1/2 sum_K n_K P_K(cos theta).
     * @param type pp, nn, np or all pairs
     * @param part mean field or two-body correlated part
     * @param costheta cosine of the angle between k and P (with has_odd() and np pairs k = (k_n - k_p)/2)
     * @param iP index of P
     * @param ik index of k
     * @return [fm^6]
     */
    double at_angle( Type type, Part part, double costheta, size_t iP, size_t ik ) const;
    /**
     * @brief The two-body part for K = 0 per correlation function, not divided by a norm; the terms add up to get( type, TWO_BODY, 0, iP, ik ).
     * @param type PP, NN or NP
     * @param term index in PairTerms::names()
     * @param iP index of P
     * @param ik index of k
     * @return [fm^6]
     * @throws lca::Error without split in the constructor
     */
    double term( Type type, int term, size_t iP, size_t ik ) const;
    /**
     * @brief The part of get( type, part, 0, iP, ik ) that comes from pairs with a separation |r1-r2| < separation(): integral of the Wigner distribution of the relative
     *        motion over these separations (lca::close_products()), not divided by a norm. It can be negative, and larger than the sum over all separations.
     * @param type pp, nn, np or all pairs
     * @param part mean field or two-body correlated part
     * @param iP index of P
     * @param ik index of k
     * @return [fm^6]
     * @throws lca::Error without separation in the constructor
     */
    double close( Type type, Part part, size_t iP, size_t ik ) const;
    /// @return the largest separation of the close pairs [fm], 0 if they were not calculated
    double separation() const { return limit; }
    /// @return true if the part of the close pairs was calculated
    bool has_separation() const { return limit > 0.; }
    /// @return true if the terms per correlation function were calculated
    bool has_terms() const { return split; }
    /// @return the relative momenta [fm^-1]
    const std::vector<double>& k() const { return ks; }
    /// @return the pair momenta [fm^-1]
    const std::vector<double>& P() const { return Ps; }
    /// @return the Kmax that was asked for
    int kmax() const { return Kmax; }
    /// @return true if the odd multipoles were calculated
    bool has_odd() const { return step == 1; }
    /**
     * @brief The largest K that does not vanish for reasons of angular momentum.
     * @param nucleus the nucleus
     * @param tensor true if the tensor correlation is on (it raises the relative orbital momentum by 2)
     * @param odd include the odd multipoles of the np pairs
     * @return the multipole
     */
    static int largest_multipole( const NucleusIso& nucleus, bool tensor, bool odd = false );

private:
    size_t index( Part part, int K, size_t iP, size_t ik ) const { return ((size_t( part )*(Kmax/step+1)+K/step)*Ps.size()+iP)*ks.size()+ik; }
    std::vector<double> ks, Ps;
    int Kmax;
    int step; ///< of the multipoles: 1 with the odd ones, otherwise 2
    bool split; ///< with the terms per correlation function
    double limit; ///< largest separation of the close pairs [fm], 0: not calculated
    std::array<std::vector<double>, 3> values; ///< pp, nn, np: [quantity][P][k], mean field and two-body part for every K, then the terms, then the two parts of the close pairs
};

/// The terms of the correlated part per correlation function. It is quadratic in the correlation operator: central, tensor, spin-isospin, and the interference of two of them
struct PairTerms {
    static constexpr int COUNT = 6; ///< number of terms
    /// @return the column names: central, tensor, spiniso, and the interference ce/te, ce/si, te/si
    static const std::array<std::string, COUNT>& names();
};

class SpectatorGrid;

/// What write_pair_density() writes
struct PairOutput {
    PairDensity::Type type = PairDensity::PP; ///< type of the measured pair: PP, NN or NP; the sum of the three is left to the reader (python: lca.add_pairs)
    int Kmax = 0; ///< largest multipole of the columns mf<K>, corr<K>, 3b<K>, even unless odd is set
    bool odd = false; ///< np pairs: also the odd multipoles and k = (k_n - k_p)/2 in the columns at an angle; no effect on the columns of pp and nn
    std::vector<double> angles; ///< [degrees] angles between k and P with columns of their own
    double norm = 1.; ///< everything is divided by this number
    bool normalised = false; ///< for the file name
    bool two_body = true; ///< write mean field and two-body part
    bool triplets = true; ///< also write the three-body part (if there is one) split by correlated pair and spectator (SpectatorChannel)
    bool terms = false; ///< also write the correlated part per correlation function (`tbmd_td`, K = 0)
    double separation = 0.; ///< [fm] also write mf_close, corr_close: the part of pairs with a separation below this value; 0: no
    StateSelection selection; ///< the selection both parts were calculated with, for the file name and the header
    MeasuredPair measured; ///< selection of the measured pair, for the file name and the header
    std::vector<std::string> notes; ///< more lines for the header (the norms, driver::norm_notes)
};

/**
 * @brief Isospin projections of the two nucleons, for the file names.
 * @param type PP, NN or NP
 * @return 1 proton, -1 neutron
 * @throws lca::Error for ALL
 */
std::array<int, 2> pair_projections( PairDensity::Type type );
/**
 * @brief First lines of the files of `tbmd_td` and `tbmd_rel`: provenance, nucleus, settings, selection, out.notes.
 * @param out what is written
 * @param three_body the three-body part is included
 * @param s the settings
 * @param A mass number
 * @param Z number of protons
 * @return the lines
 */
std::string pair_header( const PairOutput& out, bool three_body, const options::Settings& s, int A, int Z );
/**
 * @brief Header lines that explain the columns 3b[correlated pair + spectator].
 * @param split indices of the SpectatorChannel of the columns
 * @return the lines, empty without columns
 */
std::string channel_header( const std::vector<int>& split );
/**
 * @brief Header line that explains the columns central ... te/si.
 * @param two_body they contain the two-body part
 * @param three_body they contain the three-body part
 * @return the line
 */
std::string term_header( bool two_body, bool three_body );

/**
 * @brief Name of the file of `tbmd_td`: `<outputdir>/dens_td.<T1><T2>.<correlation switches>.<name>[.<settings that are not the default>]`.
 *
 * T1, T2: isospin projections of the nucleons, 1 proton, -1 neutron.
 * @param outputdir directory
 * @param name name of the nucleus
 * @param s the settings
 * @param grid the grids of k and P
 * @param out what is written
 * @param three_body the three-body part is included
 * @return the name
 */
std::string pair_density_file( const std::string& outputdir, const std::string& name, const options::Settings& s, const options::PairGrid& grid, const PairOutput& out, bool three_body );

/// The columns of one pair type, as in the files of `tbmd_td` and `tbmd_rel`
struct PairTable {
    std::vector<std::string> columns;        ///< names: mf, corr, 3b, total, ...
    std::vector<std::vector<double>> values; ///< [column][iP*(number of k)+ik], for n2(k) [column][ik]
    /**
     * @brief Integral of a column over k^2 dk P^2 dP on a grid with equal steps (sum over the points).
     * @param column name of the column
     * @param k [fm^-1] relative momenta
     * @param P [fm^-1] pair momenta, empty for n2(k)
     * @return the integral, 0 if there is no such column
     */
    double integral(const std::string& column, const std::vector<double>& k, const std::vector<double>& P = {}) const;
};
/**
 * @brief The columns of n2(k, P) of one pair type, see write_pair_density() for their names and meaning.
 * @param density mean field and two-body part; its kmax() must be at least out.Kmax, and largest_multipole() if angles are asked for; has_odd() as out.odd
 * @param three three-body part on the grid of density with out.Kmax, out.angles and out.odd, or nullptr to leave it out
 * @param out which columns; they are divided by out.norm
 * @return the columns
 * @throws lca::Error if out.type is ALL, or density or three do not have what out asks for
 */
PairTable pair_table(const PairDensity& density, const SpectatorGrid* three, const PairOutput& out);
/**
 * @brief The integrals of the parts, for the end of a file and the screen.
 * @param table the columns
 * @param split the SpectatorChannel of the columns 3b[...]
 * @param k [fm^-1] relative momenta
 * @param P [fm^-1] pair momenta, empty for n2(k)
 * @return the lines
 */
std::string integral_lines(const PairTable& table, const std::vector<int>& split, const std::vector<double>& k, const std::vector<double>& P = {});
/// @param type PP, NN or NP @return the indices of the SpectatorChannel with this measured pair
std::vector<int> spectator_channels(PairDensity::Type type);

/**
 * @brief Writes one pair type to a file: P, k, the columns mf, corr, 3b, total of n2(k, P) (integrated over the angle); for K = 2, 4, ... (np pairs with out.odd: 1, 2, 3, ...) mf<K>, corr<K>, 3b<K>; for
 *        every angle mf@<angle>, corr@<angle>, 3b@<angle>, total@<angle> = n2(k, P, theta); the integrals of n2(k, P) at the end.
 *
 * With out.triplets the columns 3b[pp+p], 3b[np+p], ... (correlated pair + spectator) follow, for K = 0, then 3b<K>[...] and 3b@<angle>[...]; they add up to the 3b columns.
 *
 * With terms the columns central, tensor, spiniso, ce/te, ce/si, te/si come last: the correlated part (corr + 3b, K = 0) per correlation function.
 *
 * With out.separation the columns mf_close, corr_close follow: the part of mf and corr that comes from pairs with |r1-r2| below this value (PairDensity::close()).
 *
 * Without the three-body part its columns are left out, without the two-body part only those of the three-body part are written.
 * @param file name of the file
 * @param density mean field and two-body part; its kmax() must be at least out.Kmax, and largest_multipole() if angles are asked for
 * @param three three-body part on the grid of density with out.Kmax and out.angles, or nullptr to leave it out
 * @param out what is written
 * @param s the settings, for the header
 * @param A mass number
 * @param Z number of protons
 * @throws lca::Error if out.type is ALL, the file cannot be written, or density or three do not have what out asks for
 */
void write_pair_density( const std::string& file, const PairDensity& density, const SpectatorGrid* three, const PairOutput& out, const options::Settings& s, int A, int Z );
/// The same with given columns, e.g. of driver::PairCalculation::table(); density has the grid
void write_pair_density( const std::string& file, const PairTable& table, const PairDensity& density, const SpectatorGrid* three, const PairOutput& out, const options::Settings& s, int A, int Z );

}
#endif
