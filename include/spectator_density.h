/**
 * @file spectator_density.h
 * @brief Three-body part of the two-nucleon momentum distribution n2(k, P, theta) (manual, section "Three-body part: correlated pair and spectator").
 *
 * The measured pair shares one nucleon with the correlated pair. No three-nucleon states are used: nucleons 1 and 2 are the correlated pair, 3 is the
 * spectator, and 2 and 3 are measured. For nucleon 2 with momentum p2 and nucleon 3 with momentum p3
 *   n(p2, p3) = sum_lambda P_lambda(cos theta_23) sum_{alpha gamma} F^lambda_{alpha gamma}(p2) R_alpha(p3) R_gamma(p3) ,
 * with the oscillator functions R of the occupied shells. F contains the direct term (lambda = 0, alpha = gamma) and the exchange terms. The momenta
 * follow from k = (p2 - p3)/2 and P = p2 + p3.
 *
 * With Settings::cm the motion of the nucleus is removed (oscillator functions only, exact). The distribution has the same form then, with p2 + p3/(A-1) instead of p2
 * and spectator functions with nu (1-1/A) (manual, section "Pairs without the motion of the centre of mass"). n2(k) and the norms do not change.
 */
#ifndef SPECTATOR_DENSITY_H
#define SPECTATOR_DENSITY_H

#include "nucleus_iso.h"
#include "options.h"
#include "pair_density.h"
#include <array>
#include <string>
#include <vector>

namespace lca {

struct Nodes; // pair_waves.h

/**
 * @brief The charges of the three nucleons of the three-body part: 1 and 2 are the correlated pair (at the measurement), 3 is the spectator, 2 and 3 are measured.
 *
 * The three charges give the type of the measured pair (2, 3), of the correlated pair (1, 2) and the triplet, e.g. measured pp: correlated pp + p (ppp) or correlated np + p (ppn).
 */
struct SpectatorChannel {
    static constexpr int COUNT = 8; ///< number of channels
    int partner; ///< charge of nucleon 1: 0 proton, 1 neutron
    int measured; ///< charge of nucleon 2
    int spectator; ///< charge of nucleon 3

    /// @param i index 0 ... COUNT-1 @return the channel
    static SpectatorChannel at( int i ) { return { i & 1, i >> 1 & 1, i >> 2 }; }
    /// @return the index, at( index() ) is this channel
    int index() const { return partner+2*measured+4*spectator; }
    /// @return type of the measured pair: 0 pp, 1 nn, 2 np
    int type() const { return measured == spectator? measured : 2; }
    /// @return type of the correlated pair: 0 pp, 1 nn, 2 np
    int correlated() const { return partner == measured? partner : 2; }
    /// @return correlated pair and spectator: "pp+p", "np+p", "nn+p", "pp+n", "np+n" or "nn+n". Two channels have the name np+p (measured pp or np), and two np+n
    std::string name() const { return std::string( correlated() == 0? "pp" : correlated() == 1? "nn" : "np" )+( spectator == 0? "+p" : "+n" ); }
    /// @return the triplet: "ppp", "ppn", "pnn" or "nnn"
    std::string triplet() const { const int neutrons = partner+measured+spectator; return std::string( 3-neutrons, 'p' )+std::string( neutrons, 'n' ); }
};

/// Three-body part of n2(k, P, theta) of one nucleus, for pp, nn and np pairs, closed and open shells
class SpectatorDensity
{
public:
    static constexpr int TERMS = PairTerms::COUNT; ///< terms of the correlated part: central, tensor, spin-isospin, and the interference central-tensor, central-spin-isospin, tensor-spin-isospin
    /// Limits and step of the numerical integrals; the defaults are accurate to about 1e-9 of the maximum
    struct Accuracy {
        double nodes = 1.; ///< factor for the number of nodes of all integrals
        double range = 1.; ///< factor for the upper limit of the Fourier variable x
        double step = 0.02; ///< [fm^-1] step of the table of F(p2)
        /// Other functions than the oscillator ones: energy of the pair states, in oscillator quanta above two nucleons in the last shell; larger components are left out. Negative: default_quanta()
        int quanta = -1;
        bool relative_only = false; ///< only relative() and the norms will be asked for: no table of F(p2), and a shorter range of x
    };
    /// @param A mass number @return the default of Accuracy::quanta: smaller for heavy nuclei, whose functions need fewer and whose calculation takes long
    static int default_quanta( int A );
    /**
     * @brief Calculates the functions F.
     * @param nucleus the nucleus (A, Z and the directory of the Moshinsky brackets are used)
     * @param s central correlation function, correlations switched on, a and b
     * @param pmax [fm^-1] largest momentum of a nucleon that will be asked for: largest k + P/2, for relative() 2k
     * @param accuracy numerical settings
     * @param selection selection of the states of the correlated pair by n, l, S, T (not of the measured pair)
     * @param split keep the TERMS apart, for relative(); it takes little extra time
     * @param measured only measured pairs (nucleons 2 and 3) with this total spin and isospin. The parts S = 0, 1 and T = 0, 1 add up to the distribution without it.
     *        With T the terms measured np after a correlated pp + n and np + p (or nn + p and np + n) interfere; half of the interference goes to each of the two channels
     */
    SpectatorDensity( const NucleusIso& nucleus, const options::Settings& s, double pmax, const Accuracy& accuracy, const StateSelection& selection = StateSelection(), bool split = false,
                      const MeasuredPair& measured = MeasuredPair() );
    /// With the default accuracy
    SpectatorDensity( const NucleusIso& nucleus, const options::Settings& s, double pmax, const StateSelection& selection = StateSelection(), bool split = false, const MeasuredPair& measured = MeasuredPair() )
        : SpectatorDensity( nucleus, s, pmax, Accuracy(), selection, split, measured ) {}
    /**
     * @brief The distributions for several selections of the measured pair from one calculation, which takes hardly longer than one of them.
     * @param nucleus the nucleus
     * @param s the settings
     * @param pmax [fm^-1] largest momentum of a nucleon
     * @param measured the selections of S and T of the measured pair
     * @param accuracy numerical settings
     * @param selection selection of the states of the correlated pair
     * @param split keep the TERMS apart
     * @return one for every element of measured
     */
    static std::vector<SpectatorDensity> calculate( const NucleusIso& nucleus, const options::Settings& s, double pmax, const std::vector<MeasuredPair>& measured, const Accuracy& accuracy,
                                                    const StateSelection& selection = StateSelection(), bool split = false );

    /**
     * @brief n2(k, P, theta), averaged over theta and pi - theta: pairs per k^2 dk P^2 dP dcos(theta), not divided by a norm.
     * @param type pp, nn, np or all pairs
     * @param k [fm^-1] relative momentum
     * @param P [fm^-1] pair momentum
     * @param costheta cosine of the angle between k and P
     * @return [fm^6]
     * @throws lca::Error if a nucleon momentum is larger than pmax
     */
    double at_angle( PairDensity::Type type, double k, double P, double costheta ) const;
    /// One value for every SpectatorChannel
    typedef std::array<double, SpectatorChannel::COUNT> Channels;
    /// The channels for each of the TERMS
    typedef std::array<Channels, TERMS> TermChannels;
    /**
     * @brief at_angle() split by the charges of the correlated pair and the spectator; the channels of one type add up to at_angle().
     * @param k [fm^-1] relative momentum
     * @param P [fm^-1] pair momentum
     * @param costheta cosine of the angle between k and P
     * @param odd np pairs: k = (k_n - k_p)/2 instead of the average over theta and pi - theta
     * @return [fm^6]
     * @throws lca::Error if a nucleon momentum is larger than pmax
     */
    Channels channels_at_angle( double k, double P, double costheta, bool odd = false ) const;
    /**
     * @brief The multipoles n_K(k, P) = (2K+1) int dcos(theta) P_K(cos theta) n2(k, P, theta), K = 0, 2, ..., Kmax. They do not end at a certain K.
     * @param k [fm^-1] relative momentum
     * @param P [fm^-1] pair momentum
     * @param Kmax largest multipole, even
     * @return [fm^6] for every K the values for pp, nn, np
     * @throws lca::Error if a nucleon momentum is larger than pmax, or for a negative or odd Kmax
     */
    std::vector< std::array<double, 3> > multipoles( double k, double P, int Kmax ) const;
    /**
     * @brief multipoles() split by the charges of the correlated pair and the spectator.
     * @param k [fm^-1] relative momentum
     * @param P [fm^-1] pair momentum
     * @param Kmax largest multipole, even unless odd is set
     * @param separate [out] if not null, the values for each of the TERMS for K = 0; they add up to the result
     * @param odd also the odd K, with k = (k_n - k_p)/2 for np pairs (zero for pp and nn)
     * @return [fm^6] for every K (0, 2, ..., with odd 0, 1, 2, ...) the values of the channels
     * @throws lca::Error as multipoles(), or if separate is asked for without split in the constructor
     */
    std::vector<Channels> channel_multipoles( double k, double P, int Kmax, TermChannels* separate = nullptr, bool odd = false ) const;
    /**
     * @brief n2(k): the distribution integrated over all P and the angle, pairs per k^2 dk. The integral over P is done analytically, no momenta above 2k are needed.
     * @param k [fm^-1] relative momentum
     * @param separate [out] if not null, the values for each of the TERMS; they add up to the result
     * @return [fm^3] the values of the channels
     * @throws lca::Error if 2k is larger than pmax, or if separate is asked for without split in the constructor
     */
    Channels relative( double k, TermChannels* separate = nullptr ) const;
    /**
     * @brief Integral of the distribution over k and P.
     * @param type pp, nn, np or all pairs
     * @return the norm of the three-body part
     */
    double norm( PairDensity::Type type ) const;
    /// @return the norm of every channel
    const Channels& channel_norms() const { return norms; }

private:
    /// Without the functions F @param nu oscillator parameter @param pmax largest momentum @param step step of the tables, 0: no tables @param split keep the TERMS apart
    SpectatorDensity( double nu, double pmax, double step, bool split );
    /// One term of the distribution as a function of p3 and the angle: P_lambda(cos) times an oscillator function of p3 with nu/2
    struct Term {
        int lambda; ///< multipole of the angle between p2 and p3
        int n; ///< radial quantum number
    };
    /// Sets everything below. @param all the terms, sorted by lambda and n @param F [(term, part)][x] the Fourier transforms, empty if zero @param x nodes of x, the last one is x = 0
    void make_table( const std::vector<Term>& all, const std::vector<std::vector<double>>& F, const Nodes& x );
    /**
     * @brief Removes the motion of the centre of mass: the terms and functions for the variables p2 + recoil p3 and p3.
     * @param[in,out] all the terms, replaced by the new ones, sorted
     * @param[in,out] F [(term, part)][x] the Fourier transforms, empty if zero
     * @param x nodes of x
     * @param A mass number
     */
    void remove_motion( std::vector<Term>& all, std::vector<std::vector<double>>& F, const Nodes& x, int A ) const;
    /// @param p2, p3 largest momenta of the two nucleons @return [fm^-1] largest argument of the functions F
    double largest_argument( double p2, double p3 ) const { return p2+recoil*p3; }
    /// n(p2, p3) of every channel, times 8 pi^2 (not symmetrised); separate: also for each of the TERMS
    Channels density( double p2, double p3, double cos23, TermChannels* separate = nullptr ) const;

    bool split; ///< the tables are per term of the correlated part
    double nu; ///< [fm^-2] oscillator parameter
    double pmax; ///< [fm^-1] largest nucleon momentum
    double step; ///< [fm^-1] step of the tables
    double range3; ///< [fm^-1] the spectator functions vanish above
    double recoil = 0.; ///< 1/(A-1) without the motion of the centre of mass, otherwise 0: the functions F depend on |p2 + recoil p3|
    std::vector<Term> terms; ///< those that do not vanish, sorted by lambda and n
    std::vector<int> parts; ///< the channels that do not vanish, with split: term of the correlated part*COUNT + channel
    int A = 0; ///< mass number, only set without the motion of the centre of mass
    int lambda_max = 0; ///< largest multipole in terms
    std::vector<double> table; ///< [point][term][index in parts]: F at p2 = 0, step, 2 step, ...
    std::vector<double> nodes; ///< [fm] the nodes of x
    std::vector<double> fourier; ///< [(term of the correlated part, channel)][x]: the sum of F(x) times the Fourier transform of the spectator functions, and the weight of the node, so n2(k) = sum j0(2kx) fourier
    Channels norms = {}; ///< the integrals
};

/// The three-body part on a grid of k and P for all pair types: the values that write_pair_density() writes
class SpectatorGrid
{
public:
    /**
     * @brief Calculates the values.
     * @param density the three-body part
     * @param k [fm^-1] relative momenta
     * @param P [fm^-1] pair momenta
     * @param Kmax largest multipole, even unless odd is set
     * @param angles [degrees] angles between k and P
     * @param terms also calculate terms(); density must have been made with split
     * @param odd also the odd multipoles, and k = (k_n - k_p)/2 at the angles, see SpectatorDensity::channel_multipoles()
     * @throws lca::Error as SpectatorDensity::channel_multipoles()
     */
    SpectatorGrid( const SpectatorDensity& density, const std::vector<double>& k, const std::vector<double>& P, int Kmax = 0, const std::vector<double>& angles = {}, bool terms = false, bool odd = false );
    /**
     * @brief The values of the channels for a multipole.
     * @param K the multipole: 0, 2, ..., Kmax, with has_odd() 0, 1, 2, ..., Kmax
     * @param iP index of P
     * @param ik index of k
     * @return [fm^6]
     */
    const SpectatorDensity::Channels& multipole( int K, size_t iP, size_t ik ) const { return values.at( ( iP*momenta+ik )*quantities+K/step ); }
    /**
     * @brief The values of the channels at an angle.
     * @param angle index in the angles
     * @param iP index of P
     * @param ik index of k
     * @return [fm^6]
     */
    const SpectatorDensity::Channels& at_angle( size_t angle, size_t iP, size_t ik ) const { return values.at( ( iP*momenta+ik )*quantities+multipoles+angle ); }
    /// @return true if the odd multipoles were calculated
    bool has_odd() const { return step == 1; }
    /// @param iP index of P @param ik index of k @return the channels per term of the correlated part for K = 0 [fm^6]
    const SpectatorDensity::TermChannels& terms( size_t iP, size_t ik ) const { return separate.at( iP*momenta+ik ); }
    /// @return true if terms() was calculated
    bool has_terms() const { return !separate.empty(); }

private:
    int step; ///< of the multipoles: 1 with the odd ones, otherwise 2
    size_t momenta, multipoles, quantities; ///< number of k, of multipoles, of multipoles and angles
    std::vector<SpectatorDensity::Channels> values; ///< [P, k, quantity]
    std::vector<SpectatorDensity::TermChannels> separate; ///< [P, k]; empty if not asked for
};

}
#endif
