#ifndef DRIVER_STEPS_H
#define DRIVER_STEPS_H
/**
 * @file driver_steps.h
 * @brief The calculations of the single-nucleus drivers (`radius`, `kinenergy`, `obmd` iso, `obwd`) as functions of an already built
 *        nucleus and its norm, so that the combined driver `lca_all` builds the nucleus and computes the norm once for all of them.
 *
 * Every function writes its own output files (legacy or tree layout, as selected in the settings) and its provenance JSON.
 * The individual drivers call exactly these functions.
 */
#include "driver.h"
#include "isomatrixelement.h"
#include "nucleus_iso.h"
#include "ob_distribution.h"
#include "one_body_density.h"
#include "options.h"
#include "pair_density.h"
#include "relative_density.h"
#include "relative_selection.h"
#include "spectator_density.h"
#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace driver {

/** @brief Mean-field, correlated and total norm of every isospin channel (pp, nn, np_p, np_n), see `norm_iso_ob`. */
struct Norms {
    IsoMatrixElement mf;    ///< mean-field part
    IsoMatrixElement corr;  ///< correlated part
    IsoMatrixElement total; ///< mf + corr
};

/**
 * @brief One pass of the norm operator over the nucleus (the pair data of the nucleus is built on first use).
 * @param nuc the nucleus
 * @param s settings (central type, a, b, correlation set)
 * @return the norms
 */
Norms compute_norms(NucleusIso& nuc, const options::Settings& s);

/** @brief Root-mean-square radii [fm]; nan for a species that the nucleus does not have. */
struct Radii {
    /** @brief The two radii of one species. */
    struct Species {
        double ipm; ///< mean field
        double lca; ///< with correlations, every isospin channel divided by its own norm (LCA3, the definition)
    };
    Species all; ///< all nucleons
    Species p;   ///< protons
    Species n;   ///< neutrons
};

/**
 * @brief The rms radii.
 *
 * With Settings::cm relative to the centre of mass: <(r-R)^2>, with the second moments of R in the mean field (lca::MeanField::centre_of_mass; exact for the oscillator with
 * correlations too, for other functions the change of <R^2> by the correlations is left out).
 * @param nuc the nucleus
 * @param s settings
 * @param norms from compute_norms() with the same settings
 * @return the radii
 */
Radii compute_radii(NucleusIso& nuc, const options::Settings& s, const Norms& norms);

/** @brief Kinetic energy of one isospin channel [MeV], nan if the nucleus has no such nucleons. */
struct KineticEnergy {
    double ipm = NAN;  ///< mean field with unit norm
    double lca = NAN;  ///< mf + corr, the channel divided by its own norm
    double mf = NAN;   ///< mean-field part of lca
    double corr = NAN; ///< correlated part of lca
};

/**
 * @brief The kinetic energies in the order of layout::channels() (pp, nn, np_p, np_n, all_p, all_n, all).
 *
 * all_p and all_n are per proton and per neutron, the others per nucleon of the nucleus. Arguments and Settings::cm as compute_radii(): the sum is T - P^2/2AM.
 */
std::array<KineticEnergy, 7> compute_kinenergy(NucleusIso& nuc, const options::Settings& s, const Norms& norms);

/**
 * @brief Norms and rms radii (`radius.dat`, see main/radius.cpp for the format).
 * @param nuc the nucleus
 * @param spec A, Z and name
 * @param s settings
 * @param norms from compute_norms()
 * @param outputdir output directory (tree layout: root of `<name>/<settings>/`)
 */
void write_radius(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir);

/** @brief Isospin-resolved kinetic energy per nucleon (`kinenergy.dat`, see main/kinenergy.cpp); arguments as write_radius(). */
void write_kinenergy(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir);

/** @brief One-body momentum distributions of all channels (`obmd.<channel>.dat` or the legacy `dens_iso_ob5.*` files); arguments as write_radius(). @param selection only these pair states */
void write_obmd(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, const lca::StateSelection& selection = lca::StateSelection());

/**
 * @brief Writes the density rho(r) of every isospin channel: `obdens.<channel>.dat` in the tree layout (driver `obdens`).
 * @param nuc the nucleus @param spec its numbers and name @param s settings; the radii are s.grid.density_r()
 * @param norms from compute_norms() with the same settings @param outputdir output directory @param selection only these pair states
 */
void write_obdens(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, const lca::StateSelection& selection = lca::StateSelection());

/** @brief The charge density of a nucleus: protons and neutrons folded with their charge distributions (form_factors.h). */
struct ChargeDensity {
    std::vector<double> r;                                                      ///< [fm] distances
    std::array<std::vector<double>, lca::ObDistribution::COLUMNS> values;       ///< [column][r] [fm^-3] mean field, correlated part, ..., as in lca::ObDistribution; the integral of r^2 rho is Z
    double ipm;                                                                 ///< [fm] rms charge radius of the mean field
    double lca;                                                                 ///< [fm] the same with correlations
};

/**
 * @brief The charge density.
 * @param nuc the nucleus, Z > 0
 * @param s settings
 * @param norms from compute_norms()
 * @param r [fm] distances
 * @return the density and the radii
 */
ChargeDensity compute_charge(NucleusIso& nuc, const options::Settings& s, const Norms& norms, const std::vector<double>& r);

/** @brief Charge density (`obdens.charge.dat`, tree layout) on the radii of the grid; arguments as write_radius(). */
void write_charge(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir);

/** @brief Bins of the energy and the energies of the holes for write_spectral(). */
struct SpectralOptions {
    double Emax = 600.;   ///< [MeV] end of the last bin
    double Estep = 1.;    ///< [MeV] width of the bins
    std::string energies; ///< file with changes of the energies, see lca::HoleEnergies::standard(); empty: the defaults
    bool pke = false;     ///< also write the tables for event generators
};
/**
 * @brief Writes the spectral function P(p, E): `spectral.p.dat` and `spectral.n.dat` in the tree layout (driver `spectral`).
 * @param nuc the nucleus @param spec its numbers and name @param s settings; the momenta are s.grid.k()
 * @param norms from compute_norms() with the same settings @param outputdir output directory @param options energies
 *
 * With options.pke also `spectral_pke.p.dat` and `spectral_pke.n.dat`, the format of the `pke*` tables that GENIE and NuWro read: number of bins of E and p, lower limits of E and p, upper limits,
 * then for every p the momentum and pairs E, P. Units MeV, P in MeV^-4 with 4 pi int p^2 dp dE P = Z or N; E and p are the centres of the bins (10 MeV in p). The format has no
 * comments, so the information about the run is in `spectral.provenance.json` and in the header of `spectral.p.dat`.
 */
void write_spectral(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, const SpectralOptions& options);

/** @brief The momentum distribution split by pairs of shells, normalised like `obmd`: every channel divided by its own norm. */
struct ShellSplit {
    /** @brief The nucleons of one species that were in one shell before the correlation operator acted. */
    struct Single {
        bool proton;                          ///< protons or neutrons
        int shell;                            ///< index in Shell::shells
        std::vector<lca::ShellPart::Terms> n; ///< [fm^3] distribution for all momenta
        lca::ShellPart::Terms norm;           ///< its integral, number of nucleons
        lca::ShellPart::Terms high;           ///< its integral above the cut
    };
    std::vector<double> k;             ///< [fm^-1] momenta
    double cut;                        ///< [fm^-1] lower limit of the integrals `high`
    std::vector<lca::ShellPart> pairs; ///< per channel and pair of shells; they add up to the momentum distribution
    std::vector<Single> shells;        ///< per species and shell, protons first; they add up to it as well
};

/**
 * @brief The momentum distribution split by pairs of shells and by shell.
 *
 * Single shells: the np part of the protons (neutrons) belongs to the shell of the proton (neutron) of the pair. The two nucleons of a pp or nn pair cannot be told
 * apart after the correlation operator, so half of their correlated part goes to each of the two shells. The mean field of a shell is that of its nucleons;
 * with a selection of pair states there is no such number, and it is divided like the correlated part.
 *
 * With s.cm (A >= 3) everything is relative to the centre of mass. The pairs of shells are the states of lca::PairsAtRest, and the mean field of a shell is its
 * function with nu (1-1/A) and the number of nucleons of lca::shell_numbers_at_rest(). The correlated parts of the shells are the sums over the pairs as above.
 * For another mean field this is an approximation: the numbers are those of the oscillator with the same radius, every pair of shells is corrected with lca::PartsAtRest, the functions of the
 * single shells have the argument p/sqrt(1-1/A) and a common factor per momentum, so that they add up to the exact mean field.
 * @param nuc the nucleus
 * @param s settings
 * @param norms from compute_norms() with the same settings
 * @param k [fm^-1] momenta
 * @param cut [fm^-1] lower limit of the integrals over the high momenta
 * @param selection only these pair states
 * @return the parts
 */
ShellSplit compute_shell_split(NucleusIso& nuc, const options::Settings& s, const Norms& norms, const std::vector<double>& k, double cut, const lca::StateSelection& selection = lca::StateSelection());

/**
 * @brief Writes the split by pairs of shells (tree layout only): the table `obmd_shells.dat`, one row per pair of shells, and `obmd_shells.all_p.dat`, `obmd_shells.all_n.dat` with a
 * column per shell; arguments as write_obmd().
 * @param pair_columns also `obmd_shells.<pp|nn|np_p|np_n>.dat` with a column per pair of shells
 */
void write_obmd_shells(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, bool pair_columns, const lca::StateSelection& selection = lca::StateSelection());

/** @brief Wigner distributions of all channels (`obwd.<channel>.dat` or the legacy `wigner_iso_ob2*` files); arguments as write_radius(). @param selection only these pair states */
void write_obwd(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, const lca::StateSelection& selection = lca::StateSelection());

/** @brief The two-body momentum distributions of one nucleus, for all pair types: the calculation of `tbmd_td` (density, three) or `tbmd_rel` (relative). */
struct PairCalculation {
    PairNorms norms;                                ///< norms of all states
    PairNorms integrals;                            ///< integrals of the parts: those of the selection if there is one, otherwise the same as norms
    lca::PairOutput out;                            ///< the columns; the type and the norm are set by select()
    std::unique_ptr<lca::PairDensity> density;      ///< `tbmd_td`: mean field and two-body part
    std::unique_ptr<lca::SpectatorGrid> three;      ///< `tbmd_td`: three-body part, null without it
    std::unique_ptr<lca::RelativeDensity> relative; ///< `tbmd_rel`
    bool three_body = true;                         ///< the three-body part was calculated
    std::unique_ptr<PairCalculation> moving;        ///< `tbmd_td` with Settings::cm and functions that are not those of the oscillator: the oscillator of lca::OscillatorReference; otherwise null
    std::unique_ptr<PairCalculation> at_rest;       ///< the same without the motion of the centre of mass
    std::shared_ptr<const PairCalculation> all_moving;  ///< with a selection of the correlated or measured pair: as moving, for all pairs (the ratio of the correction, so that selections add up); otherwise null
    std::shared_ptr<const PairCalculation> all_at_rest; ///< the same without the motion of the centre of mass

    /**
     * @brief Choose the pair type of the output: sets out.type, and with out.normalised out.norm, otherwise the notes for the header.
     * @param type 0 pp, 1 nn, 2 np
     */
    void select(int type);
    /// Record the selection of the measured pair in the provenance; call it before the files are written
    void record() const;
    /// @return the columns of the selected type; with moving and at_rest the motion of the centre of mass is removed from them
    lca::PairTable table() const;
};

/**
 * @brief n2(k, P) and its dependence on the angle, as `tbmd_td`.
 * @param nuc the nucleus
 * @param run what to calculate: selection, settings, Kmax, odd, angles, parts, triplets, terms (the grids are not used)
 * @param k [fm^-1] relative momenta, ascending
 * @param P [fm^-1] pair momenta, ascending
 * @return the calculation
 */
PairCalculation compute_tbmd_td(const NucleusIso& nuc, const PairRun& run, const std::vector<double>& k, const std::vector<double>& P);

/**
 * @brief compute_tbmd_td() for several selections of the measured pair. The expensive sums of the three-body part are done once for all of them.
 * @param nuc the nucleus
 * @param run what to calculate (run.measured is not used)
 * @param measured the selections, see PairRun::measured_pairs()
 * @param k [fm^-1] relative momenta, ascending
 * @param P [fm^-1] pair momenta, ascending
 * @return a calculation for every selection
 */
std::vector<PairCalculation> compute_tbmd_td(const NucleusIso& nuc, const PairRun& run, const std::vector<lca::MeasuredPair>& measured, const std::vector<double>& k, const std::vector<double>& P);

/**
 * @brief n2(k), as `tbmd_rel`.
 * @param nuc the nucleus
 * @param run what to calculate: selection, settings, parts, triplets, terms (the grid is not used)
 * @param k [fm^-1] relative momenta, ascending
 * @return the calculation
 */
PairCalculation compute_tbmd_rel(const NucleusIso& nuc, const PairRun& run, const std::vector<double>& k);

/**
 * @brief compute_tbmd_rel() for several selections of the measured pair, with the expensive sums of the three-body part done once.
 * @param nuc the nucleus
 * @param run what to calculate (run.measured is not used)
 * @param measured the selections, see PairRun::measured_pairs()
 * @param k [fm^-1] relative momenta, ascending
 * @return a calculation for every selection
 */
std::vector<PairCalculation> compute_tbmd_rel(const NucleusIso& nuc, const PairRun& run, const std::vector<lca::MeasuredPair>& measured, const std::vector<double>& k);

/** @brief Both two-body distributions of one nucleus, one element for every selection of the measured pair. */
struct PairDistributions {
    std::vector<PairCalculation> grid;     ///< n2(k, P), as compute_tbmd_td()
    std::vector<PairCalculation> relative; ///< n2(k), as compute_tbmd_rel(); empty if it was not asked for
};

/**
 * @brief compute_tbmd_td() and compute_tbmd_rel() together: the sums over the pair states of the three-body part, almost all of the time, are done once for both.
 * @param nuc the nucleus
 * @param run what to calculate (run.measured and the grids are not used)
 * @param measured the selections, see PairRun::measured_pairs()
 * @param k [fm^-1] relative momenta of n2(k, P), ascending
 * @param P [fm^-1] pair momenta of n2(k, P), ascending
 * @param k_relative [fm^-1] relative momenta of n2(k), ascending; empty: leave it out
 * @return the calculations. With Settings::cm and functions that are not those of the oscillator n2(k, P) is corrected with lca::OscillatorReference, by two more calculations
 * (four with a selection of the correlated or measured pair)
 */
PairDistributions compute_tbmd(const NucleusIso& nuc, const PairRun& run, const std::vector<lca::MeasuredPair>& measured, const std::vector<double>& k, const std::vector<double>& P, const std::vector<double>& k_relative);

/**
 * @brief Writes the files of `tbmd_rel` into the working directory and prints the norms.
 * @param calculations from compute_tbmd_rel() or compute_tbmd()
 * @param spec the nucleus
 * @param run what was calculated; settings.grid is the grid of k
 */
void write_tbmd_rel(std::vector<PairCalculation>& calculations, const NucleusSpec& spec, const PairRun& run);

} // namespace driver

#endif
