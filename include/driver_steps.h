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
#include "options.h"
#include "relative_selection.h"
#include <array>
#include <cmath>
#include <string>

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
 * all_p and all_n are per proton and per neutron, the others per nucleon of the nucleus. Arguments as compute_radii().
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

/** @brief Wigner distributions of all channels (`obwd.<channel>.dat` or the legacy `wigner_iso_ob2*` files); arguments as write_radius(). @param selection only these pair states */
void write_obwd(NucleusIso& nuc, const NucleusSpec& spec, const options::Settings& s, const Norms& norms, const std::string& outputdir, const lca::StateSelection& selection = lca::StateSelection());

} // namespace driver

#endif
