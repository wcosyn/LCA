#ifndef OUTPUT_LAYOUT_H
#define OUTPUT_LAYOUT_H
/**
 * @file output_layout.h
 * @brief File names of the drivers' output.
 *
 * Legacy layout (`layout=legacy`, the default until #124, what all older results use): everything in the output directory, the settings encoded in the file
 * name (`dens_iso_ob5.hard1.nu0.3412.00.111.He4.-1-1-1-1`, `wigner_iso_ob2....`), see distribution_iso_ob::write.
 *
 * Tree layout (`layout=tree`, default): one directory per run, named by the settings, and readable file names for the channels
 * @code
 * <outdir>/<name>/<tag>/obmd.<channel>.dat        e.g. He4/hardcore_all_a45_b25_q18/obmd.np_p.dat
 * <outdir>/<name>/<tag>/obwd.<channel>.dat
 * <outdir>/<name>/<tag>/obmd.provenance.json      (obwd.provenance.json)
 * @endcode
 * with `<tag>` = options::Settings::tag() and `<channel>` one of channels() (pp, nn, np_p, np_n, all_p, all_n, all; the
 * same names as `lca.CHANNELS` in the Python wrapper). A run with a selection of pair states has it
 * at the end of the name, `obmd.pp_nA0_lA0_S1.dat` (lca::StateSelection::tag()). The content of the files is the same in both layouts.
 */
#include "options.h"
#include "relative_selection.h"
#include <string>
#include <vector>

namespace layout {

/** @brief The seven channel names in the order of the files written by density_iso_ob3 / wigner_iso_ob3: pp, nn, np_p, np_n, all_p, all_n, all. @return the names */
const std::vector<std::string>& channels();

/**
 * @brief Directory of a run in the tree layout, `<outdir>/<name>/<tag>`; created (with the parents) if it does not exist.
 * @param outdir top output directory
 * @param name nucleus name
 * @param s run settings
 * @return the directory path
 * @throws std::runtime_error if it cannot be created
 */
std::string run_dir(const std::string& outdir, const std::string& name, const options::Settings& s);

/**
 * @brief The seven output file names of a run in the tree layout (the directory is created).
 * @param program "obmd" or "obwd"
 * @param outdir top output directory
 * @param name nucleus name
 * @param s run settings
 * @param selection selection of the pair states
 * @return the file names, in the order of channels()
 */
std::vector<std::string> tree_files(const std::string& program, const std::string& outdir, const std::string& name, const options::Settings& s,
                                    const lca::StateSelection& selection = lca::StateSelection());

/**
 * @brief Path stem of the JSON provenance file of a run: `<run_dir>/<program>` in the tree layout (the writer appends .provenance.json),
 * `<outdir>/<program>.<name>.<tag>` in the legacy layout.
 * @param program "obmd" or "obwd"
 * @param outdir top output directory
 * @param name nucleus name
 * @param s run settings
 * @param selection selection of the pair states, added to the name of the program
 * @return the stem
 */
std::string json_stem(const std::string& program, const std::string& outdir, const std::string& name, const options::Settings& s,
                      const lca::StateSelection& selection = lca::StateSelection());

}
#endif
