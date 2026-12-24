#ifndef OB_DISTRIBUTION_H
#define OB_DISTRIBUTION_H
/**
 * @file ob_distribution.h
 * @brief Result of a one-body momentum or Wigner distribution calculation: the numbers, without files.
 *
 * Filled by `density_iso_ob3::compute` and `wigner_iso_ob3::compute`; the writers of the drivers and the Python bindings both use it.
 */
#include "isomatrixelement.h"
#include <array>
#include <cstddef>
#include <vector>

namespace lca {

/** @brief Values of all isospin channels and all columns of the output files on a grid of momenta (and positions). */
struct ObDistribution {
    /// channels, in the order of IsoMatrixElement::getValue(): pp, nn, np_p, np_n, all_p, all_n, all
    static constexpr int CHANNELS = 7;
    /// columns, in the order of the output files
    enum Column { MF, CORR, TOTAL, CENTRAL, TENSOR, SPINISOSPIN, CENTRAL_TENSOR, CENTRAL_SPINISOSPIN, TENSOR_SPINISOSPIN, COLUMNS };

    std::vector<double> k; ///< [fm^-1] one-nucleon momenta, empty for a density
    std::vector<double> r; ///< [fm] positions (Wigner distribution, density), empty for a momentum distribution
    /// values[channel][column][ik*nr + ir] (nr = 1 for a momentum distribution, nk = 1 for a density)
    std::array<std::array<std::vector<double>, COLUMNS>, CHANNELS> values;

    /**
     * @brief Set the grid and make room for the values.
     * @param momenta [fm^-1] momenta, empty for a density
     * @param positions [fm] positions, empty for a momentum distribution
     */
    ObDistribution(const std::vector<double>& momenta, const std::vector<double>& positions = {}) : k(momenta), r(positions) {
        for (auto& channel : values)
            for (auto& column : channel) column.assign((k.empty() ? 1 : k.size()) * (r.empty() ? 1 : r.size()), 0.);
    }

    /**
     * @brief Store the values of one grid point.
     * @param point index ik*nr + ir
     * @param mf mean field
     * @param corr correlated part
     * @param total total
     * @param parts the six parts of the correlated term, in the order of the columns from CENTRAL on
     * @param factor factor for the six parts (only for them)
     */
    void store(std::size_t point, const IsoMatrixElement& mf, const IsoMatrixElement& corr, const IsoMatrixElement& total,
               const std::array<IsoMatrixElement, 6>& parts, double factor) {
        for (int i = 0; i < CHANNELS; i++) {
            values[i][MF][point] = mf.getValue(i);
            values[i][CORR][point] = corr.getValue(i);
            values[i][TOTAL][point] = total.getValue(i);
            for (std::size_t part = 0; part < parts.size(); part++) values[i][CENTRAL + part][point] = parts[part].getValue(i) * factor;
        }
    }
};

} // namespace lca

#endif
