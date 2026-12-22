#ifndef RELATIVE_SELECTION_H
#define RELATIVE_SELECTION_H
/**
 * @file relative_selection.h
 * @brief Selection of pair states by their relative quantum numbers, the parameter of the norm, radius and kinetic-energy operators.
 */

namespace lca {

/** @brief Restricts the sums of an operator to pair states with given relative quantum numbers; -1 (default) = all. */
struct RelativeSelection {
    int nA = -1; ///< relative n of the bra
    int lA = -1; ///< relative orbital momentum l of the bra
    int nB = -1; ///< relative n of the ket
    int lB = -1; ///< relative orbital momentum l of the ket
};

} // namespace lca
#endif // RELATIVE_SELECTION_H
