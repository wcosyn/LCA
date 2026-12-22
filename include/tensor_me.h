#ifndef LCA_TENSOR_ME_H
#define LCA_TENSOR_ME_H

#include <cmath>

namespace lca {

/**
 * @brief Matrix element of the tensor operator S12 (times the isospin factor 4T-3) between the coupled states
 *        (l, S=1, J) and (lp, S=1, J).
 *
 * Shared by the `get_tensor_me` members of `operator_virtual`, `operator_virtual_ob` and `operator_virtual_iso_ob`
 * (verified against the explicit angular integral by `manual/checks/angular_checks.py`).
 *
 * @param lp orbital angular momentum of the bra
 * @param l orbital angular momentum of the ket
 * @param S total spin (non-zero only for S = 1)
 * @param J total angular momentum
 * @param T total isospin
 * @param[out] result the matrix element, 0 when the element vanishes
 * @return 1 if the element is non-zero by the selection rules (S = 1, lp and l allowed by the triangle rule in J), else 0
 */
inline int tensor_me( int lp, int l, int S, int J, int T, double& result )
{
    result = 0;
    if( S != 1 )
        return 0;

    const int fT = 4 * T - 3;
    double Smatrix = 0;
    if( l == J - 1 ) {
        if( lp == J - 1 )
            Smatrix = -2. * ( J - 1 ) / ( 2 * J + 1. ) * fT;
        else if( lp == J + 1 )
            Smatrix = 6. * std::sqrt( J * ( J + 1 ) ) / ( 2 * J + 1. ) * fT;
        else
            return 0;
    } else if( l == J ) {
        if( lp == J )
            Smatrix = 2 * fT;
        else
            return 0;
    } else if( l == J + 1 ) {
        if( lp == J - 1 )
            Smatrix = 6. * std::sqrt( J * ( J + 1 ) ) / ( 2 * J + 1. ) * fT;
        else if( lp == J + 1 )
            Smatrix = -2. * ( J + 2 ) / ( 2 * J + 1. ) * fT;
        else
            return 0;
    } else
        return 0;

    result = Smatrix;
    return 1;
}

} // namespace lca

#endif
