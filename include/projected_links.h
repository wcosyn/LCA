/**
 * @file projected_links.h
 * @brief Sums over the angular momentum projections of the pair states for scalar one-body operators (manual, section "Sums over the projections").
 *
 * The momentum distribution is averaged over the direction of the momentum and summed over spin, so its matrix elements between the
 * pair states |n (l S) j mj, N L ML, T> are diagonal in the total angular momentum J (j + L) and M, and independent of M. Only the
 * projections s_J of the link strengths are needed (lca::ProjectedLinks), and the angular part of the operator only once per set of quantum
 * numbers without projections (lca::OrbitalTable, lca::recoupling()).
 */
#ifndef PROJECTED_LINKS_H
#define PROJECTED_LINKS_H

#include <cstddef>
#include <vector>
#include "isomatrixelement.h"
#include "nucleus_iso.h"

namespace lca {

/// @brief Clebsch-Gordan coefficient <ja ma jb mb | J M> for integer angular momenta (0 if a selection rule fails)
double clebsch( int ja, int ma, int jb, int mb, int J, int M );

/**
 * @brief Recoupling coefficient <((k S)j L)J | ((k L)Lambda S)J>, which moves the spin out of the angular sums.
 * @param k relative orbital angular momentum
 * @param S total spin
 * @param j coupled from k and S
 * @param L c.m. orbital angular momentum
 * @param Lambda coupled from k and L
 * @param J total angular momentum
 */
double recoupling( int k, int S, int j, int L, int Lambda, int J );

/**
 * @brief The dependence on the projections of the matrix elements of T^1(rel).T^1(cm), a scalar product of two vectors.
 *
 * By the Wigner-Eckart theorem <jA mjA LA MLA| T^1.T^1 |jB mjB LB MLB> = R G(mjA, MLA, mjB, MLB), with R independent of the projections and
 * G = sum_q (-1)^q <jB mjB 1 q|jA mjA><LB MLB 1 -q|LA MLA>. R follows from the matrix element at one set of projections, the reference().
 */
class VectorCoupling
{
public:
    /// A set of projections
    struct Projections {
        int mjA, MLA, mjB, MLB;
    };
    /// @param jA, LA relative (with spin) and c.m. angular momentum of the bra
    /// @param jB, LB the same for the ket
    VectorCoupling( int jA, int LA, int jB, int LB );
    /// @return true if all matrix elements vanish
    bool vanishes() const { return largest == 0.; }
    /// @return the projections with the largest |G|
    const Projections& reference() const { return ref; }
    /// @return <(jA LA)J M| T^1.T^1 |(jB LB)J M> divided by the matrix element at the reference() projections (does not depend on M)
    double ratio( int J ) const;

private:
    double G( const Projections& m ) const;
    int jA, LA, jB, LB;
    Projections ref;
    double largest; ///< G at ref
};

/**
 * @brief The link strengths of a nucleus projected on the total angular momentum J of the pair states.
 *
 * s_J(a,b) = sum over mjA, MLA, mjB, MLB of V_AB <jA mjA LA MLA|J M><jB mjB LB MLB|J M>, with V_AB the (pp, nn, np_p, np_n) strengths
 * between the pair states A = (a; mjA, MLA) and B = (b; mjB, MLB). Both orderings (A,B) and (B,A) of a link are included, so
 * s_J(a,b) = s_J(b,a). Pairs with different S or M do not contribute to a scalar, spin-summed operator and are left out. No assumption
 * is made on the occupation of the shells.
 */
class ProjectedLinks
{
public:
    /// Quantum numbers of a pair state without the projections
    struct State {
        int n; ///< relative radial quantum number
        int l; ///< relative orbital angular momentum
        int S; ///< total spin
        int j; ///< l + S
        int T; ///< total isospin
        int N; ///< c.m. radial quantum number
        int L; ///< c.m. orbital angular momentum
    };
    /// A pair of states a <= b (indices in states()) with its projected strengths
    struct Link {
        int a; ///< index of the first state
        int b; ///< index of the second state
        int Jmin; ///< J of the first strength
        std::vector<IsoMatrixElement> s; ///< s_J for J = Jmin, Jmin+1, ...
    };

    /// @param nucleus the nucleus, its pair states and links are read
    explicit ProjectedLinks( const NucleusIso& nucleus );

    /// @return the states without projections
    const std::vector<State>& states() const { return state_list; }
    /// @return the linked pairs of states, each once (a <= b)
    const std::vector<Link>& links() const { return link_list; }

private:
    std::vector<State> state_list;
    std::vector<Link> link_list;
};

/**
 * @brief Orbital part of the angular factor of the momentum distribution (Eq. 56 of the manual) for one (kA, LA, kB, LB).
 *
 * Holds g_Lambda(l, la, k), summed over the multipole q <= qmax, for all (l, la, k) allowed by the selection rules. The angular factor
 * of density_iso_ob3::get_me_corr_both, including the i^a[1-(-1)^a] factor, projected on J is
 * sum_Lambda recoupling(kA,S,jA,LA,Lambda,J) recoupling(kB,S,jB,LB,Lambda,J) g_Lambda(l,la,k).
 */
class OrbitalTable
{
public:
    /// All k = kmin, kmin+2, ... for one (l, la)
    struct Block {
        int l; ///< multipole on the side of A (k' in the master formula)
        int la; ///< multipole on the side of B (k in the master formula)
        int kmin; ///< first k (l1 in the master formula)
        int nk; ///< number of k values (step 2)
        size_t offset; ///< position of kmin in values()
    };
    /**
     * @brief Computes the table.
     * @param kA relative orbital angular momentum of the bra after the correlation operator
     * @param LA c.m. orbital angular momentum of the bra
     * @param kB as kA, for the ket
     * @param LB as LA, for the ket
     * @param qmax largest multipole q
     */
    OrbitalTable( int kA, int LA, int kB, int LB, int qmax );

    /// @return smallest Lambda
    int lambda_min() const { return Lmin; }
    /// @return largest Lambda (smaller than lambda_min() if there is none)
    int lambda_max() const { return Lmax; }
    /// @return the (l, la) blocks
    const std::vector<Block>& blocks() const { return block_list; }
    /// @return the values g_Lambda, indexed by Block::offset + (k-kmin)/2
    const double* values( int Lambda ) const { return g.data() + (Lambda-Lmin)*entries; }

private:
    int Lmin, Lmax;
    size_t entries; ///< number of (l, la, k)
    std::vector<Block> block_list;
    std::vector<double> g; ///< values, the entries of one Lambda contiguous
};

} // namespace lca

#endif // PROJECTED_LINKS_H
