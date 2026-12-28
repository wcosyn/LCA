/**
 * @file projected_links.h
 * @brief Sums over the angular momentum projections of the pair states for scalar one-body operators (manual, section "Projection on the total angular momentum").
 *
 * The momentum distribution is averaged over the direction of the momentum and summed over spin, so its matrix elements between the
 * pair states |n (l S) j mj, N L ML, T> are diagonal in the total angular momentum J (j + L) and M, and independent of M. Only the
 * projections s_J of the link strengths are needed (lca::ProjectedLinks), and the angular part of the operator only once per set of quantum
 * numbers without projections (lca::OrbitalTable, lca::recoupling()).
 */
#ifndef PROJECTED_LINKS_H
#define PROJECTED_LINKS_H

#include <cstddef>
#include <functional>
#include <limits>
#include <string>
#include <vector>
#include "isomatrixelement.h"
#include "mean_field.h"
#include "nucleus_iso.h"
#include "relative_selection.h"
#include "shell.h"

namespace lca {

/// @brief Clebsch-Gordan coefficient <ja ma jb mb | J M> for integer angular momenta (0 if a selection rule fails)
double clebsch( int ja, int ma, int jb, int mb, int J, int M );

/**
 * @brief Recoupling coefficient <((lp S)j L)J | ((lp L)Lambda S)J>, which moves the spin out of the angular sums.
 * @param lp relative orbital angular momentum (after the correlation operator)
 * @param S total spin
 * @param j coupled from lp and S
 * @param L c.m. orbital angular momentum
 * @param Lambda coupled from lp and L
 * @param J total angular momentum
 */
double recoupling( int lp, int S, int j, int L, int Lambda, int J );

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
    /**
     * @brief The matrix element at the reference() projections without the radial and the relative part, if T^1(cm) is a radial function times the unit vector of R.
     *
     * It contains the reduced matrix element <LB 0 1 0|LA 0> sqrt((2LB+1)/(2LA+1)) of the unit vector, so that R/(this number) depends on LA, LB only through
     * the radial integral.
     */
    double unit_vector() const;

private:
    double G( const Projections& m ) const;
    int jA, LA, jB, LB;
    Projections ref;
    double largest; ///< G at ref
};

/**
 * @brief A pair of shells with its occupation weights in a nucleus.
 *
 * The weight is the probability that both states of a pair are occupied when the nucleons of a partially filled shell are distributed
 * evenly over its substates (1 for full shells, n/q for one open shell, n(n-1)/(q(q-1)) for two like nucleons in the same open shell), and it
 * includes a factor 1/2 for like nucleons in the same shell (every pair counted once). It does not depend on the projections.
 */
struct ShellPair {
    int i1; ///< index in Shell::shells of the first nucleon (the neutron of an np pair)
    int i2; ///< index in Shell::shells of the second nucleon (the proton of an np pair)
    double pp; ///< weight of the pp pairs
    double nn; ///< weight of the nn pairs
    double np; ///< weight of the np pairs
};

/**
 * @brief All pairs of shells of a nucleus.
 * @param A mass number
 * @param Z number of protons
 * @return the pairs with a non-zero weight; i1 <= i2 for like nucleons, all combinations for np
 */
std::vector<ShellPair> shell_pairs( int A, int Z );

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
    /// The strengths s_J of one link for J = Jmin, Jmin+1, ...: a view of the stored numbers, valid as long as the ProjectedLinks object
    class Strengths
    {
    public:
        /**
         * @param values pp, nn, np_p for every J
         * @param count number of J
         * @param sign np_n = sign*np_p: 1 for equal T, -1 for T = 0 with 1
         */
        Strengths( const double* values, int count, double sign ) : values( values ), count( count ), sign( sign ) {}
        /// @return number of J
        size_t size() const { return count; }
        /// @param i J-Jmin @return the strengths of the four isospin channels
        IsoMatrixElement operator[]( size_t i ) const { return IsoMatrixElement( values[3*i], values[3*i+1], values[3*i+2], sign*values[3*i+2] ); }
    private:
        const double* values;
        int count;
        double sign;
    };
    /// A pair of states a <= b (indices in states()) with its projected strengths
    struct Link {
        int a; ///< index of the first state
        int b; ///< index of the second state
        int Jmin; ///< J of the first strength
        Strengths s; ///< s_J for J = Jmin, Jmin+1, ...
    };
    /// All links, for loops over them and access by number; the elements are made from the stored numbers and returned by value
    class Links
    {
    public:
        /// Forward iterator
        class iterator
        {
        public:
            iterator( const ProjectedLinks* owner, size_t i ) : owner( owner ), i( i ) {}
            Link operator*() const { return owner->link( i ); }
            iterator& operator++() { i++; return *this; }
            bool operator!=( const iterator& o ) const { return i != o.i; }
        private:
            const ProjectedLinks* owner;
            size_t i;
        };
        explicit Links( const ProjectedLinks* owner ) : owner( owner ) {}
        /// @return number of links
        size_t size() const { return owner->stored.size(); }
        /// @param i number of the link @return the link
        Link operator[]( size_t i ) const { return owner->link( i ); }
        iterator begin() const { return iterator( owner, 0 ); }
        iterator end() const { return iterator( owner, size() ); }
    private:
        const ProjectedLinks* owner;
    };

    /**
     * @brief The strengths of a set of shell pairs, computed from the coupled two-nucleon states (without the projections of the single nucleons).
     *
     * With R_J(a; alpha1 alpha2) the overlap of the pair state (a; J M) with the antisymmetrised two-nucleon state |alpha1 alpha2; J M>,
     * s_J(a,b) = (2J+1) sum over the shell pairs of weight*R_J(a)*R_J(b) (manual, section "Projection on the total angular momentum"). The strengths are additive
     * in the shell pairs: a subset gives the part of the strength that comes from these shells. No small coefficients are dropped.
     * @param pairs shell_pairs() of a nucleus or a part of them
     * @param mosh_path directory of the Moshinsky brackets
     */
    ProjectedLinks( const std::vector<ShellPair>& pairs, const std::string& mosh_path );
    /**
     * @brief The strengths for shells with other radial functions than the oscillator ones, expanded in them (manual, section "Woods-Saxon mean field").
     *
     * R_J(a) is the sum over the oscillator functions n1, n2 of c_n1 d_n2 R_J(a; n1 n2). It is different for pp, nn and np pairs, and there are also links between
     * states of different oscillator energies. Everything else is the same.
     * @param pairs shell_pairs() of a nucleus or a part of them
     * @param field the radial functions; with the oscillator mean field the strengths are those of the other constructor
     * @param mosh_path directory of the Moshinsky brackets
     * @param cut links with smaller strengths are left out
     */
    ProjectedLinks( const std::vector<ShellPair>& pairs, const MeanField& field, const std::string& mosh_path, double cut = 1e-14 );
    /**
     * @brief The same strengths from the pair states with projections and their links (slow for heavy nuclei; reference for the tests).
     * @param nucleus the nucleus, its pair states and links are read (they are made without coefficients below 0.007)
     */
    explicit ProjectedLinks( const NucleusIso& nucleus );

    /**
     * @brief The strengths of the selected pairs of states only (times StateSelection::weight).
     * @param all the strengths
     * @param selection the selection
     */
    ProjectedLinks( const ProjectedLinks& all, const StateSelection& selection );

    /// @return the states without projections
    const std::vector<State>& states() const { return state_list; }
    /// @return the linked pairs of states, each once (a <= b)
    Links links() const { return Links( this ); }

private:
    class Overlaps;
    /**
     * @brief Appends states and all links between them.
     * @param states the states
     * @param overlaps their overlaps with the pairs of shells
     * @param cut links with smaller strengths are left out
     */
    void add_links( const std::vector<State>& states, const Overlaps& overlaps, double cut );

    /// A link without its strengths. Woods-Saxon functions give millions of them, so they are kept small
    struct Stored {
        int a, b;
        int Jmin, count;
        size_t first; ///< position of its strengths
    };
    /// @param i number of the link @return the link
    Link link( size_t i ) const
    {
        const Stored& x = stored[i];
        return { x.a, x.b, x.Jmin, Strengths( strengths.data()+x.first, x.count, state_list[x.a].T == state_list[x.b].T? 1. : -1. ) };
    }

    std::vector<State> state_list;
    std::vector<Stored> stored;
    std::vector<double> strengths; ///< pp, nn, np_p for every J of every link; np_n differs at most in the sign
};

/// The pair states without projections of oscillator energy E = 2n+l+2N+L, with the position of their first J in a flat array over (state, J)
struct EnergyShell {
    std::vector<ProjectedLinks::State> states; ///< all antisymmetric states (l+S+T odd)
    std::vector<size_t> offset; ///< position of J = |j-L| of every state
    size_t size; ///< length of the flat array

    /// @param E number of oscillator quanta of the two nucleons
    explicit EnergyShell( int E );
};

/**
 * @brief Overlaps R_J(state) of the pair states with the coupled, antisymmetrised state (|s1 s2; J M> - |s2 s1; J M>)/sqrt(2), without the isospin factor.
 * @param energy the pair states with the energy of the two shells
 * @param s1 shell of the first nucleon
 * @param s2 shell of the second nucleon
 * @param path directory of the Moshinsky brackets
 * @return the values, at the positions energy.offset[state]+J-|j-L|; for s1 = s2 the norm is sqrt(2) or 0
 */
std::vector<double> pair_overlaps( const EnergyShell& energy, const Shell& s1, const Shell& s2, const std::string& path );

/**
 * @brief The same overlaps for shells whose radial functions are expanded in oscillator functions: sum over the functions n1, n2 of c_n1 d_n2 R_J(state; n1 n2).
 * @param energies the pair states for E = 0, 1, ... quanta, at least up to the largest E of the pair
 * @param s1 shell of the first nucleon (l, j) @param c expansion of its function
 * @param s2 shell of the second nucleon @param d expansion of its function
 * @param path directory of the Moshinsky brackets
 * @param cut products of coefficients below it are left out
 * @return [k] the values for E = 2k+l1+l2, k = 0, 1, ...
 */
std::vector<std::vector<double>> pair_overlaps( const std::vector<EnergyShell>& energies, const Shell& s1, const MeanField::Expansion& c, const Shell& s2, const MeanField::Expansion& d,
                                                const std::string& path, double cut );

/// The pairs of two shells in one state of relative motion, summed over the c.m. motion
struct PairStateNumber {
    int type; ///< 0: pp, 1: nn, 2: np
    int i1; ///< index in Shell::shells of the first nucleon (the neutron of an np pair)
    int i2; ///< index in Shell::shells of the second nucleon (the proton of an np pair)
    int n; ///< relative radial quantum number
    int l; ///< relative orbital angular momentum
    int S; ///< total spin
    int j; ///< l + S
    int T; ///< total isospin
    double number; ///< number of pairs
};

/**
 * @brief Pair counting: how many pairs of every two shells of the mean field are in which state of relative motion.
 * @param nucleus the nucleus, with any mean field (n belongs to the oscillator functions of the expansion)
 * @return the numbers that are not zero, sorted by type, shells and state; their sum is A(A-1)/2
 */
std::vector<PairStateNumber> pair_state_numbers( const NucleusIso& nucleus );

/// The multipoles q of a sum: min <= q <= max, summed over or kept apart, and the part of the orders k that is wanted
struct MultipoleRange {
    int min; ///< smallest q
    int max; ///< largest q
    bool resolve; ///< false: one term per (lb, la), summed over q (momentum distribution); true: one per (lb, la, q) (Wigner distribution)
    int kmin = 0; ///< smallest order k of the Bessel function with the one-body momentum (l1 in the master formula)
    int kmax = std::numeric_limits<int>::max(); ///< largest order k
};

/**
 * @brief Orbital part of the angular factor of the momentum distribution (eq:ob_master in the manual) for one (lpA, LA, lpB, LB).
 *
 * Holds g_Lambda(lb, la, k), summed over the multipoles q of a range or for every q of it, for all (lb, la, k) allowed by the selection rules. The angular factor
 * of distribution_iso_ob::get_me_corr_both, including the i^a[1+(-1)^a] factor, projected on J is
 * sum_Lambda recoupling(lpA,S,jA,LA,Lambda,J) recoupling(lpB,S,jB,LB,Lambda,J) g_Lambda(lb,la,k).
 */
class OrbitalTable
{
public:
    /// The multipoles of one term: lb couples with LA to q, la with LB to q
    struct Multipole {
        int lb; ///< multipole of the c.m. momentum in the chi integral of B, couples with LA (k' in the master formula)
        int la; ///< multipole of the c.m. momentum in the chi integral of A, couples with LB (k in the master formula)
        int q; ///< q, or -1 if the term is summed over q
    };
    /// All k = kmin, kmin+2, ... for one multipole
    struct Block {
        int index; ///< position of the multipole in multipoles()
        int kmin; ///< first k (l1 in the master formula)
        int nk; ///< number of k values (step 2)
        size_t offset; ///< position of kmin in values()
    };
    /**
     * @brief The multipoles allowed by LA, LB and the range of q.
     * @param LA c.m. orbital angular momentum of the bra
     * @param LB c.m. orbital angular momentum of the ket
     * @param range the multipoles q
     * @return the list, sorted in lb, la, q
     */
    static std::vector<Multipole> multipoles( int LA, int LB, const MultipoleRange& range );
    /**
     * @brief Computes the table.
     * @param lpA relative orbital angular momentum of the bra after the correlation operator
     * @param LA c.m. orbital angular momentum of the bra
     * @param lpB as lpA, for the ket
     * @param LB as LA, for the ket
     * @param range the multipoles q
     */
    OrbitalTable( int lpA, int LA, int lpB, int LB, const MultipoleRange& range );

    /// @return smallest Lambda
    int lambda_min() const { return Lmin; }
    /// @return largest Lambda (smaller than lambda_min() if there is none)
    int lambda_max() const { return Lmax; }
    /// @return the blocks of the multipoles that have a k
    const std::vector<Block>& blocks() const { return block_list; }
    /// @return the values g_Lambda, indexed by Block::offset + (k-kmin)/2
    const double* values( int Lambda ) const { return g.data() + (Lambda-Lmin)*entries; }

private:
    int Lmin, Lmax;
    size_t entries; ///< number of (multipole, k)
    std::vector<Block> block_list;
    std::vector<double> g; ///< values, the entries of one Lambda contiguous
};

/// The ten integrand tables of the momentum and Wigner distributions: mean field, one correlation operator, two, and the interference terms
enum class Term { MF, C, T, S, CC, CT, TT, SS, CS, ST };

/// Selection of the relative quantum numbers of bra (A) and ket (B), -1: all
struct Selection {
    int nA, lA, nB, lB;
};

/// The correlation operators that are included
struct Correlators {
    bool central, tensor, spinisospin;
};

/// Receives a strength: table, first and second state, lb, la, k, q (-1 if summed over q) and the value. Called from several threads at once.
typedef std::function<void( Term, const ProjectedLinks::State&, const ProjectedLinks::State&, int, int, int, int, const IsoMatrixElement& )> StrengthSink;

/**
 * @brief Computes the strengths of the radial integrals of the momentum or Wigner distribution, with the sums over the projections done first.
 *
 * The result equals the sum of the matrix elements get_me and get_me_corr_* of density_iso_ob3 / wigner_iso_ob3 over all linked pair states. In
 * the tables with one or two different correlation operators (C, T, S, CT, CS, ST) the first operator of the name acts on the first state.
 * @param links projected link strengths of the nucleus
 * @param range the multipoles q. The strengths of adjacent ranges add up to those of the whole range; if the range resolves q, every strength belongs to
 * one of them, so a calculation can be split in ranges to save memory (wigner_iso_ob3::compute()). The same holds for ranges of the order k, with
 * or without the sum over q (density_iso_ob3::compute())
 * @param on the correlation operators
 * @param selection selection of the relative states
 * @param sink receives the strengths
 */
void project_strengths( const ProjectedLinks& links, const MultipoleRange& range, const Correlators& on, const Selection& selection, const StrengthSink& sink );

/**
 * @brief Upper bound of the orders k (l1 in the master formula) that project_strengths() can give, to loop over ranges of k.
 * @param links projected link strengths of the nucleus
 * @param qmax largest multipole q
 * @return the bound
 */
int largest_order( const ProjectedLinks& links, int qmax );

} // namespace lca

#endif // PROJECTED_LINKS_H
