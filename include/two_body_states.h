#ifndef LCA_TWO_BODY_STATES_H
#define LCA_TWO_BODY_STATES_H
/**
 * @file two_body_states.h
 * @brief Pieces shared by the reference operators for two-body quantities (lca::TwoBodyNorm, lca::TripletRelativeDensity, lca::PairSumDensity): sums over the states of a pair or a triplet,
 *        the Kronecker deltas and the selections.
 *
 * The matrix elements of these operators are written once, as templates on the type of the states: Newcoef (states of one pair) and Paircoef (states collected
 * over all pairs) have the same getters, as do Threebodycoef and Tripletcoef for triplets.
 */
#include "nucleus.h"
#include "relative_selection.h"

namespace lca {

/**
 * @brief Sum of a matrix element over all combinations of two states (A, B) of a pair.
 * @tparam Element callable `double( const Newcoef& a, const Newcoef& b, double value )`, value = product of the two coefficients
 * @param pair the pair, with the occupation of its shells in the coefficients
 * @param element the matrix element
 * @return the sum
 */
template <class Element> double sum_states( Pair* pair, const Element& element )
{
    double sum= 0.;
    for( int i= 0; i < pair->get_number_of_coeff(); i++ ) {
        Newcoef* a;
        double norm_a;
        pair->getCoeff( i, &a, &norm_a );
        for( int j= 0; j < pair->get_number_of_coeff(); j++ ) {
            Newcoef* b;
            double norm_b;
            pair->getCoeff( j, &b, &norm_b );
            sum+= element( *a, *b, norm_a*a->getCoef()*norm_b*b->getCoef() );
        }
    }
    return sum;
}

/// Same for the states of a triplet: `double( const Threebodycoef& a, const Threebodycoef& b, double value )`
template <class Element> double sum_states( Triplet* triplet, const Element& element )
{
    double sum= 0.;
    for( int i= 0; i < triplet->getSize(); i++ ) {
        Threebodycoef* a;
        double norm_a;
        triplet->getCoeff( i, &a, &norm_a );
        for( int j= 0; j < triplet->getSize(); j++ ) {
            Threebodycoef* b;
            double norm_b;
            triplet->getCoeff( j, &b, &norm_b );
            sum+= element( *a, *b, norm_a*a->getvalue()*norm_b*b->getvalue() );
        }
    }
    return sum;
}

/// @return true if two pair states agree in S, j, mj, T, MT and L, ML: all that the correlation operators and an average over the directions conserve (n, l, N may differ)
template <class State> bool same_channel( const State& a, const State& b )
{
    return a.getS() == b.getS() && a.getj() == b.getj() && a.getmj() == b.getmj() && a.getT() == b.getT() && a.getMT() == b.getMT() && a.getL() == b.getL() && a.getML() == b.getML();
}

/**
 * @brief Selection of two states of a pair: a has nA, lA, b has nB, lB, both have S and T.
 *
 * Not symmetrised, unlike StateSelection::weight(): the sums of operator_virtual contain both orders.
 */
template <class State> bool selected( const StateSelection& s, const State& a, const State& b )
{
    const auto is= []( int wanted, int value ) { return wanted < 0 || wanted == value; };
    return is( s.nA, a.getn() ) && is( s.lA, a.getl() ) && is( s.nB, b.getn() ) && is( s.lB, b.getl() ) && is( s.S, a.getS() ) && is( s.T, a.getT() );
}

/// The same for the correlated pair (nucleons 1 and 2) of a triplet; S and T of the selection belong to the measured pair and are not used here
template <class State> bool selected_12( const StateSelection& s, const State& a, const State& b )
{
    const auto is= []( int wanted, int value ) { return wanted < 0 || wanted == value; };
    return is( s.nA, a.getn12() ) && is( s.lA, a.getl12() ) && is( s.nB, b.getn12() ) && is( s.lB, b.getl12() );
}

/// Both orders of A and B averaged (1, 0.5 or 0), for the terms with one correlation operator, of which operator_virtual calculates one order twice
template <class State> double weight_12( const StateSelection& s, const State& a, const State& b )
{
    return 0.5*( selected_12( s, a, b )+selected_12( s, b, a ) );
}

/**
 * @brief Matrix element of the projection of nucleons (1,3) on a total isospin T, (3+tau1.tau3)/4 for T = 1 and (1-tau1.tau3)/4 for T = 0, between states with the isospin of nucleons 1 and 2 coupled.
 *
 * The correlated pair is (1,2), the measured one (1,3) (and (2,3), which gives the same and is a factor 2 in the operators), so a selection of T of the measured pair mixes the isospins of the correlated one. The same
 * recoupling holds for the spin (S for T, MS for MT, two_ms3 for two_t3).
 *
 * @param TA, MTA isospin of the pair (1,2) in state A
 * @param two_t3A twice the isospin projection of nucleon 3 in A
 * @param TB, MTB, two_t3B the same for B
 * @param T wanted isospin of the measured pair, 0 or 1
 * @return [] the matrix element, 0 if there is none; the sum over T = 0, 1 is 1 for equal states, 0 otherwise
 */
double measured_pair_weight( int TA, int MTA, int two_t3A, int TB, int MTB, int two_t3B, int T );

/**
 * @brief Isospin factor between two states of a triplet: a delta without selection, else measured_pair_weight().
 * @param a, b the states
 * @param T isospin of the measured pair, -1: all
 * @return [] the factor
 */
template <class State> double isospin_weight( const State& a, const State& b, int T )
{
    if( T < 0 ) return a.gettwo_t3() == b.gettwo_t3() && a.getT12() == b.getT12() && a.getMT12() == b.getMT12();
    return measured_pair_weight( a.getT12(), a.getMT12(), a.gettwo_t3(), b.getT12(), b.getMT12(), b.gettwo_t3(), T );
}

} // namespace lca
#endif // LCA_TWO_BODY_STATES_H
