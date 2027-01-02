#ifndef RELATIVE_SELECTION_H
#define RELATIVE_SELECTION_H
/**
 * @file relative_selection.h
 * @brief Selections of pair states by their quantum numbers: lca::RelativeSelection, the parameter of the norm, radius and kinetic-energy operators, and
 *        lca::StateSelection (correlated pair) and lca::MeasuredPair of the two-body momentum distributions.
 */
#include <string>

namespace lca {

/** @brief Restricts the sums of an operator to pair states with given relative quantum numbers; -1 (default) = all. */
struct RelativeSelection {
    int nA = -1; ///< relative n of the bra
    int lA = -1; ///< relative orbital momentum l of the bra
    int nB = -1; ///< relative n of the ket
    int lB = -1; ///< relative orbital momentum l of the ket
};

/**
 * @brief Selection of the **measured** pair in the two-body momentum distributions by its total spin and isospin; -1 (default) = all.
 *
 * In the mean field and the two-body part the measured pair is the correlated one, in the three-body part it shares one nucleon with it.
 */
struct MeasuredPair {
    int S = -1; ///< total spin of the two measured nucleons
    int T = -1; ///< their total isospin

    /// @return true if something is selected
    bool any() const { return S >= 0 || T >= 0; }
    /// @return the selected values as "_mS0_mT1", empty without selection (for file names)
    std::string tag() const { return ( S >= 0? "_mS"+std::to_string( S ) : "" )+( T >= 0? "_mT"+std::to_string( T ) : "" ); }
    /// @return the selected values as " mS=0 mT=1" (m = measured; the former names of the options, kept for the headers and file names), empty without selection
    std::string describe() const { return ( S >= 0? " mS="+std::to_string( S ) : "" )+( T >= 0? " mT="+std::to_string( T ) : "" ); }
};

/**
 * @brief Selection of the **correlated** pair in the two-body momentum distributions; -1 (default) = all.
 *
 * n and l belong to the mean-field state, before the correlation operator acts (the tensor operator changes l by 2); S and T are conserved by it.
 * The bra has nA, lA and the ket nB, lB, or the other way around: the two orders give the same distribution, weight() is their average.
 */
struct StateSelection {
    int nA = -1; ///< relative n of the bra
    int lA = -1; ///< relative orbital momentum l of the bra
    int nB = -1; ///< relative n of the ket
    int lB = -1; ///< relative orbital momentum l of the ket
    int S = -1; ///< total spin of both
    int T = -1; ///< total isospin of both; with -1 also the interference of T = 0 and T = 1 of np pairs (in the three-body part)

    /// @return true if something is selected
    bool any() const { return nA >= 0 || lA >= 0 || nB >= 0 || lB >= 0 || S >= 0 || T >= 0; }
    /**
     * @brief Share of the pair of states in the selection.
     * @tparam State a type with the members n, l, S, T
     * @param a one state
     * @param b the other state
     * @return 1 if both orders (a bra, b ket) and (b bra, a ket) are selected, 0.5 for one of them, 0 for none
     */
    template <class State> double weight( const State& a, const State& b ) const
    {
        const auto is = []( int wanted, int value ) { return wanted < 0 || wanted == value; };
        if( !( is( S, a.S ) && is( S, b.S ) && is( T, a.T ) && is( T, b.T ) ) ) return 0.;
        const auto bra = [&]( const State& s ) { return is( nA, s.n ) && is( lA, s.l ); };
        const auto ket = [&]( const State& s ) { return is( nB, s.n ) && is( lB, s.l ); };
        return 0.5*( ( bra( a ) && ket( b ) )+( bra( b ) && ket( a ) ) );
    }
    /**
     * @brief The selection for the mean field and the two-body part, where the measured pair is the correlated one.
     * @param measured S and T of the measured pair
     * @return this selection with S and T of both; if they contradict each other, a selection without any state (S or T = 2)
     */
    StateSelection with( const MeasuredPair& measured ) const
    {
        const auto both = []( int a, int b ) { return a < 0? b : b < 0 || a == b? a : 2; };
        StateSelection result = *this;
        result.S= both( S, measured.S );
        result.T= both( T, measured.T );
        return result;
    }
    /// @return the selected values as "_nA0_S1", empty without selection (for file names, see options::file_suffix)
    std::string tag() const { return text( "_", "" ); }
    /// @return the selected values as " nA=0 S=1", empty without selection
    std::string describe() const { return text( " ", "=" ); }

private:
    std::string text( const std::string& before, const std::string& between ) const
    {
        std::string result;
        const auto add = [&]( const char* name, int value ) { if( value >= 0 ) result+= before+name+between+std::to_string( value ); };
        add( "nA", nA ); add( "lA", lA ); add( "nB", nB ); add( "lB", lB ); add( "S", S ); add( "T", T );
        return result;
    }
};

} // namespace lca
#endif // RELATIVE_SELECTION_H
