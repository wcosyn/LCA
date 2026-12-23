#include "two_body_states.h"
#include <cmath>

namespace lca {

double measured_pair_weight( int TA, int MTA, int two_t3A, int TB, int MTB, int two_t3B, int T )
{
    const double sign= T == 0 ? -1. : 1.; // of the terms that are not diagonal: they cancel in the sum over T
    const double mixed= sign*0.5*M_SQRT1_2;
    if( MTA == MTB ) {
        if( two_t3A != two_t3B ) return 0.;
        if( TA != TB ) return sign*0.25*two_t3A;
        if( MTA == 0 ) return T == 0 ? 0.25 : 0.75;
        if( MTA == two_t3A ) return T; // three equal nucleons
        return 0.5;
    }
    // nucleon 3 exchanges its charge with the pair: one of the two pairs has MT = 0
    if( MTA == -1 && MTB == 0 && two_t3A > two_t3B ) return mixed;
    if( MTB == -1 && MTA == 0 && two_t3B > two_t3A ) return mixed;
    if( MTA == 1 && MTB == 0 && two_t3A < two_t3B ) return mixed*( 2*TB-1 );
    if( MTB == 1 && MTA == 0 && two_t3B < two_t3A ) return mixed*( 2*TA-1 );
    return 0.;
}

} // namespace lca
