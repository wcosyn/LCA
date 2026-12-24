#ifndef TRIPLETCOEF_H
#define TRIPLETCOEF_H
#include <map>
#include "threebodycoef.h"

/*
 * Same as Paircoef but for Triplets
 */
class Tripletcoef
{
private:
    int n12;
    int l12;
    int S12;
    int j12;
    int mj12;
    int T12;
    int MT12;
    int n123;
    int l123;
    int ml123;
    int N123;
    int L123;
    int ML123;
    int two_ms3;
    int two_t3;
    double value;
    std::map< Tripletcoef*, double > links;
    int number_of_links;
public:
    Tripletcoef( int n12, int l12, int S12, int j12, int mj12, int T12, int MT12, int N123, int L123, int ML123, int n123, int l123, int ml123, int two_ms3, int two_t3 );
    Tripletcoef( Threebodycoef* coef );
    ~Tripletcoef();
    int getn12() const {
        return n12;
    };
    int getl12() const {
        return l12;
    };
    int getS12() const {
        return S12;
    };
    int getj12() const {
        return j12;
    };
    int getmj12() const {
        return mj12;
    };
    int getT12() const {
        return T12;
    };
    int getMT12() const {
        return MT12;
    };
    int getN123() const {
        return N123;
    };
    int getL123() const {
        return L123;
    };
    int getML123() const {
        return ML123;
    };
    int getn123() const {
        return n123;
    };
    int getl123() const {
        return l123;
    };
    int getml123() const {
        return ml123;
    };
    int gettwo_ms3() const {
        return two_ms3;
    };
    int gettwo_t3() const {
        return two_t3;
    };
    void add( Tripletcoef* pc, double val);
    void add( double val);
    int get_number_of_links();
    double get_value() const {
        return value;
    };
    /// @return the linked states and the link strengths
    const std::map< Tripletcoef*, double >& get_links() const { return links; }
};

#endif //TRIPLETCOEF_H
