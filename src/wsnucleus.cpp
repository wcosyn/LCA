#include "lca_error.h"
#include "log.h"
#include "wsnucleus.h"

#include <algorithm>
using std::min;
#include <memory>
#include <vector>
using std::vector;
#include <iostream>
using std::endl;
using std::cerr;


WSNucleus::WSNucleus( char* recmosh_inputdir, char* wsexp_inputdir, char* resultdir, int A, int Z )
{
    this->recmosh_inputdir= recmosh_inputdir;
    this->wsexp_inputdir= wsexp_inputdir;
    this->resultdir= resultdir;
    this->Z = Z;
    this->A = A;
    this->N = A-Z;
    pairsMade= false;
}

WSNucleus::~WSNucleus()
{
    lca::logger::debug() << "wsnucleus removed " << endl;

}

double WSNucleus::getLPairs( int l )
{
    if( pairsMade== false ) makepairs();
    double sum= 0;
    vector< std::unique_ptr<WSPair> >::iterator it;
    for( it= pairs.begin(); it!= pairs.end(); it++ ) {
        double val= (*it)->getRelPair( l);
        sum += val;
    }
    return sum;

}

int WSNucleus::get_number_of_pairs()
{
    if( pairsMade==false ) makepairs();
    return number_of_pairs;
}

WSPair* WSNucleus::getPair( int i )
{
    if( pairsMade == false ) makepairs();
    if( i >= number_of_pairs ) {
        throw lca::Error("WSNucleus::get_Pairs " + std::to_string(i) + " index out of range");
    }
    return pairs[i].get();
}

void WSNucleus::makepairs()
{
    if( pairsMade== true) return;
    const int t1 = getT1();
    const int t2 = getT2();
    const int A1 = getA1();
    const int A2 = getA2();
    // protons and neutrons fill the same shells in the same order
    const vector< Shell >& shells= Shell::shells;
    int before1 = 0; // nucleons of the first species in the lower shells
    for( size_t i1= 0; i1 < shells.size() && before1 < A1; i1++ ) {
        const int n1= shells[i1].getN();
        const int l1= shells[i1].getL();
        const int twoj1= shells[i1].getTwo_j();
        const int q1 = twoj1+ 1;
        const int occupied1 = min( q1, A1-before1 );

        // equal nucleons: every pair of shells once. Different nucleons: all shells of the second species
        int before2 = (t1==t2)? before1 : 0;
        for( size_t i2= (t1==t2)? i1 : 0; i2 < shells.size() && before2 < A2; i2++) {
            const int n2= shells[i2].getN();
            const int l2= shells[i2].getL();
            const int twoj2= shells[i2].getTwo_j();
            const int q2 = twoj2+ 1;
            const int occupied2 = min( q2, A2-before2 );
            before2 += q2;

            // probability that the two states are both occupied (as in Nucleus::makepairs)
            const bool same = t1==t2 && i1==i2;
            const double weight = same? occupied1*(occupied1-1.)/q1/(q1-1.) : double( occupied1 )/q1*occupied2/q2;
            if( weight == 0. ) continue; // a single nucleon in the shell has no partner there

            for( int two_mj1 = -twoj1; two_mj1 < twoj1+1; two_mj1+=2 ) {
                for( int two_mj2 = -twoj2; two_mj2 < twoj2+1; two_mj2+=2 ) {
                    if( same && two_mj2 <= two_mj1 ) continue;
                    std::unique_ptr<WSPair> pair = std::make_unique<WSPair>(recmosh_inputdir, wsexp_inputdir, resultdir, A, Z, n1, l1, twoj1, two_mj1, t1, n2, l2, twoj2, two_mj2, t2);
                    pair->setnorm( weight );
                    if( pair->getSum() < 0.9 ) {
                        cerr << "CHECK " << __FILE__ << ":" << __LINE__ << ": norm " << pair->getSum() << " of pair " << n1 << l1 << twoj1 << two_mj1 << " " << n2 << l2 << twoj2 << two_mj2 << endl;
                    }
                    pairs.push_back( std::move(pair) );
                }
            }
        }
        before1 += q1;
    }
    number_of_pairs= pairs.size();
    lca::logger::debug() << number_of_pairs << " " << t1 << t2 << " pairs made." << endl;
    pairsMade = true;
}
