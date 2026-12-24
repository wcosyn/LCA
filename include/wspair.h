#ifndef WSPAIR_H
#define WSPAIR_H
#include "pair.h"
#include "wsexpansion.h"

#include <map>
#include <memory>
#include <string>
#include <vector>

/**
 * @brief Antisymmetric pair of two nucleons in Woods-Saxon states, expanded in pairs of oscillator states.
 *
 * With the expansions \f$ |\alpha_1\rangle=\sum_i c_i|i\rangle \f$ and \f$ |\alpha_2\rangle=\sum_j d_j|j\rangle \f$ (i, j: n of the oscillator) the pair is
 * \f$ \sum_{ij} c_i d_j |ij\rangle \f$ with the oscillator pairs (Pair) \f$ |ij\rangle \f$, so everything that can be calculated for a Pair follows.
 */
class WSPair {
public:
    /**
     * @brief Constructor
     * @param recmoshPath path of the Moshinsky brackets
     * @param wsexpPath path of the expansions `wsexp<A>_<Z>_<n><l><j><t>.dat`, or of the wave functions `WF<A>_<Z>_<n><l><j><t>.dat` they are made from
     * @param output path for new expansion files
     * @param A mass number, for the oscillator parameter and the file names
     * @param Z number of protons, for the file names
     * @param n1 quantum numbers of nucleon 1: n, l, 2j, 2mj, 2t (1 = proton, -1 = neutron)
     * @param l1 see n1
     * @param j1 see n1
     * @param mj1 see n1
     * @param t1 see n1
     * @param n2 quantum numbers of nucleon 2
     * @param l2 see n2
     * @param j2 see n2
     * @param mj2 see n2
     * @param t2 see n2
     */
    WSPair(char* recmoshPath, char* wsexpPath, char* output, int A, int Z, int n1, int l1, int j1, int mj1, int t1, int n2, int l2, int j2, int mj2, int t2);
    /// @return number of oscillator pairs in the expansion
    int get_number_of_ho_pairs() { return vectorpair.size(); }
    /**
     * @brief One term of the expansion in oscillator pairs
     * @param i index, 0 ... get_number_of_ho_pairs()-1
     * @param[out] pair the oscillator pair (owned by this object)
     * @param[out] factor its coefficient c_i d_j
     */
    void getHoPair(u_int i, Pair** pair, double* factor);
    /// @return norm of the pair state (1 up to the cutoffs of the expansions), without the occupation weight
    double getSum() { return sum; }
    /// @param n weight of the pair: its occupation probability in an open shell
    void setnorm(double n) { norm = n; }
    /// @return the weight set by setnorm()
    double getnorm() { return norm; }
    /**
     * @brief Weight of the pair times the probability to find it with relative orbital momentum l
     *
     * The amplitudes of the oscillator pairs are added before they are squared: different oscillator pairs contain the same relative and c.m. states.
     * @param l relative orbital momentum, -1 for all
     * @return the probability times getnorm()
     */
    double getRelPair(int l);

private:
    /// Expansion coefficients of one state, from its file; the file is made from the wave function if it does not exist
    std::vector<double> readExpansion(const char* wsexpPath, int n, int l, int two_j, int two_t) const;
    /// Makes the oscillator pairs and the amplitudes
    void expansion();
    int n1, l1, j1, mj1, t1;
    int n2, l2, j2, mj2, t2;
    int A, Z;
    char* recmoshPath;
    char* output;
    std::vector<double> vector1;                   ///< expansion of nucleon 1
    std::vector<double> vector2;                   ///< expansion of nucleon 2
    std::vector<std::unique_ptr<Pair>> vectorpair; ///< owned pairs
    std::map<int, double> probability;             ///< probability per relative orbital momentum l
    double sum;
    double norm;
};

#endif // WSPAIR_H
