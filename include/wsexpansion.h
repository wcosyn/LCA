#ifndef WSEXPANSION_H
#define WSEXPANSION_H
#include "wswf.h"
#include <string>
#include <vector>

/**
 * @brief Expansion of a Woods-Saxon wave function in harmonic oscillator functions with the same l, see thesis appendix B.
 *
 * The constructor computes the coefficients and writes them to `<outputPath>/wsexp<A>_<Z>_<n><l><two_j><two_t>.dat` (rows: n of the oscillator, coefficient).
 */
class WSexpansion {
public:
    /**
     * @brief Constructor, does the expansion and writes the file
     * @param wf the Woods-Saxon wave function (not owned, used in the constructor only)
     * @param A mass number, for the oscillator parameter and the file name
     * @param Z number of protons, for the file name
     * @param a [MeV] hbar omega = a A^(-1/3) - b A^(-2/3)
     * @param b [MeV] see a
     * @param outputPath directory of the file
     * @throws lca::Error if the file cannot be written
     */
    WSexpansion(WSWF* wf, int A, int Z, double a, double b, char* outputPath);
    /**
     * @brief The part of the file names that identifies a state, for `wsexp<name>` and the wave functions `WF<name>`
     * @param A mass number
     * @param Z number of protons: the potential and the functions depend on it
     * @param n quantum numbers of the state
     * @param l see n
     * @param two_j see n
     * @param two_t see n (1 = proton, -1 = neutron)
     * @return `<A>_<Z>_<n><l><two_j><two_t>.dat`
     */
    static std::string file_name(int A, int Z, int n, int l, int two_j, int two_t);
    /// @return the coefficients, normalised to sum of squares 1; the index is n of the oscillator function
    std::vector<double> getCoeff();
    /**
     * @brief Writes the expanded function R(r), r = 0 ... 12 fm, for a comparison with the original one.
     * @param fileName name of the file
     */
    void writeToFile(const char* fileName);

private:
    WSWF* wf;
    std::vector<double> coeff;
    int A;
    char* outputPath;
    int l;
    int n;
    int two_j;
    int two_t;
    double nu; ///< [fm^-2] Nucleus HO parameter
    /// Overlap of the wave function with the oscillator function n_HO, l
    double integrate(int n_HO);
    /// Oscillator function R_nl(x)
    static double radialwf(int n_HO, int l_HO, double x, double nu);
};

#endif // WSEXPANSION_H
