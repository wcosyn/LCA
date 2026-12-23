#ifndef NUCLEUS_ISO_H
#define NUCLEUS_ISO_H

#include "pair.h"
#include "newcoef.h"
#include "isopaircoef.h"
#include "triplet.h"
#include "tripletcoef.h"
#include "shell.h"

#include <map>
#include <memory>
#include <mutex>
#include <vector>
#include <string>

namespace lca { class ProjectedLinks; }



/**
 * \brief Class that combines the Paircoefs functionality of the different isospin combination other classes. 
 * 
 *  Only paircoefs implemented for now.
 * We don't cair about the pairs as computing matrix elements is quicker using paircoefs.
 * Triples later.  Use this to calculate matrix elements of operators, it does not store Pair information any more!  For that use the nucleus derived classes!!
 *
 * - Contrary to the other nucleus classes the IsoPaircoefs list is made the moment the object is instantiated.  Since we use it to compute matrix elements we will need it anyway.
 * - Makes all Paircoefs for the given nucleus and distinguishes different isospin pairs .  Since we don't use the pairs explicitly any more these are not stored.
 * - Pairs will have common paircoefs, so working with paircoefs is to prevent calculating the same ME multiple times.  
 * - Idem for triplets and tripletscoefs [TODO]
 */
class NucleusIso
{
public:
    /**
     * \brief  Constructor:
     * @param inputdir path input directory where Moshinsky brackets are stored
     * @param resultdir path output directory where Moshinsky brackets are written out and also prints from nucleus (number of pairs) etc
     * @param A the nucleus' mass number
     * @param Z the nucleus' number of protons
     */
    NucleusIso( const std::string & inputdir, const std::string & resultdir, const int A, const int Z);
    /**
     * \brief Destructor
     */
    ~NucleusIso();


    /**
     * \brief Get mass number
     */
    int getA() const{
        return A;
    };
    /**
     * \brief Get proton number
     */
    int getZ() const{
            return Z;
    }
    /// @return directory of the Moshinsky brackets
    const std::string& getInputdir() const { return inputdir; }
    /**
     * \brief Get neutron number
     */
    int getN() const{
        return N;
    }

    /**
     * \brief Give total number of paircoefs made.
     */
    /**
     * @brief Number of pair states with projections, see getIsoPaircoefs()
     * @return the number of pair states
     */
    int get_number_of_iso_paircoefs() const{
        return getIsoPaircoefs().size();
    }

    /**
     * @brief All pair states |n (l S) j mj, N L ML, T> with their links. Made at the first call, which takes minutes for A ~ 200; operators that only
     * need projected_links() do not use them. The first call is thread safe, but runs on one thread inside a parallel region.
     * @return map from the key of the state to the state
     */
    const std::map<std::string, IsoPaircoef>& getIsoPaircoefs() const;

    /**
     * @brief The link strengths projected on the total angular momentum of the pair states (lca::ProjectedLinks), made at the first call and kept.
     * They are computed from the shell pairs (lca::shell_pairs()), without the pair states of getIsoPaircoefs().
     * The first call is not thread safe: do not make it inside a parallel region.
     * @return the projected links of this nucleus
     */
    const lca::ProjectedLinks& projected_links() const;
    /**
     * @brief Replaces the projected links, e.g. by those of a part of the shell pairs or by the reference made from getIsoPaircoefs().
     * @param links the links used from now on by the operators of this nucleus
     */
    void set_projected_links( std::shared_ptr<const lca::ProjectedLinks> links ) { projected = std::move( links ); }

private:

    /**
     * \brief Make IsoPaircoefs from list of pairs that is first generated
     */
    void makeisopaircoefs() const;


    /**
     * @brief container for all Paircoefs. 
     * 
     * - It is indexed by the quantum numbers of the coupled state 
     * through a string as follows: n << l << S << j << mj << "." << N << L << ML << "." << T;
     * - It contains Paircoef objects
     * 
     * @see Newcoef::Newcoef constructor for key_iso definition
     * 
     */
    mutable std::map< std::string, IsoPaircoef> isopaircoefs; ///< see getIsoPaircoefs()
    mutable std::once_flag isopaircoefs_flag; ///< for the first call of getIsoPaircoefs()

    mutable std::shared_ptr<const lca::ProjectedLinks> projected; ///< see projected_links()

    std::string inputdir;         ///< Path to input directory
    std::string resultdir;        ///< Path to result/output directory

protected:
    int Z; ///< Number of protons
    int A; ///< Number of nucleons
    int N; ///< Number of neutrons

};

#endif // NUCLEUS_ISO_H
