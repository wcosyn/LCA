#ifndef OPTIONS_H
#define OPTIONS_H
/**
 * @file options.h
 * @brief Named (enum) versions of the integer/boolean switches used by the drivers and output headers.
 *
 * The library classes still take the historical bool/int arguments (hard = true for the hard-core
 * central correlation, t = -1/0/+1 for n/all/p, ...); these helpers convert between those and readable
 * names so that command lines, provenance headers and output headers say what was run.
 * Parsing accepts the names and, for backward compatibility, the old numeric forms.
 */
#include <string>
#include <vector>

namespace options {

/** @brief Central correlation function: standard hard-core (legacy `hard=1`) or VMC (`hard=0`). */
enum class Central { HardCore, VMC };
/** @brief Nucleon species an observable refers to; the value is the legacy isospin projection t. */
enum class Nucleon { Neutron = -1, All = 0, Proton = 1 };
/** @brief Which pairs of nucleons contribute (Iso = all isospin channels in one pass). */
enum class Pairs { PP, NN, NP, All, Iso };

/** @brief Which correlation operators are switched on (central needs to be on for tensor). */
struct Correlations {
    bool central;     ///< central correlation
    bool tensor;      ///< tensor correlation
    bool spinisospin; ///< spin-isospin correlation
    /** @param c central  @param t tensor  @param s spin-isospin */
    Correlations(bool c = true, bool t = true, bool s = true) : central(c), tensor(t), spinisospin(s) {}
};

/** @brief Readable name of a central correlation ("hardcore" or "vmc"). @param c the enum value @return static string */
inline const char* name(Central c) { return c == Central::HardCore ? "hardcore" : "vmc"; }
/** @brief Readable name of a nucleon type ("n", "p" or "all"). @param n the enum value @return static string */
inline const char* name(Nucleon n) { return n == Nucleon::Neutron ? "n" : n == Nucleon::Proton ? "p" : "all"; }
/** @brief Readable name of a pair selection ("pp", "nn", "np", "all" or "iso"). @param p the enum value @return static string */
inline const char* name(Pairs p) {
    switch (p) { case Pairs::PP: return "pp"; case Pairs::NN: return "nn"; case Pairs::NP: return "np"; case Pairs::All: return "all"; default: return "iso"; }
}
/** @brief Convert to the legacy `hard` flag. @param c the enum value @return true for the hard-core correlation */
inline bool is_hard(Central c) { return c == Central::HardCore; }

/**
 * @brief Text description of a correlation selection, e.g. "central,tensor,spinisospin".
 * @param c the selection
 * @param central_type if non-empty, written after the central entry, e.g. "central(hardcore),..."
 * @return the description
 */
std::string describe(const Correlations& c, const std::string& central_type = "");

/**
 * @brief Parse "all" or a comma separated subset of central,tensor,spinisospin.
 * @param s text to parse
 * @return the selection
 * @throws std::invalid_argument on an unknown or malformed entry
 */
Correlations parse_correlations(const std::string& s);

/**
 * @brief Parse a central correlation type.
 * @param s hardcore|hard|1 or vmc|soft|0
 * @return the enum value
 * @throws std::invalid_argument if s is not accepted
 */
Central parse_central(const std::string& s);
/**
 * @brief Parse a nucleon type.
 * @param s p|n|all (the legacy numbers 1|-1|0 are not accepted, it was always text)
 * @return the enum value
 * @throws std::invalid_argument if s is not accepted
 */
Nucleon parse_nucleon(const std::string& s);
/**
 * @brief Parse a pair selection.
 * @param s pp|nn|np|pn|all|iso (pn is the same as np)
 * @return the enum value
 * @throws std::invalid_argument if s is not accepted
 */
Pairs parse_pairs(const std::string& s);

}
#endif
