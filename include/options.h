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

/// central correlation function: standard hard-core ("hard=1") or VMC ("hard=0")
enum class Central { HardCore, VMC };
/// nucleon species an observable refers to; value = the legacy isospin projection t
enum class Nucleon { Neutron = -1, All = 0, Proton = 1 };
/// which pairs of nucleons contribute
enum class Pairs { PP, NN, NP, All, Iso };

/// which correlation operators are switched on (central needs to be on for tensor)
struct Correlations {
    bool central, tensor, spinisospin;
    Correlations(bool c = true, bool t = true, bool s = true) : central(c), tensor(t), spinisospin(s) {}
};

inline const char* name(Central c) { return c == Central::HardCore ? "hardcore" : "vmc"; }
inline const char* name(Nucleon n) { return n == Nucleon::Neutron ? "n" : n == Nucleon::Proton ? "p" : "all"; }
inline const char* name(Pairs p) {
    switch (p) { case Pairs::PP: return "pp"; case Pairs::NN: return "nn"; case Pairs::NP: return "np"; case Pairs::All: return "all"; default: return "iso"; }
}
inline bool is_hard(Central c) { return c == Central::HardCore; }

/// "central,tensor,spinisospin" style list ("central(hardcore),..." if a central correlation type is given)
std::string describe(const Correlations& c, const std::string& central_type = "");

/// parse "all" or a comma separated subset of central,tensor,spinisospin; throws std::invalid_argument
Correlations parse_correlations(const std::string& s);

/// accepted: hardcore|hard|1 and vmc|soft|0; throws std::invalid_argument
Central parse_central(const std::string& s);
/// accepted: p|n|all (legacy: 1|-1|0 are not accepted for the nucleon type, it was always text)
Nucleon parse_nucleon(const std::string& s);
/// accepted: pp|nn|np|pn|all|iso
Pairs parse_pairs(const std::string& s);

}
#endif
