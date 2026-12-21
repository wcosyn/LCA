#include "options.h"
#include <stdexcept>
#include <sstream>

namespace options {

std::string describe(const Correlations& c, const std::string& central_type) {
    std::string s;
    if (c.central) s += central_type.empty() ? "central" : "central(" + central_type + ")";
    if (c.tensor) s += std::string(s.empty() ? "" : ",") + "tensor";
    if (c.spinisospin) s += std::string(s.empty() ? "" : ",") + "spinisospin";
    return s.empty() ? "none" : s;
}

std::string Settings::tag() const {
    std::ostringstream s;
    s << name(central) << "_";
    if (corr.central && corr.tensor && corr.spinisospin) s << "all";
    else if (!corr.central && !corr.tensor && !corr.spinisospin) s << "none";
    else s << (corr.central ? "c" : "") << (corr.tensor ? "t" : "") << (corr.spinisospin ? "s" : "");
    s << "_a" << a << "_b" << b << "_q" << qmax;
    return s.str();
}

Correlations parse_correlations(const std::string& s) {
    if (s == "all") return Correlations(true, true, true);
    Correlations c(false, false, false);
    std::stringstream ss(s); std::string item;
    while (std::getline(ss, item, ',')) {
        if (item == "central") c.central = true;
        else if (item == "tensor") c.tensor = true;
        else if (item == "spinisospin") c.spinisospin = true;
        else throw std::invalid_argument("'" + item + "' is not one of central|tensor|spinisospin (or 'all')");
    }
    if (!c.central && !c.tensor && !c.spinisospin) throw std::invalid_argument("empty correlation list; use e.g. central,tensor,spinisospin or all");
    if (c.tensor && !c.central) throw std::invalid_argument("the tensor correlation is only implemented on top of the central one (add central)");
    return c;
}

Central parse_central(const std::string& s) {
    if (s == "hardcore" || s == "hard" || s == "1") return Central::HardCore;
    if (s == "vmc" || s == "VMC" || s == "soft" || s == "0") return Central::VMC;
    throw std::invalid_argument("'" + s + "' is not one of hardcore|hard|1 (standard) or vmc|soft|0 (VMC)");
}

Layout parse_layout(const std::string& s) {
    if (s == "legacy") return Layout::Legacy;
    if (s == "tree") return Layout::Tree;
    throw std::invalid_argument("'" + s + "' is not one of legacy|tree");
}

Nucleon parse_nucleon(const std::string& s) {
    if (s == "p") return Nucleon::Proton;
    if (s == "n") return Nucleon::Neutron;
    if (s == "all") return Nucleon::All;
    throw std::invalid_argument("'" + s + "' is not one of p|n|all");
}

Pairs parse_pairs(const std::string& s) {
    if (s == "pp") return Pairs::PP;
    if (s == "nn") return Pairs::NN;
    if (s == "np" || s == "pn") return Pairs::NP;
    if (s == "all") return Pairs::All;
    if (s == "iso") return Pairs::Iso;
    throw std::invalid_argument("'" + s + "' is not one of pp|nn|np|pn|all|iso");
}

}
