#include "options.h"
#include "shell.h"
#include <algorithm>
#include <iomanip>
#include <cmath>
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

namespace {
/**
 * @brief Values 0, step, 2 step, ... up to max.
 * @param max largest value
 * @param step step
 * @param limit largest max that is accepted
 * @param name "k", "r" or "P", for the messages
 * @return the values
 * @throws std::invalid_argument for a value out of range or too many points
 */
std::vector<double> equal_steps(double max, double step, double limit, const std::string& name) {
    if (!(max > 0. && max <= limit)) throw std::invalid_argument(name + "max must be larger than 0 and at most " + std::to_string((int)limit));
    if (!(step > 0. && step <= max)) throw std::invalid_argument(name + "step must be larger than 0 and at most " + name + "max");
    const double steps = std::floor(max / step + 1e-6); // the small number: max is meant to be a multiple of step
    if (steps + 1. > (double)Grid::MAX_POINTS) throw std::invalid_argument("too many points in the " + name + " grid, at most " + std::to_string(Grid::MAX_POINTS));
    std::vector<double> values((std::size_t)steps + 1);
    for (std::size_t i = 0; i < values.size(); i++) values[i] = i * step;
    return values;
}
}

std::vector<double> Grid::k() const { return equal_steps(kmax, kstep, K_LIMIT, "k"); }

std::vector<double> Grid::r(int A) const {
    if (!(rmax >= 0. && rstep >= 0.)) throw std::invalid_argument("rmax and rstep must be positive");
    const double range = 2.5 * std::pow(A, 1. / 3.); // [fm], well outside of the nucleus
    const double step = rstep > 0. ? rstep : range / 50.;
    const std::vector<double> values = equal_steps(rmax > 0. ? rmax : 49. * range / 50., step, R_LIMIT, "r");
    if (values.size() * k().size() > MAX_WIGNER) throw std::invalid_argument("too many points (k, r), at most " + std::to_string(MAX_WIGNER));
    return values;
}

std::vector<double> Grid::density_r() const {
    if (!(rmax >= 0. && rstep >= 0.)) throw std::invalid_argument("rmax and rstep must be positive");
    return equal_steps(rmax > 0. ? rmax : 15., rstep > 0. ? rstep : 0.1, R_LIMIT, "r");
}

std::vector<double> PairGrid::k() const { return equal_steps(kmax, kstep, LIMIT, "k"); }

std::vector<double> PairGrid::P() const {
    const std::vector<double> values = equal_steps(Pmax, Pstep, LIMIT, "P");
    if (values.size() * k().size() > MAX_POINTS) throw std::invalid_argument("too many points (P, k), at most " + std::to_string(MAX_POINTS));
    return values;
}

std::string PairGrid::tag() const {
    const PairGrid standard;
    std::ostringstream s;
    if (kmax != standard.kmax) s << "_kmax" << kmax;
    if (kstep != standard.kstep) s << "_kstep" << kstep;
    if (Pmax != standard.Pmax) s << "_Pmax" << Pmax;
    if (Pstep != standard.Pstep) s << "_Pstep" << Pstep;
    return s.str();
}

std::string Grid::tag() const {
    const Grid standard;
    std::ostringstream s;
    if (kmax != standard.kmax) s << "_kmax" << kmax;
    if (kstep != standard.kstep) s << "_kstep" << kstep;
    if (rmax != standard.rmax) s << "_rmax" << rmax;
    if (rstep != standard.rstep) s << "_rstep" << rstep;
    return s.str();
}

int grid_precision(const std::vector<double>& values) {
    int digits = 3;
    if (values.size() < 2) return digits;
    const double tolerance = 1e-3 * (values[1] - values[0]);
    for (double x : values) {
        for (; digits < 12; digits++) {
            std::ostringstream s;
            s << std::scientific << std::setprecision(digits) << x;
            if (std::fabs(std::stod(s.str()) - x) <= tolerance) break;
        }
    }
    return digits;
}

namespace {
/** @brief The mean field in a file name. @param s the settings @return "_ws", "_wsfit", "_wsown" (own parameters), "_ws_quanta14", empty for the oscillator */
std::string mean_field_tag(const Settings& s) {
    if (s.mean_field == MeanField::Oscillator) return "";
    const std::string field = s.potential ? "_wsown" : std::string("_") + name(s.mean_field);
    return s.quanta > 0 ? field + "_quanta" + std::to_string(s.quanta) : field;
}
}

int Settings::largest_quanta(int A, int Z) const {
    if (quanta > 0) return quanta;
    int highest = 0;
    for (int nucleons : {Z, A - Z}) {
        if (nucleons == 0) continue;
        int last, capacity;
        Shell::get_shell_max(nucleons, last, capacity);
        for (int i = 0; i <= last; i++) highest = std::max(highest, 2 * Shell::shells[i].getN() + Shell::shells[i].getL());
    }
    return highest + 10;
}

lca::WoodsSaxon Settings::woods_saxon() const {
    if (mean_field == MeanField::Oscillator) throw lca::Error("the oscillator mean field has no Woods-Saxon potential");
    if (potential) return *potential;
    return mean_field == MeanField::WoodsSaxon ? lca::WoodsSaxon() : lca::WoodsSaxon::fitted(hard());
}

std::string Settings::field_name() const {
    if (mean_field == MeanField::Oscillator) return "oscillator";
    if (potential) {
        std::ostringstream s;
        const lca::WoodsSaxon& w = *potential;
        s << std::setprecision(17) << "woods-saxon own";
        for (double x : {w.V, w.kappa, w.radius, w.offset, w.a, w.lambda, w.radius_so, w.V_surface}) s << " " << x;
        return s.str();
    }
    return mean_field == MeanField::WoodsSaxon ? "woods-saxon" : std::string("woods-saxon fit ") + name(central);
}

std::string Settings::tag() const {
    std::ostringstream s;
    s << name(central) << "_";
    if (corr.central && corr.tensor && corr.spinisospin) s << "all";
    else if (!corr.central && !corr.tensor && !corr.spinisospin) s << "none";
    else s << (corr.central ? "c" : "") << (corr.tensor ? "t" : "") << (corr.spinisospin ? "s" : "");
    s << "_a" << a << "_b" << b << mean_field_tag(*this) << (cm ? "_cm" : "") << grid.tag();
    return s.str();
}

std::string Settings::difference(const Settings& standard) const {
    std::ostringstream s;
    if (central != standard.central) s << "_" << name(central);
    if (a != standard.a) s << "_a" << a;
    if (b != standard.b) s << "_b" << b;
    if (qmax != standard.qmax) s << "_q" << qmax;
    if (mean_field != standard.mean_field || quanta != standard.quanta || potential != standard.potential) s << mean_field_tag(*this);
    if (cm && !standard.cm) s << "_cm";
    return s.str() + grid.tag();
}

Correlations parse_correlations(const std::string& s) {
    if (s == "all") return Correlations(true, true, true);
    if (s == "none")
        return Correlations(false, false, false);
    Correlations c(false, false, false);
    std::stringstream ss(s); std::string item;
    while (std::getline(ss, item, ',')) {
        if (item == "central") c.central = true;
        else if (item == "tensor") c.tensor = true;
        else if (item == "spinisospin") c.spinisospin = true;
        else
            throw std::invalid_argument("'" + item + "' is not one of central|tensor|spinisospin (or 'all', 'none')");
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

MeanField parse_mean_field(const std::string& s) {
    if (s == "ho") return MeanField::Oscillator;
    if (s == "ws") return MeanField::WoodsSaxon;
    if (s == "wsfit") return MeanField::WoodsSaxonFit;
    throw std::invalid_argument("'" + s + "' is not one of ho (harmonic oscillator) , ws (Woods-Saxon) or wsfit (Woods-Saxon, fitted with correlations)");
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
