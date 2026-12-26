#include "hole_energies.h"

#include "lca_error.h"
#include "shell.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

namespace lca {

namespace {

/// Separation energies [MeV]: B(A,Z) minus B of the nucleus without p, n, pp, nn, pn. AME2020: Wang et al., Chinese Physics C 45, 030003 (2021)
struct Measured {
    int A, Z;
    double p, n, pp, nn, np;
};
const Measured measured[] = {
    {4, 2, 19.814, 20.578, 28.296, 28.296, 26.071}, // He4
    {6, 3, 4.433, 5.663, 25.112, 27.379, 3.698}, // Li6
    {7, 3, 9.974, 7.251, 32.563, 12.914, 11.684}, // Li7
    {8, 4, 17.254, 18.899, 27.228, 29.576, 24.505}, // Be8
    {9, 4, 16.886, 1.665, 29.303, 20.563, 18.919}, // Be9
    {10, 4, 19.636, 6.812, 33.580, 8.477, 23.699}, // Be10
    {10, 5, 6.587, 8.437, 23.473, 27.014, 8.251}, // B10
    {11, 4, 20.164, 0.502, 35.337, 7.314, 20.138}, // Be11
    {11, 5, 11.229, 11.454, 30.865, 19.891, 18.041}, // B11
    {12, 6, 15.957, 18.721, 27.185, 31.841, 27.411}, // C12
    {14, 7, 7.551, 10.553, 25.084, 30.617, 12.497}, // N14
    {16, 8, 12.127, 15.664, 22.335, 28.887, 22.961}, // O16
    {18, 8, 15.942, 8.045, 29.055, 12.188, 21.827}, // O18
    {20, 10, 12.843, 16.865, 20.837, 28.502, 23.275}, // Ne20
    {27, 13, 8.271, 13.058, 22.417, 24.424, 19.364}, // Al27
    {40, 18, 12.529, 9.869, 22.757, 16.468, 20.602}, // Ar40
    {40, 20, 8.328, 15.635, 14.710, 28.931, 21.406}, // Ca40
    {48, 20, 15.802, 9.952, 29.032, 17.228, 24.171}, // Ca48
    {48, 22, 11.445, 11.627, 19.931, 20.507, 22.092}, // Ti48
    {52, 24, 10.505, 12.040, 18.566, 21.301, 21.557}, // Cr52
    {54, 26, 8.853, 13.378, 15.413, 24.065, 20.904}, // Fe54
    {56, 26, 10.184, 11.197, 18.250, 20.495, 20.409}, // Fe56
    {56, 28, 7.167, 16.643, 12.231, 30.772, 21.258}, // Ni56
    {58, 28, 8.172, 12.216, 14.200, 22.464, 19.549}, // Ni58
    {63, 29, 6.122, 10.864, 17.260, 19.738, 16.718}, // Cu63
    {84, 36, 10.715, 10.520, 19.423, 17.990, 20.301}, // Kr84
    {86, 36, 11.979, 9.857, 21.896, 16.969, 20.843}, // Kr86
    {108, 47, 6.523, 7.271, 15.822, 16.807, 13.060}, // Ag108
    {118, 50, 9.999, 9.326, 17.518, 16.269, 18.763}, // Sn118
    {120, 50, 10.688, 9.104, 18.974, 15.588, 19.230}, // Sn120
    {124, 54, 7.014, 10.490, 11.932, 18.455, 16.948}, // Xe124
    {132, 54, 9.125, 8.937, 16.504, 15.541, 17.703}, // Xe132
    {142, 60, 7.224, 9.830, 12.454, 17.835, 16.624}, // Nd142
    {184, 74, 7.701, 7.411, 14.234, 13.602, 14.635}, // W184
    {196, 78, 8.241, 7.922, 14.787, 14.027, 15.473}, // Pt196
    {197, 79, 5.784, 8.072, 14.025, 14.715, 13.706}, // Au197
    {200, 80, 7.698, 8.029, 14.177, 14.692, 15.283}, // Hg200
    {202, 80, 8.234, 7.754, 15.324, 13.985, 15.466}, // Hg202
    {208, 82, 8.003, 7.368, 15.381, 14.106, 14.856}, // Pb208
};

int occupied(int nucleons) {
    if (nucleons == 0)
        return 0;
    int last, capacity;
    Shell::get_shell_max(nucleons, last, capacity);
    return last + 1;
}

double number(const std::string& text, const std::string& line) {
    size_t end = 0;
    double value = 0.;
    try {
        value = std::stod(text, &end);
    } catch (const std::exception&) {
        end = 0;
    }
    if (end == 0 || end != text.size() || !std::isfinite(value))
        throw Error("energies: not a number in the line '" + line + "'");
    return value;
}

} // namespace

double spreading_width(double x) {
    const double x4 = x * x * x * x, c4 = 13.27 * 13.27 * 13.27 * 13.27;
    return 9. * x4 / (x4 + c4);
}

double tail_factor(double x) {
    const double start = 60., end = 100.;
    if (x <= start)
        return 1.;
    if (x >= end)
        return 0.;
    const double c = std::cos(0.5 * M_PI * (x - start) / (end - start));
    return c * c;
}

HoleEnergies HoleEnergies::standard(int A, int Z, double nu, const std::string& file, const WoodsSaxon& w) {
    std::ostringstream text;
    if (!file.empty()) {
        std::ifstream in(file);
        std::string line;
        if (!in)
            throw Error("energies: cannot read the file " + file);
        while (std::getline(in, line))
            text << line << "\n";
    }
    return from_text(A, Z, nu, text.str(), file, w);
}

HoleEnergies HoleEnergies::from_text(int A, int Z, double nu, const std::string& text, const std::string& origin, const WoodsSaxon& w) {
    if (A < 3 || Z < 0 || Z > A)
        throw Error("HoleEnergies: needs at least three nucleons");
    const double none = std::numeric_limits<double>::quiet_NaN();
    HoleEnergies result{{{none, none}}, {{none, none, none}}, {}};
    for (const Measured& m : measured)
        if (m.A == A && m.Z == Z)
            result = {{{m.p, m.n}}, {{m.pp, m.nn, m.np}}, {}};

    struct Change {
        int species, shell;
        std::vector<std::string> settings;
        std::string line;
    };
    std::vector<Change> changes;
    const int occupied_shells[2] = {occupied(Z), occupied(A - Z)};
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream words(line.substr(0, line.find('#')));
        std::vector<std::string> word;
        for (std::string one; words >> one;)
            word.push_back(one);
        if (word.empty())
            continue;
        const auto wrong = [&]() { return Error("energies: cannot read the line '" + line + "' of " + origin); };
        if (word.size() < 3)
            throw wrong();
        const std::string species = word[1];
        if (word[0] == "separation" || word[0] == "threshold") {
            if (word.size() != 3)
                throw wrong();
            const double value = number(word[2], line);
            if (word[0] == "separation" && (species == "p" || species == "n"))
                result.separation[species == "n"] = value;
            else if (word[0] == "threshold" && (species == "pp" || species == "nn" || species == "np"))
                result.threshold[species == "pp" ? 0 : species == "nn" ? 1 : 2] = value;
            else
                throw wrong();
            continue;
        }
        if (species != "p" && species != "n")
            throw wrong();
        Change change{species == "n", -1, {word.begin() + 2, word.end()}, line};
        for (int i = 0; i < occupied_shells[change.species]; i++)
            if (Shell::shells[i].name() == word[0])
                change.shell = i;
        if (change.shell < 0)
            throw Error("energies: no occupied shell " + word[0] + " in the line '" + line + "' of " + origin);
        changes.push_back(change);
    }
    const int N = A - Z;
    for (int t = 0; t < 2; t++)
        if (occupied_shells[t] > 0 && !std::isfinite(result.separation[t]))
            throw Error("no measured separation energy of A = " + std::to_string(A) + ", Z = " + std::to_string(Z) + " in the table: give 'separation p|n' and 'threshold pp|nn|np' in the file of the energies");
    const bool pairs[3] = {Z > 1, N > 1, Z > 0 && N > 0};
    for (int c = 0; c < 3; c++)
        if (pairs[c] && !std::isfinite(result.threshold[c]))
            throw Error("no measured two-nucleon separation energy of A = " + std::to_string(A) + ", Z = " + std::to_string(Z) + " in the table: give 'threshold pp|nn|np' in the file of the energies");

    const MeanField field = MeanField::woods_saxon(A, Z, nu, 40, w);
    for (int t = 0; t < 2; t++) {
        double highest = -std::numeric_limits<double>::infinity();
        for (int i = 0; i < occupied_shells[t]; i++)
            highest = std::max(highest, field.energy(Species(t), i));
        for (int i = 0; i < occupied_shells[t]; i++) {
            HoleEnergy e;
            e.mean = result.separation[t] + highest - field.energy(Species(t), i);
            result.shells[t].push_back(e);
        }
    }
    for (const Change& change : changes) {
        HoleEnergy& e = result.shells[change.species][change.shell];
        bool width = false, shape = false;
        for (const std::string& setting : change.settings) {
            const size_t equal = setting.find('=');
            const std::string key = setting.substr(0, equal), value = equal == std::string::npos ? "" : setting.substr(equal + 1);
            if (key == "mean") {
                e.mean = number(value, change.line);
            } else if (key == "width") {
                e.width = number(value, change.line);
                width = true;
            } else if (key == "shape" && (value == "auto" || value == "bw" || value == "gauss")) {
                e.shape = value == "auto" ? HoleEnergy::AUTO : value == "bw" ? HoleEnergy::BREIT_WIGNER : HoleEnergy::GAUSS;
                shape = true;
            } else {
                throw Error("energies: cannot read '" + setting + "' in the line '" + change.line + "'");
            }
        }
        if (width && !shape)
            e.shape = HoleEnergy::GAUSS;
        if (width && e.shape == HoleEnergy::AUTO)
            throw Error("energies: shape=auto has no width, in the line '" + change.line + "'");
        if (e.width < 0. || (!width && e.shape != HoleEnergy::AUTO))
            throw Error("energies: the shape needs a width >= 0 in the line '" + change.line + "'");
        if (e.mean < result.separation[change.species] - 1e-9)
            throw Error("energies: the mean is below the separation energy in the line '" + change.line + "'");
    }
    return result;
}

std::vector<double> HoleEnergies::excitation(int species, int shell, double step, int bins) const {
    const HoleEnergy& e = shells[species].at(shell);
    const double x0 = std::max(0., e.mean - separation[species]);
    std::vector<double> f(bins, 0.);
    const bool line = e.shape == HoleEnergy::AUTO ? spreading_width(x0) < 1e-3 * step : e.width < 1e-3 * step;
    if (line) { // between the centres of two bins so that the mean is right
        const double position = std::max(0., x0 / step - 0.5);
        const int i = int(position);
        if (i + 1 >= bins)
            throw Error("HoleEnergies: the energy of the shell " + Shell::shells[shell].name() + " is outside of the range of excitation energies");
        f[i] = 1. - (position - i);
        f[i + 1] = position - i;
        if (e.shape != HoleEnergy::AUTO)
            return f;
    }
    const auto cumulative = [&](double x, double half) {
        if (e.shape == HoleEnergy::GAUSS)
            return 0.5 * std::erf((x - x0) / half * std::sqrt(std::log(2.)));
        return std::atan((x - x0) / half) / M_PI;
    };
    double sum = 0.;
    const int parts = e.shape == HoleEnergy::GAUSS ? 1 : 20; // the width and the factor of the tail change with x
    for (int i = 0; i < bins; i++) {
        for (int k = 0; k < parts; k++) {
            const double a = (i + double(k) / parts) * step, b = (i + (k + 1.) / parts) * step;
            if (line && x0 >= a && x0 <= b) // the line itself is there already
                continue;
            const double half = e.shape == HoleEnergy::AUTO ? spreading_width(0.5 * (a + b)) : 0.5 * e.width;
            f[i] += (cumulative(b, half) - cumulative(a, half)) * (e.shape == HoleEnergy::GAUSS ? 1. : tail_factor(0.5 * (a + b)));
        }
        sum += f[i];
    }
    if (!(sum > 0.))
        throw Error("HoleEnergies: the energy of the shell " + Shell::shells[shell].name() + " is outside of the range of excitation energies");
    for (double& x : f)
        x /= sum;
    return f;
}

std::string HoleEnergies::table(const std::string& first) const {
    std::ostringstream out;
    out << std::fixed << std::setprecision(3);
    const char* const species[2] = {"p", "n"};
    const char* const type[3] = {"pp", "nn", "np"};
    for (int t = 0; t < 2; t++)
        if (std::isfinite(separation[t]))
            out << first << "separation " << species[t] << " " << separation[t] << "\n";
    for (int c = 0; c < 3; c++)
        if (std::isfinite(threshold[c]))
            out << first << "threshold " << type[c] << " " << threshold[c] << "\n";
    for (int t = 0; t < 2; t++)
        for (size_t i = 0; i < shells[t].size(); i++) {
            const HoleEnergy& e = shells[t][i];
            out << first << Shell::shells[i].name() << " " << species[t] << " mean=" << e.mean;
            if (e.shape == HoleEnergy::AUTO)
                out << " shape=auto\n";
            else
                out << " width=" << e.width << " shape=" << (e.shape == HoleEnergy::GAUSS ? "gauss" : "bw") << "\n";
        }
    return out.str();
}

} // namespace lca
