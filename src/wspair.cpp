#include "wspair.h"
#include "lca_error.h"
#include "log.h"

#include <fstream>
#include <memory>
#include <sstream>
#include <utility>
#include <vector>

WSPair::WSPair(char* recmoshPath, char* wsexpPath, char* output, int A, int n1, int l1, int j1, int mj1, int t1, int n2, int l2, int j2, int mj2, int t2)
    : n1(n1), l1(l1), j1(j1), mj1(mj1), t1(t1), n2(n2), l2(l2), j2(j2), mj2(mj2), t2(t2), A(A), recmoshPath(recmoshPath), output(output), sum(0.), norm(1.) {
    vector1 = readExpansion(wsexpPath, n1, l1, j1, t1);
    // protons and neutrons in the same shell have different wave functions
    const bool same = n1 == n2 && l1 == l2 && j1 == j2 && t1 == t2;
    vector2 = same ? vector1 : readExpansion(wsexpPath, n2, l2, j2, t2);
    expansion();
    lca::logger::debug() << "WSPair " << n1 << l1 << j1 << mj1 << t1 << " " << n2 << l2 << j2 << mj2 << t2 << " made, norm " << sum << std::endl;
}

std::vector<double> WSPair::readExpansion(const char* wsexpPath, int n, int l, int two_j, int two_t) const {
    std::ostringstream state;
    state << A << n << l << two_j << two_t << ".dat";
    std::string name = std::string(wsexpPath) + "/wsexp" + state.str();
    std::ifstream file(name);
    if (!file) {
        // not yet expanded: do it now, WSexpansion writes the file to the output directory
        name = std::string(output) + "/wsexp" + state.str();
        lca::logger::debug() << "make " << name << std::endl;
        WSWF wf((std::string(wsexpPath) + "/WF" + state.str()).c_str());
        WSexpansion(&wf, A, 45., 25., output); // default values of a and b
        file.clear();
        file.open(name);
    }
    std::vector<double> coefficients;
    size_t index;
    double value;
    while (file >> index >> value) {
        if (index != coefficients.size()) throw lca::Error("WSPair: rows of " + name + " are not in order");
        coefficients.push_back(value);
    }
    if (coefficients.empty()) throw lca::Error("WSPair: no expansion coefficients in " + name);
    return coefficients;
}

void WSPair::expansion() {
    std::map<std::string, std::pair<int, double>> amplitudes; // relative and c.m. state (key) -> l, amplitude
    for (size_t i = 0; i < vector1.size(); i++) {
        for (size_t j = 0; j < vector2.size(); j++) {
            RecMosh& mosh = RecMosh::createRecMosh(i, l1, j, l2, recmoshPath);
            vectorpair.push_back(std::make_unique<Pair>(mosh, i, l1, j1, mj1, t1, j, l2, j2, mj2, t2));
            Pair& pair = *vectorpair.back();
            for (int c = 0; c < pair.get_number_of_coeff(); c++) {
                const Newcoef& coefficient = pair.getCoeff(c);
                std::pair<int, double>& amplitude = amplitudes[coefficient.getkey()];
                amplitude.first = coefficient.getl();
                amplitude.second += vector1[i] * vector2[j] * coefficient.getCoef();
            }
            mosh.remove();
        }
    }
    for (const auto& item : amplitudes) {
        const double p = item.second.second * item.second.second;
        probability[item.second.first] += p;
        sum += p;
    }
}

double WSPair::getRelPair(int l) {
    if (l < 0) return norm * sum;
    const auto found = probability.find(l);
    return found == probability.end() ? 0. : norm * found->second;
}

void WSPair::getHoPair(u_int i, Pair** pair, double* factor) {
    if (i >= vectorpair.size()) {
        throw lca::Error("WSPair::getHoPair " + std::to_string(i) + " index out of range");
    }
    *pair = vectorpair[i].get();
    *factor = vector1[i / vector2.size()] * vector2[i % vector2.size()];
}
