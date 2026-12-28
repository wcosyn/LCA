#include "spectral_parts.h"

#include "driver_steps.h"
#include "lca_error.h"
#include "log.h"
#include "mean_field.h"
#include "oscillator_reference.h"
#include "paths.h"
#include "projected_links.h"
#include "shell.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <tuple>

namespace lca {

namespace {

typedef std::vector<double> Values;

/// The parts of one channel of one calculation
struct Channel {
    std::map<int, Values> mf;                                  ///< [hole][ip] mean field, divided by A-1
    std::map<int, Values> one;                                 ///< [hole][ip] correlated part with one hole
    std::map<std::pair<int, int>, const TwoHolePart*> two;     ///< by pair of shells
    Values two_sum;                                            ///< [ip*number of q+iq] sum over the pairs of shells
    Values total;                                              ///< [ip] everything
};

/// Integral over q^2 dq with the values at multiples of 0.2 fm^-1; the functions are even and vanish at the end, so the trapezoid rule is accurate
double integral(const double* n, const Values& weight) {
    double sum = 0.;
    for (size_t i = 0; i < weight.size(); i++)
        sum += weight[i] * n[i];
    return sum;
}

/// Sorts the parts of a calculation @param factor multiplies all of them
Channel collect(const std::vector<TwoHolePart>& parts, int channel, int A, size_t np, const Values& weight) {
    Channel result;
    const size_t nq = weight.size();
    result.two_sum.assign(np * nq, 0.);
    result.total.assign(np, 0.);
    for (const TwoHolePart& part : parts) {
        if (part.channel != channel)
            continue;
        for (const OneHole& one : part.one) {
            Values &mf = result.mf[one.hole], &corr = result.one[one.hole];
            mf.resize(np, 0.);
            corr.resize(np, 0.);
            for (size_t ip = 0; ip < np; ip++) {
                mf[ip] += one.mf[ip] / (A - 1);
                corr[ip] += one.linear[ip] + one.bound[ip];
                result.total[ip] += one.mf[ip] / (A - 1) + one.linear[ip] + one.bound[ip];
            }
        }
        result.two[{part.hole1, part.hole2}] = &part;
        for (size_t i = 0; i < np * nq; i++)
            result.two_sum[i] += part.n[i];
    }
    for (size_t ip = 0; ip < np; ip++)
        result.total[ip] += integral(&result.two_sum[ip * nq], weight);
    return result;
}

} // namespace

std::vector<TwoHolePart> spectral_parts_at_rest(const NucleusIso& nucleus, const options::Settings& s, const IsoMatrixElement& norms, const std::vector<double>& p, const std::vector<double>& q,
                                                const ObDistribution& complete) {
    const int A = nucleus.getA(), Z = nucleus.getZ();
    if (A < 3)
        throw Error("spectral_parts_at_rest: at least three nucleons are needed");
    const std::vector<ShellPair> pairs = shell_pairs(A, Z);
    const std::string path = paths::cache_dir();
    const OscillatorReference reference(nucleus, s);
    const double nu = reference.settings.nu(A), t = 1. - 1. / A;
    options::Settings moving = s;
    moving.cm = false;

    // the sums over the second nucleon need larger momenta than the energies of the result
    Values all = q;
    const double end = *std::max_element(p.begin(), p.end()) + 5.;
    for (int i = int(q.size() + 1) / 2; 0.2 * i < end; i++)
        all.push_back(0.2 * i);
    const size_t np = p.size(), nq = all.size();
    Values weight(nq, 0.);
    for (size_t i = 0; i < nq; i++)
        if (i >= q.size() || i % 2 == 0)
            weight[i] = 0.2 * all[i] * all[i];

    const TwoHoleDensity own(pairs, path, moving, s.nu(A), A, p, all, TwoHoleDensity::TWO_HOLES, 48, nucleus.mean_field());
    const TwoHoleDensity with(pairs, path, reference.with(false), nu, A, p, all), without(pairs, path, reference.with(true), nu, A, p, all);
    const IsoMatrixElement reference_norms = driver::compute_norms(*reference.nucleus, reference.settings).total;
    // numbers of nucleons in the shells of the oscillator at rest: from the values at one momentum, not at a node of the function
    options::Settings plain = reference.with(true);
    plain.corr = options::Correlations(false, false, false);
    const Values some = {0.4 * std::sqrt(nu), 0.9 * std::sqrt(nu), 1.4 * std::sqrt(nu), 1.9 * std::sqrt(nu)};
    const TwoHoleDensity numbers(pairs, path, plain, nu, A, some, {0.});

    std::vector<TwoHolePart> result;
    double deviation = 0.;
    for (int channel = 0; channel < 4; channel++) {
        const Channel x = collect(own.parts(), channel, A, np, weight), h = collect(with.parts(), channel, A, np, weight), rest = collect(without.parts(), channel, A, np, weight);
        if (x.mf.empty())
            continue;
        const Channel number = collect(numbers.parts(), channel, A, some.size(), {0.});
        const double norm = norms.getValue(channel), scale = norm / reference_norms.getValue(channel); // every calculation divided by its own norm
        const Species species = Species(channel & 1);

        std::map<int, OneHole> one;
        Values sum_mf(np, 0.), sum(np, 0.);
        for (const auto& hole : x.mf) {
            const int i = hole.first, l = Shell::shells[i].getL();
            const MeanField::Expansion function = MeanField().expansion(species, i);
            double c = 0., largest = 0.;
            for (size_t k = 0; k < some.size(); k++) {
                const double R = std::pow(momentum_function(function, l, nu * t, some[k]), 2);
                if (R > largest) {
                    largest = R;
                    c = number.mf.at(i)[k] / R;
                }
            }
            OneHole part = {i, -1, Values(np), Values(np), Values(np, 0.)};
            for (size_t ip = 0; ip < np; ip++) {
                part.mf[ip] = c * std::pow(t, -1.5) * std::pow(momentum_function(nucleus.mean_field().expansion(species, i), l, nucleus.mean_field().nu(), p[ip] / std::sqrt(t)), 2);
                const double ratio = OscillatorReference::ratio(rest.total[ip], h.total[ip]);
                part.linear[ip] = OscillatorReference::correct(x.one.at(i)[ip], scale * rest.one.at(i)[ip], scale * h.one.at(i)[ip], ratio);
                sum_mf[ip] += part.mf[ip];
                sum[ip] += part.linear[ip];
            }
            one[i] = part;
        }
        for (size_t ip = 0; ip < np; ip++) {
            const double factor = sum_mf[ip] > 0. ? std::max(complete.values[channel][ObDistribution::MF][ip] * norm / sum_mf[ip], 0.) : 1.;
            for (auto& hole : one)
                hole.second.mf[ip] *= factor;
            sum[ip] += factor * sum_mf[ip];
        }

        const size_t first = result.size();
        for (const auto& pair : x.two) {
            TwoHolePart part = {channel, pair.first.first, pair.first.second, Values(np * q.size()), {}};
            const Values &a = pair.second->n, &b = h.two.at(pair.first)->n, &c = rest.two.at(pair.first)->n;
            Values row(nq);
            for (size_t ip = 0; ip < np; ip++) {
                for (size_t iq = 0; iq < nq; iq++) {
                    const size_t i = ip * nq + iq;
                    row[iq] = OscillatorReference::correct(a[i], scale * c[i], scale * b[i], OscillatorReference::ratio(rest.two_sum[i], h.two_sum[i]));
                }
                sum[ip] += integral(row.data(), weight);
                std::copy(row.begin(), row.begin() + q.size(), &part.n[ip * q.size()]);
            }
            result.push_back(std::move(part));
        }
        for (size_t ip = 0; ip < np; ip++) {
            const double factor = complete.values[channel][ObDistribution::TOTAL][ip] * norm / sum[ip];
            deviation = std::max(deviation, std::fabs(factor - 1.));
            for (auto& hole : one) {
                hole.second.mf[ip] *= (A - 1.) * factor; // as in TwoHoleDensity
                hole.second.linear[ip] *= factor;
            }
            for (size_t i = first; i < result.size(); i++)
                for (size_t iq = 0; iq < q.size(); iq++)
                    result[i].n[ip * q.size() + iq] *= factor;
        }
        for (const auto& hole : one)
            result[first].one.push_back(hole.second);
    }
    logger::debug() << "[spectral] sum of the parts without the motion of the centre of mass: largest deviation from the momentum distribution " << deviation << std::endl;
    return result;
}

} // namespace lca
