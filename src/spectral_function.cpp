#include "spectral_function.h"

#include "lca_error.h"
#include "one_body_density.h"
#include "paths.h"
#include "projected_links.h"
#include "shell.h"
#include "two_hole_density.h"

#include <algorithm>
#include <cmath>
#include <map>

namespace lca {

namespace {

const double HB2M = 20.7498; ///< hbar^2/2m [MeV fm^2], the value used throughout the code

/// Adds the folding of two distributions in bins of the same width to a third one
void fold(const std::vector<double>& a, const std::vector<double>& b, std::vector<double>& sum) {
    for (size_t i = 0; i < a.size() && i < sum.size(); i++) {
        if (a[i] == 0.)
            continue;
        const size_t end = std::min(b.size(), sum.size() - i);
        double* out = &sum[i];
#pragma omp simd
        for (size_t j = 0; j < end; j++)
            out[j] += a[i] * b[j];
    }
}

/// Weights of the values at equal steps for a polynomial through 6 points; the function is even in q @param first index of the first point, may be negative
std::array<double, 6> interpolation(size_t size, double step, double q, int& first) {
    const double x = q / step;
    first = std::min(int(size) - 6, int(std::floor(x)) - 2);
    std::array<double, 6> w;
    for (int i = 0; i < 6; i++) {
        w[i] = 1.;
        for (int j = 0; j < 6; j++)
            if (j != i)
                w[i] *= (x - first - j) / (i - j);
    }
    return w;
}

} // namespace

double SpectralFunction::Species::one_hole(size_t ip, size_t iE, size_t energies) const {
    double sum = 0.;
    for (const std::vector<double>& shell : one)
        sum += shell[ip * energies + iE];
    return sum;
}

SpectralFunction::SpectralFunction(int A, int Z, const options::Settings& s, const IsoMatrixElement& norms, const HoleEnergies& energies, const std::vector<double>& p, double step, int bins)
    : momenta(p), width(step) {
    if (s.mean_field != options::MeanField::Oscillator)
        throw Error("the spectral function is only there for the oscillator mean field");
    if (A < 3)
        throw Error("the spectral function needs at least three nucleons");
    if (p.empty() || !(step > 0.) || bins < 1)
        throw Error("SpectralFunction: no momenta or energies");
    for (int i = 0; i < bins; i++)
        centres.push_back((i + 0.5) * step);

    // everything is done in fine bins, a whole number of them per bin of the result
    const int fine = std::max(1, int(std::ceil(step / 0.2 - 1e-9)));
    const double d = step / fine;
    const size_t size = size_t(bins) * fine;
    const int range = int(std::ceil(EXCITATION / d));
    std::array<std::vector<std::vector<double>>, 2> hole;
    for (int t = 0; t < 2; t++)
        for (size_t i = 0; i < energies.shells[t].size(); i++) {
            hole[t].push_back(energies.excitation(t, int(i), d, range));
            result[t].one.push_back(std::vector<double>(p.size() * bins, 0.));
        }
    for (Species& t : result) {
        for (std::vector<double>& two : t.two)
            two.assign(p.size() * bins, 0.);
        t.n.assign(p.size(), 0.);
    }

    const std::vector<ShellPair> pairs = shell_pairs(A, Z);
    const double nu = s.nu(A), recoil = HB2M * (A - 1.) / (A - 2.); // T = recoil q^2
    const double dq = 0.1;
    std::vector<double> q;
    for (int i = 0; i * dq < std::sqrt(size * d / recoil) + 6 * dq; i++)
        q.push_back(i * dq);
    const TwoHoleDensity density(pairs, paths::cache_dir(), s, nu, A, p, q);

    // the distribution of the recoil energy: integrals of q^2 n(q) dq over the fine bins with 3 Gauss points, as weights of the values n(q)
    std::vector<std::vector<std::pair<int, double>>> recoil_weights(size); // [bin] index of q, weight
    for (size_t i = 0; i < size; i++) {
        const double a = std::sqrt(i * d / recoil), b = std::sqrt((i + 1) * d / recoil), h = 0.5 * (b - a), m = 0.5 * (a + b);
        std::map<int, double> sum;
        for (int k = 0; k < 3; k++) {
            const double x = m + (k - 1) * std::sqrt(0.6) * h;
            int first;
            const std::array<double, 6> w = interpolation(q.size(), dq, x, first);
            for (int j = 0; j < 6; j++)
                sum[std::abs(first + j)] += h * (k == 1 ? 8. : 5.) / 9. * x * x * w[j];
        }
        recoil_weights[i].assign(sum.begin(), sum.end());
    }

    // adds a distribution in fine bins that starts at the energy `start` to one momentum of the result
    const auto deposit = [&](const std::vector<double>& f, double start, double factor, double* out) {
        const double position = start / d;
        const size_t shift = size_t(position);
        const double part = position - double(shift);
        for (size_t i = 0; i < f.size() && i + shift < size; i++) {
            out[(i + shift) / fine] += factor * (1. - part) * f[i];
            if (i + shift + 1 < size)
                out[(i + shift + 1) / fine] += factor * part * f[i];
        }
    };
#pragma omp parallel
    {
        const std::vector<TwoHolePart>& parts = density.parts();
#pragma omp for schedule(dynamic, 1)
        for (size_t ip = 0; ip < p.size(); ip++)
            for (int channel = 0; channel < 4; channel++) {
                const int t = channel & 1; // species of the measured nucleon
                const double norm = norms.getValue(channel);
                const int t1 = channel == 0 ? 0 : 1, t2 = channel == 1 ? 1 : 0; // species of the two holes
                // the folding with the second hole for every pair of shells, that with the first one for their sum
                std::map<int, std::vector<double>> sums; // [first hole]
                std::vector<double> kinetic(size);
                for (const TwoHolePart& part : parts) {
                    if (part.channel != channel)
                        continue;
                    for (const OneHole& one : part.one)
                        deposit(hole[t][one.hole], energies.separation[t], (one.mf[ip] / (A - 1) + one.linear[ip] + one.bound[ip]) / norm / step, &result[t].one[one.hole][ip * bins]);
                    const double* n = &part.n[ip * q.size()];
                    for (size_t i = 0; i < size; i++) {
                        kinetic[i] = 0.;
                        for (const auto& w : recoil_weights[i])
                            kinetic[i] += w.second * n[w.first];
                    }
                    std::vector<double>& sum = sums[part.hole1];
                    sum.resize(size, 0.);
                    fold(hole[t2][part.hole2], kinetic, sum);
                }
                std::vector<double> both(size, 0.), smooth(size, 0.);
                for (const auto& sum : sums)
                    fold(hole[t1][sum.first], sum.second, both);
                // the sum of three energies that are uniform in their bins lies in three bins
                for (size_t i = 0; i < size; i++)
                    for (size_t k = 0; k < 3 && i + k < size; k++)
                        smooth[i + k] += both[i] * (k == 1 ? 4. : 1.) / 6.;
                if (!sums.empty())
                    deposit(smooth, energies.threshold[channel < 2 ? channel : 2], 1. / norm / step, &result[t].two[channel < 2 ? 0 : 1][ip * bins]);
            }
    }
    if (s.cm) {
        const OneBodyDensity complete(ProjectedLinks(pairs, paths::cache_dir()), s, nu, p, StateSelection(), 1., Space::Momentum, A);
        for (size_t ip = 0; ip < p.size(); ip++)
            for (int channel = 0; channel < 4; channel++) {
                double sum = complete.mean_field(ip).getValue(channel) / (A - 1);
                for (const IsoMatrixElement& term : complete.terms(ip))
                    sum += term.getValue(channel);
                result[channel & 1].n[ip] += sum / norms.getValue(channel);
            }
        return;
    }
    const ShellPairDensity complete(pairs, paths::cache_dir(), s, nu, p, 2.);
    for (const ShellPart& part : complete.parts())
        for (size_t ip = 0; ip < p.size(); ip++)
            result[part.channel & 1].n[ip] += (part.n[ip].mf / (A - 1) + part.n[ip].corr()) / norms.getValue(part.channel);
}

double SpectralFunction::integral(int t, size_t ip) const {
    double sum = 0.;
    for (size_t i = 0; i < centres.size(); i++)
        sum += result[t].one_hole(ip, i, centres.size()) + result[t].two_holes(ip, i, centres.size());
    return sum * width;
}

} // namespace lca
