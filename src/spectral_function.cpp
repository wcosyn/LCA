#include "spectral_function.h"

#include "lca_error.h"
#include "one_body_density.h"
#include "paths.h"
#include "projected_links.h"
#include "shell.h"
#include "two_hole_density.h"

#include <algorithm>
#include <cmath>

namespace lca {

namespace {

const double HB2M = 20.7498; ///< hbar^2/2m [MeV fm^2], the value used throughout the code

/// Folding of two distributions in bins of the same width
std::vector<double> fold(const std::vector<double>& a, const std::vector<double>& b, size_t size) {
    std::vector<double> c(size, 0.);
    for (size_t i = 0; i < a.size() && i < size; i++) {
        if (a[i] == 0.)
            continue;
        const size_t end = std::min(b.size(), size - i);
        for (size_t j = 0; j < end; j++)
            c[i + j] += a[i] * b[j];
    }
    return c;
}

/// Values at equal steps, interpolated with a polynomial through 6 points; the function is even in q
double interpolate(const double* values, size_t size, double step, double q) {
    const double x = q / step;
    const int first = std::min(int(size) - 6, int(std::floor(x)) - 2);
    double sum = 0.;
    for (int i = 0; i < 6; i++) {
        double w = 1.;
        for (int j = 0; j < 6; j++)
            if (j != i)
                w *= (x - first - j) / (i - j);
        sum += w * values[std::abs(first + i)];
    }
    return sum;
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
    if (s.cm)
        throw Error("the motion of the centre of mass cannot be removed from the spectral function");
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

    // the distribution of the recoil energy: integrals of q^2 n(q) dq over the fine bins with 3 Gauss points
    std::vector<std::array<std::pair<double, double>, 3>> points(size);
    for (size_t i = 0; i < size; i++) {
        const double a = std::sqrt(i * d / recoil), b = std::sqrt((i + 1) * d / recoil), h = 0.5 * (b - a), m = 0.5 * (a + b);
        for (int k = 0; k < 3; k++) {
            const double x = m + (k - 1) * std::sqrt(0.6) * h;
            points[i][k] = {x, h * (k == 1 ? 8. : 5.) / 9. * x * x};
        }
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
            for (const TwoHolePart& part : parts) {
                const int t = part.channel & 1; // species of the measured nucleon
                const double norm = norms.getValue(part.channel);
                for (const OneHole& one : part.one)
                    deposit(hole[t][one.hole], energies.separation[t], (one.mf[ip] / (A - 1) + one.linear[ip] + one.bound[ip]) / norm / step, &result[t].one[one.hole][ip * bins]);
                const int t1 = part.channel == 0 ? 0 : 1, t2 = part.channel == 1 ? 1 : 0; // species of the two holes
                std::vector<double> kinetic(size, 0.);
                for (size_t i = 0; i < size; i++)
                    for (const auto& x : points[i])
                        kinetic[i] += x.second * interpolate(&part.n[ip * q.size()], q.size(), dq, x.first);
                const std::vector<double> both = fold(hole[t1][part.hole1], hole[t2][part.hole2], 2 * range);
                const std::vector<double> sum = fold(both, kinetic, size);
                // the sum of three energies that are uniform in their bins lies in three bins
                std::vector<double> smooth(size, 0.);
                for (size_t i = 0; i < size; i++)
                    for (size_t k = 0; k < 3 && i + k < size; k++)
                        smooth[i + k] += sum[i] * (k == 1 ? 4. : 1.) / 6.;
                deposit(smooth, energies.threshold[part.channel < 2 ? part.channel : 2], 1. / norm / step, &result[t].two[part.channel < 2 ? 0 : 1][ip * bins]);
            }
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
