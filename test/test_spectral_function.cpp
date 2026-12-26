// Test: lca::HoleEnergies and lca::SpectralFunction
// (1) energies: measured thresholds, the shift of the Woods-Saxon eigenvalues, the file with changes and its errors, the distributions of the excitation energy against direct integrals;
// (2) the integral over E is the momentum distribution, for every momentum of protons and neutrons, also without the motion of the centre of mass (obmd with cm) and with Woods-Saxon functions;
// (3) the mean energy of the two-hole part: threshold, mean energies of the two holes and recoil, the latter from the integral of q^2 with TwoHoleDensity;
// (4) with lines for the holes the two-hole part is n(p, q) q/(2 c) at c q^2 = E - threshold (4He), and Gaussians give the one-hole part as error functions.
#include "check.h"
#include "density_iso_ob3.h"
#include "driver.h"
#include "driver_steps.h"
#include "hole_energies.h"
#include "lca_error.h"
#include "nucleus_iso.h"
#include "pair_waves.h"
#include "paths.h"
#include "shell.h"
#include "spectral_function.h"
#include "two_hole_density.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <vector>

namespace {

const double RECOIL = 20.7498; // hbar^2/2m
const char* const FILE_NAME = "test_spectral_energies.txt";

lca::HoleEnergies changed(int A, int Z, double nu, const std::string& text) {
    std::ofstream(FILE_NAME) << text;
    return lca::HoleEnergies::standard(A, Z, nu, FILE_NAME);
}

bool throws(const std::function<void()>& f) {
    try {
        f();
    } catch (const lca::Error&) {
        return true;
    }
    return false;
}

double mean(const std::vector<double>& f, double step) {
    double sum = 0.;
    for (size_t i = 0; i < f.size(); i++) sum += f[i] * (i + 0.5) * step;
    return sum;
}

void energies() {
    const lca::HoleEnergies c = lca::HoleEnergies::standard(12, 6, 0.4);
    CHECK_NEAR(c.threshold[2], 27.4, 0.05); // values of arXiv:2612.14266
    CHECK_NEAR(lca::HoleEnergies::standard(16, 8, 0.4).threshold[2], 23.0, 0.05);
    CHECK_NEAR(lca::HoleEnergies::standard(40, 18, 0.3).threshold[2], 20.6, 0.05);
    CHECK_NEAR(c.separation[0], 15.957, 1e-9);
    CHECK_NEAR(c.shells[0][1].mean, 15.957, 1e-9);
    const lca::MeanField field = lca::MeanField::woods_saxon(12, 6, 0.4, 40);
    CHECK_NEAR(c.shells[1][0].mean - c.shells[1][1].mean, field.energy(lca::Species::Neutron, 1) - field.energy(lca::Species::Neutron, 0), 1e-9);
    // the least bound shell of the 208Pb protons is 2s1/2, not the last one in the list, 0h11/2
    const lca::HoleEnergies ca = lca::HoleEnergies::standard(40, 20, 0.3), lead = lca::HoleEnergies::standard(208, 82, 0.2);
    double lowest = 1e9;
    for (const lca::HoleEnergy& e : lead.shells[0]) lowest = std::min(lowest, e.mean);
    CHECK_NEAR(lowest, lead.separation[0], 1e-9);
    CHECK(lead.shells[0].back().mean > lowest + 0.5);

    const lca::HoleEnergies mine = changed(12, 6, 0.4, "# comment\nseparation n 20\n\n0s1/2 p mean=38 width=8 # Gaussian\n0s1/2 n mean=40 width=6 shape=bw\n");
    CHECK_NEAR(mine.shells[1][1].mean, 20., 1e-9);
    CHECK_NEAR(mine.shells[0][0].mean, 38., 1e-9);
    CHECK(mine.shells[0][0].shape == lca::HoleEnergy::GAUSS && mine.shells[1][0].shape == lca::HoleEnergy::BREIT_WIGNER && mine.shells[0][1].shape == lca::HoleEnergy::AUTO);
    const lca::HoleEnergies again = changed(12, 6, 0.4, mine.table()); // the table in the header of the output can be used as the file
    CHECK(again.table() == mine.table());
    for (const char* bad : {"0d5/2 p mean=30", "0s1/2 x mean=30", "0s1/2 p mean=thirty", "0s1/2 p mean=3", "0s1/2 p shape=gauss", "0s1/2 p width=3 shape=auto", "0s1/2 p depth=3", "separation p", "threshold p 3", "0s1/2 p width=-1"})
        CHECK(throws([&] { changed(12, 6, 0.4, bad); }));
    CHECK(throws([] { lca::HoleEnergies::standard(12, 6, 0.4, "no_such_file"); }));
    CHECK(throws([] { lca::HoleEnergies::standard(13, 6, 0.4); })); // not in the table
    CHECK_NEAR(changed(13, 6, 0.4, "separation p 17.5\nseparation n 4.9\nthreshold pp 32\nthreshold nn 24\nthreshold np 25\n").shells[1][2].mean, 4.9, 1e-9);

    // distributions in bins
    const double step = 0.5;
    const int bins = 200;
    const auto check = [&](const std::vector<double>& f, const std::function<double(double)>& g) {
        double all = 0., worst = 0.;
        std::vector<double> reference;
        for (int i = 0; i < bins; i++) {
            const lca::Nodes x = lca::gauss_legendre(24, i * step, (i + 1) * step);
            double sum = 0.;
            for (size_t k = 0; k < x.x.size(); k++) sum += x.w[k] * g(x.x[k]);
            reference.push_back(sum);
            all += sum;
        }
        for (int i = 0; i < bins; i++) worst = std::max(worst, std::fabs(f[i] - reference[i] / all));
        double norm = 0.;
        for (double x : f) norm += x;
        CHECK_NEAR(norm, 1., 1e-12);
        CHECK(worst < 1e-4);
    };
    const double x0 = c.shells[0][0].mean - c.separation[0];
    const auto end = [](double x) { return x < 60. ? 1. : 0.5 * (1. + std::cos(M_PI * (x - 60.) / 40.)); }; // the smooth end of the Breit-Wigner shapes
    check(c.excitation(0, 0, step, bins), [&](double x) { const double w = 9. * std::pow(x, 4) / (std::pow(x, 4) + std::pow(13.27, 4)); return end(x) * w / ((x - x0) * (x - x0) + w * w); });
    check(mine.excitation(1, 0, step, bins), [&](double x) { return end(x) * 3. / ((x - 20.) * (x - 20.) + 9.); });
    check(mine.excitation(0, 0, step, bins), [](double x) { return std::exp(-0.5 * std::pow((x - (38. - 15.957)) * 2.3548200450309493 / 8., 2)); });
    const lca::HoleEnergies line = changed(40, 20, 0.3, "1s1/2 p mean=9.5 width=0\n");
    CHECK_NEAR(mean(line.excitation(0, 4, 0.2, 500), 0.2), 9.5 - ca.separation[0], 1e-9);
    // a hole at the Fermi energy: a line and the background W/(pi (x^2+W^2)), also as the limit of a hole just above it
    const lca::Nodes x = lca::gauss_legendre(400, 0., 100.);
    double background = 0.;
    for (size_t k = 0; k < x.x.size(); k++) background += x.w[k] * end(x.x[k]) * lca::spreading_width(x.x[k]) / (M_PI * (x.x[k] * x.x[k] + std::pow(lca::spreading_width(x.x[k]), 2)));
    // no edge: the last bins go to zero as (100-x)^2, and no step is larger than those of the smooth function
    const std::vector<double> broad = c.excitation(0, 0, step, bins);
    CHECK(broad[bins - 1] < 1e-3 * broad[bins - 81]);
    CHECK(std::fabs(broad[120] - broad[119]) < 0.03 * broad[119]);
    const std::vector<double> last = c.excitation(0, 1, step, bins), near = changed(12, 6, 0.4, "0p3/2 p mean=17.0\n").excitation(0, 1, step, bins);
    std::printf("hole at the Fermi energy: background %.4f, line %.4f\n", background / (1. + background), last[0]);
    CHECK_NEAR(last[0], 1. / (1. + background), 1e-4);
    CHECK_NEAR(near[1] + near[2], last[0], 0.03);
}

void sums(const char* name, int A, int Z, const options::Settings& s, double tolerance = 1e-4) {
    driver::NucleusSpec spec;
    spec.A = A, spec.Z = Z, spec.name = name;
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus(spec, s);
    const IsoMatrixElement norms = driver::compute_norms(*nucleus, s).total;
    const lca::HoleEnergies energies = lca::HoleEnergies::standard(A, Z, s.nu(A));
    const std::vector<double> p = {0., 0.8, 1.7, 2.6};
    const lca::SpectralFunction f(*nucleus, s, norms, energies, p, 2., 1000);
    const lca::Nodes q = lca::gauss_legendre(56, 0., 9.);
    const lca::TwoHoleDensity two(lca::shell_pairs(A, Z), paths::cache_dir(), s, s.nu(A), A, p, q.x, lca::TwoHoleDensity::TWO_HOLES, 48, nucleus->mean_field());
    const double c = RECOIL * (A - 1.) / (A - 2.);
    const auto excitation = [&](int t, int shell) { return mean(energies.excitation(t, shell, 0.2, 500), 0.2); };
    const size_t nE = f.E().size();
    const lca::ObDistribution obmd = density_iso_ob3(nucleus.get(), norms, s).compute(p);
    for (int t = 0; t < 2; t++)
        for (size_t ip = 0; ip < p.size(); ip++) {
            CHECK_NEAR(f.integral(t, ip), f.species(t).n[ip], tolerance * f.species(t).n[ip]);
            CHECK_NEAR(f.species(t).n[ip], obmd.values[4 + t][lca::ObDistribution::TOTAL][ip], 1e-7 * f.species(t).n[ip]);
            double number[2] = {0., 0.}, energy[2] = {0., 0.}, reference[2] = {0., 0.};
            for (int which = 0; which < 2; which++)
                for (size_t i = 0; i < nE; i++) {
                    number[which] += f.species(t).two[which][ip * nE + i] * f.step();
                    energy[which] += f.species(t).two[which][ip * nE + i] * f.step() * f.E()[i];
                }
            for (const lca::TwoHolePart& part : two.parts()) {
                if ((part.channel & 1) != t) continue;
                const double start = energies.threshold[part.channel < 2 ? part.channel : 2] + excitation(part.channel == 0 ? 0 : 1, part.hole1) + excitation(part.channel == 1 ? 1 : 0, part.hole2);
                for (size_t iq = 0; iq < q.x.size(); iq++) {
                    const double q2 = q.x[iq] * q.x[iq];
                    reference[part.channel < 2 ? 0 : 1] += q.w[iq] * q2 * part.n[ip * q.x.size() + iq] / norms.getValue(part.channel) * (start + c * q2);
                }
            }
            std::printf("%s %s p = %.1f: integral %.5e (%.5e), mean energy of the two-hole part %.3f (%.3f) and %.3f (%.3f) MeV\n", name, t ? "n" : "p", p[ip], f.integral(t, ip), f.species(t).n[ip],
                        energy[0] / number[0], reference[0] / number[0], energy[1] / number[1], reference[1] / number[1]);
            for (int which = 0; which < 2; which++) CHECK_NEAR(energy[which] / number[which], reference[which] / number[which], 0.2);
        }
}

void shapes(const options::Settings& s) {
    driver::NucleusSpec spec;
    spec.A = 4, spec.Z = 2, spec.name = "He4";
    const std::unique_ptr<NucleusIso> nucleus = driver::make_nucleus(spec, s);
    const IsoMatrixElement norms = driver::compute_norms(*nucleus, s).total;
    const std::vector<double> p = {0.4, 1.9};
    // lines at the threshold
    const lca::HoleEnergies lines = changed(4, 2, s.nu(4), "0s1/2 p width=0\n0s1/2 n width=0\n");
    const lca::SpectralFunction f(*nucleus, s, norms, lines, p, 1., 300);
    const double c = RECOIL * 1.5;
    for (int i : {60, 101, 205}) {
        for (int which = 0; which < 2; which++) {
            // the line is spread over the first bin of 0.2 MeV: its mean is 0.1 MeV for every hole
            const double q = std::sqrt((f.E()[i] - 0.2 - lines.threshold[which == 0 ? 0 : 2]) / c);
            const lca::TwoHoleDensity two(lca::shell_pairs(4, 2), paths::cache_dir(), s, s.nu(4), 4, p, {q});
            for (const lca::TwoHolePart& part : two.parts())
                if (part.channel == 2 * which)
                    for (size_t ip = 0; ip < p.size(); ip++) {
                        const double reference = part.n[ip] * q / (2. * c) / norms.getValue(part.channel);
                        CHECK_NEAR(f.species(0).two[which][ip * 300 + i], reference, 1e-3 * reference);
                    }
        }
    }
    // Gaussian
    const lca::HoleEnergies gauss = changed(4, 2, s.nu(4), "0s1/2 p mean=60 width=10\n");
    const lca::SpectralFunction g(*nucleus, s, norms, gauss, p, 1., 300);
    double all = 0.;
    for (int i = 0; i < 300; i++) all += g.species(0).one[0][i];
    for (int i : {50, 59, 66}) {
        const auto cumulative = [](double E) { return 0.5 * std::erf((E - 60.) * std::sqrt(std::log(2.)) / 5.); };
        CHECK_NEAR(g.species(0).one[0][i] / all, cumulative(i + 1.) - cumulative(i), 1e-4);
    }
}

} // namespace

int main() {
    paths::setup();
    const options::Settings hard{options::Central::HardCore, {true, true, true}, 45., 25.}, soft{options::Central::VMC, {true, true, true}, 45., 25.};
    energies();
    sums("7Li", 7, 3, hard);
    sums("16O", 16, 8, soft);
    options::Settings cm = hard;
    cm.cm = true;
    sums("7Li without c.m. motion", 7, 3, cm);
    options::Settings ws = hard;
    ws.mean_field = options::MeanField::WoodsSaxon;
    sums("7Li, Woods-Saxon", 7, 3, ws, 1e-3); // links and components of the pair states are left out in both
    CHECK(throws([&] { // the nucleus belongs to other settings
        const NucleusIso oscillator(paths::cache_dir(), paths::cache_dir(), 7, 3);
        lca::SpectralFunction(oscillator, ws, IsoMatrixElement(1., 1., 1., 1.), lca::HoleEnergies::standard(7, 3, ws.nu(7)), {1.}, 1., 10);
    }));
    shapes(soft);
    const NucleusIso deuteron(paths::cache_dir(), paths::cache_dir(), 2, 1);
    CHECK(throws([&] { lca::SpectralFunction(deuteron, hard, IsoMatrixElement(1., 1., 1., 1.), lca::HoleEnergies(), {1.}, 1., 10); }));
    std::remove(FILE_NAME);
    return test_report();
}
