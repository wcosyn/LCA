#include "oscillator_reference.h"

#include "mean_field.h"

#include <cmath>

namespace lca {

OscillatorReference::OscillatorReference(const NucleusIso& original, const options::Settings& s) : settings(s), nucleus(original.with_oscillator()) {
    const int A = original.getA(), Z = original.getZ();
    // sums of nu <r^2>, each with its own nu
    const auto radius = [&](const MeanField& field) {
        return field.sum_over_pairs(A, Z, [](const MeanField::Expansion& c, int l) { return mean_square(c, l, -1); }).getValue(6);
    };
    const double nu = original.mean_field().nu() * radius(MeanField()) / radius(original.mean_field());
    settings.mean_field = options::MeanField::Oscillator;
    settings.quanta = 0;
    settings.cm = false;
    settings.b = 0.;
    settings.a = 1.;
    settings.a = nu / settings.nu(A); // nu is proportional to a
}

options::Settings OscillatorReference::with(bool cm) const {
    options::Settings s = settings;
    s.cm = cm;
    return s;
}

} // namespace lca
