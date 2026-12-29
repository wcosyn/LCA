/**
 * @file core.cpp
 * @brief Python module `lca._core`: the calculations of the single-nucleus drivers as functions that return numbers (pybind11).
 *
 * Deliberately thin: it converts arguments and results only. The user-facing class is `lca.Nucleus` (python/lca/nucleus.py).
 */
#include "correlation_functions.h"
#include "density_iso_ob3.h"
#include "triplet_relative_density.h"
#include "driver_steps.h"
#include "lca_error.h"
#include "log.h"
#include "nucleus_iso.h"
#include "ob_distribution.h"
#include "options.h"
#include "output_layout.h"
#include "paths.h"
#include "provenance.h"
#include "shell.h"
#include "spectral_function.h"
#include "wigner_iso_ob3.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <mutex>
#include <omp.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <string>
#include <vector>

namespace py = pybind11;

namespace {

/// One calculation at a time: a calculation uses all OpenMP threads, and the nucleus builds its pair data on first use.
std::mutex calculation_mutex;

/** @brief Sets the number of OpenMP threads of the calling thread for the lifetime of the object. */
class Threads {
public:
    /// @param n number of threads, 0 = leave it as it is
    explicit Threads(int n) : saved(omp_get_max_threads()) { if (n > 0) omp_set_num_threads(n); }
    ~Threads() { omp_set_num_threads(saved); }
    Threads(const Threads&) = delete;
    Threads& operator=(const Threads&) = delete;
private:
    int saved; ///< value to restore
};

/**
 * @brief Run a calculation without the Python lock (other Python threads continue), one at a time.
 * @param threads number of OpenMP threads, 0 = default
 * @param calculation the calculation, must not touch Python objects
 * @return its result
 */
template <class F>
auto run(int threads, F&& calculation) {
    py::gil_scoped_release release;
    std::lock_guard<std::mutex> lock(calculation_mutex);
    Threads set(threads);
    return calculation();
}

/**
 * @brief Check a parameter against the range that the drivers accept (cli::parse_run_options).
 * @param x the value @param name its name @param min smallest and @param max largest accepted value
 * @throws py::value_error outside the range or not a number
 */
void check_range(double x, const std::string& name, double min, double max) {
    if (!(x >= min && x <= max)) throw py::value_error(name + " = " + std::string(py::str(py::float_(x))) + " is not in the range " + std::string(py::str(py::float_(min))) + " .. " + std::string(py::str(py::float_(max))));
}

/** @brief Copy values into a numpy array. @param v the values @param shape shape of the array @return the array */
py::array_t<double> to_array(const std::vector<double>& v, const std::vector<py::ssize_t>& shape) {
    py::array_t<double> a(shape);
    std::copy(v.begin(), v.end(), a.mutable_data());
    return a;
}

/** @brief {"k", "r" (Wigner only), "values": list per channel of a list per column of arrays}. @param d the distribution @return the dict */
py::dict to_dict(const lca::ObDistribution& d) {
    const py::ssize_t nk = d.k.size(), nr = d.r.size();
    const std::vector<py::ssize_t> shape = d.k.empty() ? std::vector<py::ssize_t>{nr} : d.r.empty() ? std::vector<py::ssize_t>{nk} : std::vector<py::ssize_t>{nk, nr};
    py::list channels;
    for (const auto& channel : d.values) {
        py::list columns;
        for (const auto& column : channel) columns.append(to_array(column, shape));
        channels.append(columns);
    }
    py::dict result;
    result["k"] = to_array(d.k, {nk});
    if (!d.r.empty()) result["r"] = to_array(d.r, {nr});
    result["values"] = channels;
    return result;
}

/** @brief A nucleus with its pair data, kept between calculations. */
class PyNucleus {
public:
    /**
     * @param A mass number
     * @param Z proton number
     * @param mosh directory of the shipped Moshinsky brackets
     * @param cache writable directory for new brackets
     */
    PyNucleus(int A, int Z, const std::string& mosh, const std::string& cache) {
        if (A < 2) throw py::value_error("A = " + std::to_string(A) + " must be at least 2 (the operators are sums over pairs)");
        if (Z < 0 || Z > A) throw py::value_error("Z = " + std::to_string(Z) + " must satisfy 0 <= Z <= A = " + std::to_string(A));
        run(0, [&] {
            paths::setup(mosh, cache);
            nucleus = driver::make_nucleus({A, Z, ""}, options::Settings());
            return 0;
        });
    }

    /// @return {"p", "n"} -> {shell: energy [MeV]}, empty for the oscillator
    py::dict shell_energies(const options::Settings& s) {
        check(s);
        run(0, [&] { prepare(s); return 0; });
        py::dict d;
        for (const lca::Species species : {lca::Species::Proton, lca::Species::Neutron}) {
            py::dict energies;
            for (int i = 0; i < (int)Shell::shells.size(); i++) {
                const double e = nucleus->mean_field().energy(species, i);
                if (!std::isnan(e)) energies[py::str(Shell::shells[i].name())] = e;
            }
            d[species == lca::Species::Proton ? "p" : "n"] = energies;
        }
        return d;
    }

    /// @return {"mf", "corr", "total"} -> list pp, nn, np_p, np_n, p, n, all nucleons
    py::dict norms(const options::Settings& s, int threads) {
        check(s);
        const driver::Norms n = run(threads, [&] { prepare(s); return driver::compute_norms(*nucleus, s); });
        const int A = nucleus->getA(), Z = nucleus->getZ();
        auto list = [&](const IsoMatrixElement& x) {
            py::list l;
            for (int i = 0; i < 4; i++) l.append(x.getValue(i));
            l.append(Z > 0 ? x.norm_p(A, Z) : NAN);
            l.append(A > Z ? x.norm_n(A, Z) : NAN);
            l.append(x.norm(A, Z));
            return l;
        };
        py::dict d;
        d["mf"] = list(n.mf);
        d["corr"] = list(n.corr);
        d["total"] = list(n.total);
        return d;
    }

    /// @return {"all", "p", "n"} -> (mean field, with correlations) [fm]
    py::dict radii(const options::Settings& s, int threads) {
        check(s);
        const driver::Radii r = run(threads, [&] { prepare(s); return driver::compute_radii(*nucleus, s, driver::compute_norms(*nucleus, s)); });
        py::dict d;
        d["all"] = py::make_tuple(r.all.ipm, r.all.lca);
        d["p"] = py::make_tuple(r.p.ipm, r.p.lca);
        d["n"] = py::make_tuple(r.n.ipm, r.n.lca);
        return d;
    }

    /// @return per channel (mean field, with correlations, mean-field part, correlated part) [MeV]
    py::list kinenergy(const options::Settings& s, int threads) {
        check(s);
        const auto rows = run(threads, [&] { prepare(s); return driver::compute_kinenergy(*nucleus, s, driver::compute_norms(*nucleus, s)); });
        py::list l;
        for (const driver::KineticEnergy& t : rows) l.append(py::make_tuple(t.ipm, t.lca, t.mf, t.corr));
        return l;
    }

    /// @return the momentum distribution, see to_dict()
    py::dict obmd(const options::Settings& s, int threads, const std::vector<int>& selection) {
        check(s);
        const lca::StateSelection selected = to_selection(selection);
        return to_dict(run(threads, [&] {
            prepare(s);
            density_iso_ob3 density(nucleus.get(), driver::compute_norms(*nucleus, s).total, s);
            density.select(selected);
            return density.compute(s.grid.k());
        }));
    }

    /// @return {"values": the columns, "radius": rms charge radius (mean field, with correlations) [fm]}
    py::dict charge(const options::Settings& s, int threads, const std::vector<double>& r) {
        check(s);
        check_momenta(r, "r", options::Grid::R_LIMIT);
        if (nucleus->getZ() == 0) throw py::value_error("there is no charge density without protons");
        const driver::ChargeDensity c = run(threads, [&] { prepare(s); return driver::compute_charge(*nucleus, s, driver::compute_norms(*nucleus, s), r); });
        py::list values;
        for (const std::vector<double>& column : c.values) values.append(py::array_t<double>(column.size(), column.data()));
        py::dict d;
        d["values"] = values;
        d["radius"] = py::make_tuple(c.ipm, c.lca);
        return d;
    }

    /// @return the density, see to_dict() (k is empty)
    py::dict obdens(const options::Settings& s, int threads, const std::vector<int>& selection, const std::vector<double>& r) {
        check(s);
        check_momenta(r, "r", options::Grid::R_LIMIT);
        const lca::StateSelection selected = to_selection(selection);
        return to_dict(run(threads, [&] {
            prepare(s);
            density_iso_ob3 density(nucleus.get(), driver::compute_norms(*nucleus, s).total, s);
            density.select(selected);
            return density.compute_density(r);
        }));
    }

    /**
     * @brief The momentum distribution split by pairs of shells and by shell (driver::compute_shell_split).
     * @param s the settings @param threads number of OpenMP threads @param selection nA, lA, nB, lB, S, T @param cut [fm^-1] lower limit of the integrals `high`
     * @return {"k", "pairs", "shells"}: lists of (channel, shell, shell, number of pairs, columns, norm, high) and (species, shell, columns, norm, high); the
     *         columns are an array [mf and the six correlated terms][k], norm and high have the same seven numbers
     */
    py::dict obmd_shells(const options::Settings& s, int threads, const std::vector<int>& selection, double cut) {
        check(s);
        check_range(cut, "cut", 0., options::Grid::K_LIMIT);
        const lca::StateSelection selected = to_selection(selection);
        const driver::ShellSplit split = run(threads, [&] { prepare(s); return driver::compute_shell_split(*nucleus, s, driver::compute_norms(*nucleus, s), s.grid.k(), cut, selected); });
        typedef lca::ShellPart::Terms Terms;
        const auto numbers = [](const Terms& t) {
            py::list l;
            l.append(t.mf);
            for (double x : t.terms)
                l.append(x);
            return l;
        };
        const auto columns = [](const std::vector<Terms>& n) {
            py::array_t<double> a({(std::size_t)lca::ShellPart::TERMS + 1, n.size()});
            auto v = a.mutable_unchecked<2>();
            for (std::size_t i = 0; i < n.size(); i++) {
                v(0, i) = n[i].mf;
                for (int t = 0; t < lca::ShellPart::TERMS; t++)
                    v(t + 1, i) = n[i].terms[t];
            }
            return a;
        };
        py::list pairs, shells;
        for (const lca::ShellPart& x : split.pairs)
            pairs.append(py::make_tuple(layout::channels()[x.channel], Shell::shells[x.i1].name(), Shell::shells[x.i2].name(), x.pairs, columns(x.n), numbers(x.norm), numbers(x.high)));
        for (const driver::ShellSplit::Single& x : split.shells)
            shells.append(py::make_tuple(x.proton ? "p" : "n", Shell::shells[x.shell].name(), columns(x.n), numbers(x.norm), numbers(x.high)));
        py::dict d;
        d["k"] = py::array_t<double>(split.k.size(), split.k.data());
        d["pairs"] = pairs;
        d["shells"] = shells;
        return d;
    }

    /// @return pair counting (lca::pair_state_numbers()): list of (type, shell, shell, n, l, S, j, T, number) @param s the settings @param threads number of OpenMP threads
    py::list pair_states(const options::Settings& s, int threads) {
        check(s);
        const std::vector<lca::PairStateNumber> numbers = run(threads, [&] { prepare(s); return lca::pair_state_numbers(*nucleus); });
        static const char* const types[3] = {"pp", "nn", "np"};
        py::list l;
        for (const lca::PairStateNumber& x : numbers)
            l.append(py::make_tuple(types[x.type], Shell::shells[x.i1].name(), Shell::shells[x.i2].name(), x.n, x.l, x.S, x.j, x.T, x.number));
        return l;
    }

    /// @return the energies of the holes as text (lca::HoleEnergies::table()) @param s the settings @param changes lines with changes
    std::string hole_energies(const options::Settings& s, const std::string& changes) {
        check(s);
        return lca::HoleEnergies::from_text(nucleus->getA(), nucleus->getZ(), s.nu(nucleus->getA()), changes).table();
    }

    /**
     * @brief The spectral function (lca::SpectralFunction).
     * @param s the settings @param threads number of OpenMP threads @param changes lines with changes of the energies of the holes
     * @param p [fm^-1] momenta @param step [MeV] width of the bins of E @param bins their number
     * @return {"E", "energies", "species"}: centres of the bins, the energies as text, and for protons and neutrons ({} without them) {"n", "1h": {shell: [p][E]}, "2h": [same, other species] of [p][E]}
     */
    py::dict spectral(const options::Settings& s, int threads, const std::string& changes, const std::vector<double>& p, double step, int bins) {
        check(s);
        check_momenta(p, "p", options::Grid::K_LIMIT);
        check_range(step, "Estep", 0.1, 3000.);
        check_range(bins, "number of energies", 1, 30000);
        if (p.size() * bins > 2000000) throw py::value_error("the grid (p, E) has more than 2000000 points");
        const int A = nucleus->getA(), Z = nucleus->getZ();
        std::string table;
        const std::unique_ptr<lca::SpectralFunction> f = run(threads, [&] {
            prepare(s);
            const lca::HoleEnergies energies = lca::HoleEnergies::from_text(A, Z, s.nu(A), changes);
            table = energies.table();
            return std::make_unique<lca::SpectralFunction>(*nucleus, s, driver::compute_norms(*nucleus, s).total, energies, p, step, bins);
        });
        const auto grid = [&](const std::vector<double>& x) { return py::array_t<double>({p.size(), (std::size_t)bins}, x.data()); };
        py::list species;
        for (int t = 0; t < 2; t++) {
            py::dict d;
            if ((t == 0 ? Z : A - Z) > 0) {
                const lca::SpectralFunction::Species& x = f->species(t);
                py::dict one;
                for (std::size_t i = 0; i < x.one.size(); i++) one[py::str(Shell::shells[i].name())] = grid(x.one[i]);
                d["1h"] = one;
                d["2h"] = py::make_tuple(grid(x.two[0]), grid(x.two[1]));
                d["n"] = py::array_t<double>(x.n.size(), x.n.data());
            }
            species.append(d);
        }
        py::dict d;
        d["E"] = py::array_t<double>(f->E().size(), f->E().data());
        d["energies"] = table;
        d["species"] = species;
        return d;
    }

    /// @return the Wigner distribution, see to_dict()
    py::dict obwd(const options::Settings& s, int threads, const std::vector<int>& selection) {
        check(s);
        const lca::StateSelection selected = to_selection(selection);
        return to_dict(run(threads, [&] {
            prepare(s);
            wigner_iso_ob3 wigner(nucleus.get(), driver::compute_norms(*nucleus, s).total, s);
            wigner.select(selected);
            return wigner.compute(s.grid.k(), s.grid.r(nucleus->getA()));
        }));
    }

    /**
     * @brief n2(k) or n2(k, P), see lca.Nucleus.tbmd_rel and tbmd_td.
     * @param s the settings
     * @param threads number of OpenMP threads
     * @param selection nA, lA, nB, lB, S, T of the correlated pair @param measured list of [S, T] of the measured pair (-1: all)
     * @param k relative momenta @param P pair momenta, empty for n2(k)
     * @param Kmax largest multipole @param odd odd multipoles of the np pairs @param angles angles [degrees] @param separation largest separation of the close pairs [fm], 0: not calculated
     * @param parts all, 2b or 3b @param triplets split by triplet @param terms split by correlation function
     * @return for every element of measured a list pp, nn, np of dicts: "columns" -> {name: array}, "integrals", "pair_norm", "triplets"
     */
    py::list pairs(const options::Settings& s, int threads, const std::vector<int>& selection, const std::vector<std::array<int, 2>>& measured, const std::vector<double>& k, const std::vector<double>& P,
                   int Kmax, bool odd, std::vector<double> angles, double separation, const std::string& parts, bool triplets, bool terms) {
        check(s);
        const bool relative = P.empty();
        check_momenta(k, "k", relative ? double(lca::TripletRelativeDensity::K_LIMIT) : double(options::PairGrid::LIMIT));
        if (!relative)
            check_momenta(P, "P", options::PairGrid::LIMIT);
        if (k.size() * std::max<std::size_t>(P.size(), 1) > options::PairGrid::MAX_POINTS)
            throw py::value_error("more than " + std::to_string(options::PairGrid::MAX_POINTS) + " points (P, k)");
        if (Kmax < 0 || (Kmax % 2 != 0 && !odd) || Kmax > 40)
            throw py::value_error("Kmax must be an even number from 0 to 40 (odd numbers only with odd=True)");
        if (odd && Kmax == 0 && angles.empty())
            throw py::value_error("odd=True needs Kmax or angles");
        if (angles.size() > 20)
            throw py::value_error("at most 20 angles");
        for (double angle : angles)
            check_range(angle, "angle", 0., 180.);
        std::sort(angles.begin(), angles.end());
        angles.erase(std::unique(angles.begin(), angles.end()), angles.end());
        if (parts != "all" && parts != "2b" && parts != "3b")
            throw py::value_error("parts must be all, 2b or 3b");
        if (separation != 0.) {
            check_range(separation, "separation", 0.1, options::Grid::R_LIMIT);
            if (relative || parts == "3b")
                throw py::value_error("separation is for tbmd_td, and for the mean field and the two-body part only");
        }
        driver::PairRun r;
        static_cast<lca::StateSelection&>(r.sel) = to_selection(selection);
        std::vector<lca::MeasuredPair> selections;
        for (const std::array<int, 2>& m : measured) {
            selections.push_back({m[0], m[1]});
            if (odd && m[1] >= 0)
                throw py::value_error("odd=True has no meaning for measured pairs with a given isospin");
        }
        r.settings = s;
        r.Kmax = Kmax;
        r.odd = odd;
        r.angles = angles;
        r.separation = separation;
        r.two_body = parts != "3b";
        r.three_body = parts != "2b";
        r.triplets = triplets;
        r.terms = terms;
        std::vector<std::array<lca::PairTable, 3>> tables(selections.size());
        const std::vector<driver::PairCalculation> calculations = run(threads, [&] {
            prepare(s);
            std::vector<driver::PairCalculation> result = relative ? driver::compute_tbmd_rel(*nucleus, r, selections, k) : driver::compute_tbmd_td(*nucleus, r, selections, k, P);
            for (std::size_t i = 0; i < result.size(); i++)
                for (int type = 0; type < 3; type++) {
                    result[i].select(type);
                    tables[i][type] = result[i].table();
                }
            return result;
        });
        const std::vector<py::ssize_t> shape = relative ? std::vector<py::ssize_t>{py::ssize_t(k.size())} : std::vector<py::ssize_t>{py::ssize_t(P.size()), py::ssize_t(k.size())};
        py::list all;
        for (std::size_t m = 0; m < calculations.size(); m++) {
            py::list types;
            for (int type = 0; type < 3; type++) {
                const lca::PairTable& table = tables[m][type];
                py::dict columns;
                for (std::size_t i = 0; i < table.columns.size(); i++)
                    columns[py::str(table.columns[i])] = to_array(table.values[i], shape);
                types.append(pair_info(calculations[m], type, columns));
            }
            all.append(types);
        }
        return all;
    }

private:
    /**
     * @brief The nucleus for these settings: the functions of a Woods-Saxon mean field depend on a, b and the number of quanta, so it is made again if one of them changes.
     * Call it inside run() only.
     * @param s the settings
     */
    void prepare(const options::Settings& s) {
        const int A = nucleus->getA(), Z = nucleus->getZ();
        const std::string wanted = s.mean_field == options::MeanField::Oscillator ? "" : std::to_string(s.largest_quanta(A, Z)) + " " + std::to_string(s.nu(A)) + " " + s.field_name();
        if (wanted == made) return;
        nucleus = driver::make_nucleus({A, Z, ""}, s);
        made = wanted;
    }

    /** @brief The norms of one pair type in the form of `lca.PairDistribution`. @param c the calculation @param type 0 pp, 1 nn, 2 np @param columns the distributions @return the dict */
    static py::dict pair_info(const driver::PairCalculation& c, int type, const py::dict& columns) {
        py::dict integrals, triplets;
        integrals["mf"] = c.integrals.pairs[type];
        integrals["corr"] = c.integrals.two_body[type];
        const bool known = !std::isnan(c.integrals.three_body[type]); // not for a selection of the measured pair without the three-body part
        if (known)
            integrals["3b"] = c.integrals.three_body[type];
        std::array<py::list, 2> names;
        std::array<std::string, 2> triplet;
        for (int i : lca::spectator_channels(lca::PairDensity::Type(lca::PairDensity::PP + type))) {
            const lca::SpectatorChannel channel = lca::SpectatorChannel::at(i);
            const std::string column = "3b[" + channel.name() + "]";
            if (known)
                integrals[py::str(column)] = c.integrals.channels[i];
            names[channel.partner].append(column);
            triplet[channel.partner] = channel.triplet();
        }
        for (int third = 0; third < 2; third++) {
            if (!(c.norms.fraction[type][third] > 0.))
                continue;
            py::dict t;
            t["fraction"] = c.norms.fraction[type][third];
            t["norm"] = c.norms.triplet[type][third];
            t["columns"] = names[third];
            triplets[py::str(triplet[third])] = t;
        }
        py::dict d;
        d["columns"] = columns;
        d["integrals"] = integrals;
        d["pair_norm"] = c.norms.relative(type);
        d["triplets"] = triplets;
        return d;
    }

    /** @brief A grid of momenta. @param x the values @param name for the message @param limit largest value @throws py::value_error if it is empty, not ascending or outside 0 .. limit */
    static void check_momenta(const std::vector<double>& x, const std::string& name, double limit) {
        if (x.empty())
            throw py::value_error("no values of " + name);
        for (std::size_t i = 0; i < x.size(); i++) {
            check_range(x[i], name, 0., limit);
            if (i > 0 && !(x[i] > x[i - 1]))
                throw py::value_error("the values of " + name + " must be ascending");
        }
    }

    /** @brief The selection from the numbers nA, lA, nB, lB, S, T (-1: all). @param v six numbers @return the selection */
    static lca::StateSelection to_selection(const std::vector<int>& v) {
        if (v.size() != 6) throw py::value_error("the selection has six numbers: nA, lA, nB, lB, S, T");
        lca::StateSelection s;
        s.nA = v[0];
        s.lA = v[1];
        s.nB = v[2];
        s.lB = v[3];
        s.S = v[4];
        s.T = v[5];
        return s;
    }

    /** @brief The oscillator parameter must be positive for this nucleus. @param s the settings @throws py::value_error otherwise */
    void check(const options::Settings& s) const {
        try {
            s.nu(nucleus->getA());
        } catch (const lca::Error& e) { // a wrong argument, not a failed calculation
            throw py::value_error(e.what());
        }
    }

    std::unique_ptr<NucleusIso> nucleus; ///< the pair data, filled on first use
    std::string made;                    ///< see prepare(): number of quanta and oscillator parameter of the Woods-Saxon functions, empty for the oscillator
};

} // namespace

PYBIND11_MODULE(_core, m) {
    m.doc() = "Compiled part of the lca package, use lca.Nucleus";
    lca::logger::set_level(lca::logger::quiet); // results are returned, not printed
    py::register_exception<lca::Error>(m, "Error", PyExc_RuntimeError);
    m.attr("MOSH_DIR") = NMD_MOSH_DIR;
    m.def("version", &provenance::version, "Version of the compiled code");
    m.def("default_cache_dir", &paths::cache_dir, "Directory for new Moshinsky brackets, as used by the drivers");

    m.def("correlation_functions", [](const std::vector<double>& distance, const std::string& central) {
        const bool hard= options::is_hard(options::parse_central(central));
        std::vector<double> c, t, s;
        for (const double d : distance) {
            const double r= std::abs(d) / std::sqrt(2.); // the functions take the relative oscillator coordinate
            c.push_back(hard ? lca::min_central_fit_Hard(r) : lca::min_central_fit_VMC(r));
            t.push_back(lca::tensor_fit(r));
            s.push_back(lca::spinisospin_fit(r));
        }
        return py::make_tuple(py::array_t<double>(c.size(), c.data()), py::array_t<double>(t.size(), t.data()), py::array_t<double>(s.size(), s.data()));
    }, py::arg("distance"), py::arg("central"), "Central (-g_c), tensor and spin-isospin correlation functions at distances |r1 - r2| in fm");

    py::class_<options::Settings>(m, "Settings")
        .def(py::init([](const std::string& central, const std::string& correlations, double a, double b, int qmax) {
                 check_range(a, "a", 1e-6, 1e3);
                 check_range(b, "b", -1e3, 1e3);
                 check_range(qmax, "qmax", 1, 30);
                 options::Settings s;
                 s.central = options::parse_central(central);
                 s.corr = options::parse_correlations(correlations);
                 s.a = a;
                 s.b = b;
                 s.qmax = qmax;
                 return s;
             }), py::arg("central"), py::arg("correlations"), py::arg("a"), py::arg("b"), py::arg("qmax"))
        .def("set_grid", [](options::Settings& s, double kmax, double kstep, double rmax, double rstep) {
                 s.grid.kmax = kmax;
                 s.grid.kstep = kstep;
                 s.grid.rmax = rmax;
                 s.grid.rstep = rstep;
             }, py::arg("kmax"), py::arg("kstep"), py::arg("rmax"), py::arg("rstep"), "Grids of obmd / obwd; 0 for rmax, rstep: the default")
        .def("set_mean_field", [](options::Settings& s, const std::string& mean_field, int quanta) {
                 check_range(quanta, "quanta", 0, 30);
                 s.mean_field = options::parse_mean_field(mean_field);
                 s.quanta = quanta;
                 if (quanta > 0 && s.mean_field == options::MeanField::Oscillator) throw py::value_error("quanta needs the Woods-Saxon mean field");
             }, py::arg("mean_field"), py::arg("quanta"), "ho, ws or wsfit; quanta = 0: chosen by the code")
        .def("set_potential", [](options::Settings& s, double V, double kappa, double radius, double offset, double a, double lambda, double radius_so, double V_surface) {
                 if (s.mean_field != options::MeanField::WoodsSaxon) throw py::value_error("own parameters of the potential need the mean field ws");
                 if (!(V > 0. && radius > 0. && a > 0. && radius_so > 0.)) throw py::value_error("V, radius, a and radius_so must be positive");
                 lca::WoodsSaxon w;
                 w.V = V;
                 w.kappa = kappa;
                 w.radius = radius;
                 w.offset = offset;
                 w.a = a;
                 w.lambda = lambda;
                 w.radius_so = radius_so;
                 w.V_surface = V_surface;
                 s.potential = std::make_shared<const lca::WoodsSaxon>(w);
             }, py::arg("V"), py::arg("kappa"), py::arg("radius"), py::arg("offset"), py::arg("a"), py::arg("lambda_"), py::arg("radius_so"), py::arg("V_surface"), "Own parameters of the Woods-Saxon potential (lca::WoodsSaxon)")
        .def("woods_saxon", [](const options::Settings& s) {
                 const lca::WoodsSaxon w = s.woods_saxon();
                 py::dict d;
                 d["V"] = w.V;
                 d["kappa"] = w.kappa;
                 d["radius"] = w.radius;
                 d["offset"] = w.offset;
                 d["a"] = w.a;
                 d["lambda_"] = w.lambda;
                 d["radius_so"] = w.radius_so;
                 d["V_surface"] = w.V_surface;
                 return d;
             }, "The parameters of the Woods-Saxon potential")
        .def_readwrite("cm", &options::Settings::cm, "Remove the motion of the centre of mass")
        .def("nu", &options::Settings::nu, py::arg("A"), "Oscillator parameter [fm^-2]")
        .def("tag", &options::Settings::tag, "Directory name of the tree layout")
        .def_property_readonly("hard", &options::Settings::hard)
        .def_property_readonly("central", [](const options::Settings& s) { return s.corr.central; })
        .def_property_readonly("tensor", [](const options::Settings& s) { return s.corr.tensor; })
        .def_property_readonly("spinisospin", [](const options::Settings& s) { return s.corr.spinisospin; })
        .def_readonly("a", &options::Settings::a)
        .def_readonly("b", &options::Settings::b)
        .def_readonly("qmax", &options::Settings::qmax);

    py::class_<PyNucleus>(m, "Nucleus")
        .def(py::init<int, int, const std::string&, const std::string&>(), py::arg("A"), py::arg("Z"), py::arg("mosh_dir"), py::arg("cache_dir"))
        .def("shell_energies", &PyNucleus::shell_energies, py::arg("settings"))
        .def("norms", &PyNucleus::norms, py::arg("settings"), py::arg("threads") = 0)
        .def("radii", &PyNucleus::radii, py::arg("settings"), py::arg("threads") = 0)
        .def("kinenergy", &PyNucleus::kinenergy, py::arg("settings"), py::arg("threads") = 0)
        .def("obmd", &PyNucleus::obmd, py::arg("settings"), py::arg("threads") = 0, py::arg("selection"))
        .def("obdens", &PyNucleus::obdens, py::arg("settings"), py::arg("threads") = 0, py::arg("selection"), py::arg("r"))
        .def("charge", &PyNucleus::charge, py::arg("settings"), py::arg("threads") = 0, py::arg("r"))
        .def("obmd_shells", &PyNucleus::obmd_shells, py::arg("settings"), py::arg("threads") = 0, py::arg("selection"), py::arg("cut"))
        .def("pair_states", &PyNucleus::pair_states, py::arg("settings"), py::arg("threads") = 0)
        .def("hole_energies", &PyNucleus::hole_energies, py::arg("settings"), py::arg("changes"))
        .def("spectral", &PyNucleus::spectral, py::arg("settings"), py::arg("threads") = 0, py::arg("changes"), py::arg("p"), py::arg("step"), py::arg("bins"))
        .def("obwd", &PyNucleus::obwd, py::arg("settings"), py::arg("threads") = 0, py::arg("selection"))
        .def("pairs", &PyNucleus::pairs, py::arg("settings"), py::arg("threads") = 0, py::arg("selection"), py::arg("measured"), py::arg("k"), py::arg("P"), py::arg("Kmax"), py::arg("odd"), py::arg("angles"), py::arg("separation"), py::arg("parts"), py::arg("triplets"), py::arg("terms"));
}
