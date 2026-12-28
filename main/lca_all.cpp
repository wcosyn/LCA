#include "cliargs.h"
#include "log.h"
#include "lca_error.h"
#include "paths.h"
#include "provenance.h"
#include "driver.h"
#include "driver_steps.h"
#include "integration_params.h"
#include "nucleus_iso.h"
#include <algorithm>
#include <chrono>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

/**
 * @brief Several quantities of one nucleus in one process: the nucleus (pair data, Moshinsky brackets) is built and the norm computed once,
 *        then the requested steps `radius`, `kinenergy`, `obmd`, `obwd` run on them (the individual drivers each repeat that setup).
 *
 * Every step writes the same files as the single driver of that name. After each phase a line `[timing] <phase> <seconds>` is printed
 * (phase `setup` = nucleus + norm, then one per step), so that a batch script can log the cost of every calculation.
 */
namespace {
const std::vector<std::string> kSteps = {"radius", "kinenergy", "obmd", "obdens", "charge", "obwd"};

/// Remove `steps=a,b` / `--steps=a,b` from argv (argc is reduced) and return the list (default radius,kinenergy,obmd).
std::vector<std::string> take_steps(int& argc, char** argv) {
    std::string value = "radius,kinenergy,obmd";
    for (int i = 1; i < argc; i++) {
        const std::string a = argv[i];
        std::string v;
        if (a.compare(0, 6, "steps=") == 0) v = a.substr(6);
        else if (a.compare(0, 8, "--steps=") == 0) v = a.substr(8);
        else continue;
        value = v;
        for (int j = i; j + 1 < argc; j++) argv[j] = argv[j + 1];
        argc--;
        break;
    }
    std::vector<std::string> out;
    std::stringstream ss(value);
    std::string item;
    while (std::getline(ss, item, ',')) {
        bool known = false;
        for (const std::string& k : kSteps) known = known || k == item;
        if (!known) throw cli::Error("steps= must be a comma-separated list of radius, kinenergy, obmd, obdens, charge, obwd, not '" + item + "'");
        out.push_back(item);
    }
    if (out.empty()) throw cli::Error("steps= is empty");
    return out;
}

double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
} // namespace

int main(int argc, char* argv[]) {
    driver::start(argc, argv);
    const std::string usage = "lca_all A Z name hardcore|vmc outputdir [a=45] [b=25] [qmax=18] [correlations=all|central,tensor,spinisospin] [layout=tree|legacy] [meanfield=ho|ws|wsfit] [quanta=] [kmax=4.9] [kstep=0.1] [rmax=] [rstep=] [cm=no|yes] [steps=radius,kinenergy,obmd,obdens,charge,obwd]\n"
        "       several quantities of one nucleus in one run: the nucleus and the norm are computed once, then every step of `steps` (default radius,kinenergy,obmd)\n"
        "       writes the files of the driver of the same name (radius, kinenergy, obmd, obdens, obwd; charge: obdens.charge.dat of obdens charge=yes; obwd writes the Wigner distributions into outputdir as well);\n"
        "       prints `[timing] <phase> <seconds>` after the setup (nucleus + norm) and after every step\n"
        "       (hardcore|vmc may also be written hard|soft or 1|0, or given as central=hardcore|vmc anywhere on the line instead of the positional argument)";
    driver::NucleusSpec spec;
    std::string outputdir;
    cli::RunOptions run;
    std::vector<std::string> steps;
    driver::parse_or_fail(usage, [&] {
        steps = take_steps(argc, argv);
        cli::take_central_key(argc, argv, 4);
        cli::check_argc(argc, 5, 17);
        spec = driver::parse_nucleus(argv, 1);
        run = cli::parse_run_options(argv, 6, argc, {"kmax", "kstep", "rmax", "rstep"}, nullptr, nullptr, true);
        cli::check_grid(run.grid, spec.A, std::count(steps.begin(), steps.end(), "obwd") > 0);
        const bool charge = std::count(steps.begin(), steps.end(), "charge") > 0;
        if (run.cm && run.mean_field != options::MeanField::Oscillator && spec.A < 3 && (charge || std::count(steps.begin(), steps.end(), "obdens") || std::count(steps.begin(), steps.end(), "obmd")))
            throw cli::Error("cm=yes with meanfield=ws: the steps obmd, obdens and charge need A >= 3");
        if (charge && spec.Z == 0) throw cli::Error("the step charge needs protons");
        if (run.cm && std::count(steps.begin(), steps.end(), "obwd") && (run.mean_field != options::MeanField::Oscillator || spec.A < 3))
            throw cli::Error("cm=yes: the step obwd needs meanfield=ho and A >= 3");
        if (charge || std::count(steps.begin(), steps.end(), "obdens")) {
            cli::check_density_grid(run.grid);
            if (run.layout != options::Layout::Tree) throw cli::Error("the steps obdens and charge have the tree layout only");
        }
        run.central = cli::parse_central(argv[4]);
        outputdir = argv[5];
        cli::check_dir(outputdir, "output directory");
        cli::check_data_dir();
    });
    driver::begin_run(argc, argv, spec, run);
    provenance::set("output directory", outputdir);
    {
        std::string list;
        for (const std::string& s : steps) list += (list.empty() ? "" : ",") + s;
        provenance::set("steps", list);
    }
    provenance::set("radial integral", integration::describe(integration::com_fixed));
    provenance::set("correlation function integrals", integration::describe_cf());

    const auto t0 = std::chrono::steady_clock::now();
    std::unique_ptr<NucleusIso> nuc = driver::make_nucleus(spec, run);
    const driver::Norms norms = driver::compute_norms(*nuc, run);
    lca::logger::info() << "[timing] setup " << seconds_since(t0) << std::endl;

    for (const std::string& step : steps) {
        const auto t1 = std::chrono::steady_clock::now();
        if (step == "radius") driver::write_radius(*nuc, spec, run, norms, outputdir);
        else if (step == "kinenergy") driver::write_kinenergy(*nuc, spec, run, norms, outputdir);
        else if (step == "obmd") driver::write_obmd(*nuc, spec, run, norms, outputdir);
        else if (step == "obdens") driver::write_obdens(*nuc, spec, run, norms, outputdir);
        else if (step == "charge") driver::write_charge(*nuc, spec, run, norms, outputdir);
        else driver::write_obwd(*nuc, spec, run, norms, outputdir);
        lca::logger::info() << "[timing] " << step << " " << seconds_since(t1) << std::endl;
    }
    lca::logger::info() << "[timing] total " << seconds_since(t0) << std::endl;
    return 0;
}
