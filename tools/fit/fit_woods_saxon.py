#!/usr/bin/env python3
"""Fit of the Woods-Saxon potential to nuclei calculated with correlations: the parameters of ``meanfield=wsfit`` (``lca::WoodsSaxon::fitted``).

The parameters are the depth V + V_surface A^(-1/3), the isospin strength kappa, the radius R = radius A^(1/3) + offset and the diffuseness a. The spin-orbit part (lambda V and radius_so)
is that of arXiv:0709.3525. All calculated densities are without the motion of the centre of mass (cm=yes). For every nucleus of the fit chi^2 is the sum of
    ((r_ch - measured)/0.02 fm)^2                       charge radius (data/radii/charge_radii.txt)
    ((e_p + S_p)/1 MeV)^2 + ((e_n + S_n)/1 MeV)^2       last occupied shell and separation energy, where the table below has it
    6e4 fm int dr (r^2 (rho - measured)/Z)^2            charge density up to 14 fm (data/densities/charge_densities.txt); about 4 for 1% displaced charge
The weights are a choice: the measured errors are much smaller than the accuracy of the model. The errors that are printed are scaled with sqrt(chi^2/dof), with four data
per nucleus (radius, two energies, density).

    fit_woods_saxon.py hardcore|vmc|none [--start V,kappa,radius,offset,a,V_surface] [--jobs 4] [--check]
none: the mean field without correlations. --check: no fit, only the table for the start values and the nuclei that are not in the fit.
Needs the Python module (cmake -DNMD_PYTHON=ON) and numpy; 10 to 20 minutes with 5 jobs from the default start, 0.3 GB per job.
"""
import argparse
import concurrent.futures
import multiprocessing
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "python"))
import lca  # noqa: E402

NAMES = ("V", "kappa", "radius", "offset", "a", "V_surface")
STANDARD = (52.06, 0.639, 1.26, 0., 0.662, 0.)          # arXiv:0709.3525
SPIN_ORBIT = 24.1 * 52.06                            # lambda V
STEPS = np.array([0.5, 0.03, 0.01, 0.05, 0.02, 2.])      # for the derivatives
#: name: (A, Z, S_p, S_n) in MeV, AME2020 as in src/hole_energies.cpp; heavy nuclei first, for the distribution over the jobs
FIT = {"208Pb": (208, 82, 8.003, 7.368), "124Sn": (124, 50, None, None), "88Sr": (88, 38, None, None), "58Ni": (58, 28, 8.172, 12.216),
       "48Ca": (48, 20, 15.802, 9.952), "40Ca": (40, 20, 8.328, 15.635), "16O": (16, 8, 12.127, 15.664), "12C": (12, 6, 15.957, 18.721)}
OTHERS = {"196Pt": (196, 78, 8.241, 7.922), "116Sn": (116, 50, None, None), "92Mo": (92, 42, None, None), "56Fe": (56, 26, 10.184, 11.197), "32S": (32, 16, None, None),
          "28Si": (28, 14, None, None), "27Al": (27, 13, 8.271, 13.058), "4He": (4, 2, 19.814, 20.578)}
r = np.arange(141) * 0.1


def calculate(task):
    """One nucleus: rms charge radius, energies of the last shells of protons and neutrons, charge density."""
    (A, Z), mode, p = task
    potential = dict(zip(NAMES, p))
    potential["V"] += potential.pop("V_surface") * A**(-1 / 3)
    potential["lambda_"] = SPIN_ORBIT / potential["V"]
    nucleus = lca.Nucleus(A, Z, threads=1, meanfield="ws", potential=potential, cm=True)
    charge = nucleus.charge(r=r, central="vmc" if mode == "vmc" else "hardcore", correlations="none" if mode == "none" else "all")
    energies = nucleus.shell_energies()
    return np.concatenate([[charge.meta["charge_radius"]["LCA3"], max(energies["p"].values()), max(energies["n"].values())], charge.total])


class Data:
    """Measured values of the nuclei."""

    def __init__(self, nuclei):
        self.nuclei, self.radius, self.density = nuclei, {}, {}
        with open(lca.data_path("radii", "charge_radii.txt")) as table:
            radii = {(int(w[1]), int(w[0])): float(w[2]) for w in (line.split() for line in table if not line.startswith("#"))}
        for name, (A, Z, _, _) in nuclei.items():
            fits = lca.measured_charge_density(A, Z, r)
            self.radius[name] = radii[A, Z]
            self.density[name] = np.asarray(fits.get("SOG", fits.get("FB"))) if fits else None

    def residuals(self, results):
        """The terms of chi^2."""
        terms = []
        for name, (_, Z, Sp, Sn) in self.nuclei.items():
            x = results[name]
            terms += [[(x[0] - self.radius[name]) / 0.02]] + ([[x[1] + Sp, x[2] + Sn]] if Sp else [])
            terms.append(np.sqrt(6e4 * r[1]) * r**2 * (x[3:] - self.density[name]) / Z)
        return np.concatenate(terms)

    def show(self, results):
        """Prints the comparison, all without the motion of the centre of mass."""
        print("         r_ch [fm]  measured          displaced  rho/measured   e_p [MeV]   -S_p    e_n [MeV]   -S_n\n%54s" % "charge     r < 1 fm")
        for name, (_, Z, Sp, Sn) in self.nuclei.items():
            x, rho = results[name], self.density[name]
            shape = (50 * r[1] * np.sum(r**2 * abs(x[3:] - rho)) / Z, np.sum((r**2 * x[3:])[r < 1]) / np.sum((r**2 * rho)[r < 1])) if rho is not None else (np.nan, np.nan)
            print("  %-6s  %.3f     %.3f   %+5.1f%%    %4.1f%%      %5.2f        %6.2f   %7s     %6.2f   %7s"
                  % ((name, x[0], self.radius[name], 100 * (x[0] / self.radius[name] - 1)) + shape + (x[1], "%.2f" % -Sp if Sp else "-", x[2], "%.2f" % -Sn if Sn else "-")))
        sys.stdout.flush()


def fit(pool, mode, p):
    """Gauss-Newton steps from p; returns the parameters."""
    data = Data(FIT)

    def many(points):
        tasks = [(FIT[name][:2], mode, tuple(x)) for name in FIT for x in points]
        values = list(pool.map(calculate, tasks))
        return [{name: values[i * len(points) + j] for i, name in enumerate(FIT)} for j in range(len(points))]

    results, = many([p])
    f = data.residuals(results)
    print("start: chi^2 = %.1f" % (f @ f))
    data.show(results)
    for iteration in range(10):
        J = np.array([(data.residuals(x) - f) / h for x, h in zip(many([p + h * e for h, e in zip(STEPS, np.eye(len(p)))]), STEPS)]).T
        step = np.linalg.lstsq(J, -f, rcond=None)[0]
        trials = [p + s * step for s in (1., 0.5, 0.2)]
        best = min(zip(trials, many(trials)), key=lambda t: np.sum(data.residuals(t[1])**2))
        g = data.residuals(best[1])
        gain = f @ f - g @ g
        if gain > 0:
            p, results, f = best[0], best[1], g
        print("%2d: chi^2 = %.2f  " % (iteration + 1, f @ f) + "  ".join("%s %.4f" % x for x in zip(NAMES, p)), flush=True)
        if gain < 2e-3 * (f @ f):
            break
    errors = np.sqrt(np.diag(np.linalg.inv(J.T @ J)) * (f @ f) / (4 * len(FIT) - 4 - len(p)))
    print("result (%s): " % mode + ", ".join("%s = %.4f +/- %.4f" % x for x in zip(NAMES, p, errors)))
    data.show(results)
    return p


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("mode", choices=("hardcore", "vmc", "none"))
    parser.add_argument("--start", default=",".join("%g" % x for x in STANDARD))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--check", action="store_true")
    a = parser.parse_args()
    p = np.array([float(x) for x in a.start.split(",")])
    if len(p) != len(NAMES):
        parser.error("--start needs " + ",".join(NAMES))
    with concurrent.futures.ProcessPoolExecutor(a.jobs, multiprocessing.get_context("spawn")) as pool:
        if a.check:
            data = Data(dict(FIT, **OTHERS))
            data.show(dict(zip(data.nuclei, pool.map(calculate, [(x[:2], a.mode, tuple(p)) for x in data.nuclei.values()]))))
            return
        p = fit(pool, a.mode, p)
        others = Data(OTHERS)
        print("nuclei that are not in the fit:")
        others.show(dict(zip(OTHERS, pool.map(calculate, [(x[:2], a.mode, tuple(p)) for x in OTHERS.values()]))))


if __name__ == "__main__":
    main()
