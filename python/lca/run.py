"""Run the LCA drivers from Python.

``Runner`` works in a sandbox: ``<workdir>/bin`` is the working directory, results go to ``<workdir>/out``, and the
data locations are given to the drivers through the environment (``LCA_MOSH_DIR`` = the repository's ``data/mosh``,
read only; ``LCA_CACHE_DIR`` = ``<workdir>/cache`` or the ``cache`` argument, where new Moshinsky brackets are written;
``LCA_RESULTS_DIR`` = ``<workdir>/results``). Nothing is written into the repository tree.

The drivers and the data are found through the ``LCA_ROOT`` environment variable (a repository), in the package itself (installed with
``pip install .``) or relative to this file (``python/lca/run.py`` -> repository root, after ``make install``).
"""
import os
import subprocess
import tempfile

import numpy as np

from . import io as lio


PACKAGE = os.path.dirname(os.path.abspath(__file__))


def data_path(*names):
    """A file or directory of ``data/``, in the installed package or in the repository, for example ``data_path("energies", "C12.txt")``."""
    for data in (os.path.join(PACKAGE, "data"), os.path.join(PACKAGE, "..", "..", "data")):
        path = os.path.abspath(os.path.join(data, *names))
        if os.path.exists(path):
            return path
    raise FileNotFoundError("no %s in the data of the LCA installation" % os.path.join(*names))


def measured_charge_density(A, Z, r, path=None):
    """Charge densities from elastic electron scattering (de Vries, de Jager, de Vries 1987): {"SOG", "FB"}, sum of Gaussians and Fourier-Bessel fit, as arrays at the radii ``r`` (fm).

    Normalised as ``Nucleus.charge`` (int r^2 rho dr = Z; divide by 4 pi for e fm^-3). A nucleus can have one or both fits, their difference is a measure of the
    uncertainty; the r.m.s. radii are in ``data/radii``. ``ValueError`` without a fit. ``path``: another file in the format of ``data/densities/charge_densities.txt``."""
    r, fits = np.asarray(r, dtype=float), {}
    with open(path or data_path("densities", "charge_densities.txt")) as f:
        rows = [line.split() for line in f if line.strip() and not line.startswith("#")]
    for a, z, kind, *numbers in rows:
        if (int(a), int(z)) != (A, Z):
            continue
        if kind == "SOG":
            gamma, density = float(numbers[1]) * np.sqrt(2. / 3), np.zeros_like(r)
            for R, Q in (map(float, pair.split(":")) for pair in numbers[2:]):
                density += Z * Q / (2 * np.pi ** 1.5 * gamma ** 3 * (1 + 2 * (R / gamma) ** 2)) * (np.exp(-((r - R) / gamma) ** 2) + np.exp(-((r + R) / gamma) ** 2))
        elif kind == "FB":
            R, *a = map(float, numbers)
            density = np.where(r < R, sum(c * np.sinc((n + 1) * r / R) for n, c in enumerate(a)), 0.)
        else:
            raise ValueError("unknown kind of fit %r" % kind)
        fits[kind] = 4 * np.pi * density
    if not fits:
        raise ValueError("no measured charge density for A = %d, Z = %d" % (A, Z))
    return fits


def find_root(root=None):
    """The directory with ``bin/obmd`` and ``data/mosh``: the repository or the installed package."""
    candidates = [root, os.environ.get("LCA_ROOT"), PACKAGE, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))]
    for c in candidates:
        if c and os.path.isfile(os.path.join(c, "bin", "obmd")) and os.path.isdir(os.path.join(c, "data", "mosh")):
            return os.path.abspath(c)
    raise FileNotFoundError("cannot find the LCA installation (bin/obmd, data/mosh): build with `make install`, set LCA_ROOT or install the package with `pip install .`")


class DriverError(RuntimeError):
    """The driver exited with a non-zero status; the message holds its [Error] line (argument errors exit with 2)."""


class Runner:
    def __init__(self, root=None, workdir=None, threads=None, cache=None):
        self.root = find_root(root)
        self._tmp = None
        if workdir is None:
            self._tmp = tempfile.TemporaryDirectory(prefix="lca_run_")
            workdir = self._tmp.name
        self.workdir = os.path.abspath(workdir)
        self.bindir = os.path.join(self.workdir, "bin")
        os.makedirs(self.bindir, exist_ok=True)
        os.makedirs(os.path.join(self.workdir, "results"), exist_ok=True)
        self.cache = os.path.abspath(cache or os.path.join(self.workdir, "cache"))
        self.threads = threads

    def _run(self, driver, args, cwd=None):
        env = dict(os.environ)
        env["LCA_MOSH_DIR"] = os.path.join(self.root, "data", "mosh")
        env["LCA_CACHE_DIR"] = self.cache
        env["LCA_RESULTS_DIR"] = os.path.join(self.workdir, "results")
        if self.threads:
            env["OMP_NUM_THREADS"] = str(self.threads)
        cmd = [os.path.join(self.root, "bin", driver)] + [str(a) for a in args]
        p = subprocess.run(cmd, cwd=cwd or self.bindir, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        if p.returncode != 0:
            err = [l for l in p.stdout.splitlines() if l.startswith("[Error]")]
            raise DriverError("%s exited with status %d: %s" % (driver, p.returncode, "; ".join(err) or p.stdout[-500:]))
        return p.stdout

    @staticmethod
    def _options(a, b, qmax, correlations, layout="tree", meanfield=None, quanta=None, cm=False, **grid):
        opts = []
        opts.append("layout=%s" % layout)
        if a is not None:
            opts.append("a=%r" % float(a))
        if b is not None:
            opts.append("b=%r" % float(b))
        if qmax is not None:
            opts.append("qmax=%d" % qmax)
        if correlations is not None:
            opts.append("correlations=%s" % (correlations if isinstance(correlations, str) else ",".join(correlations)))
        if meanfield is not None:
            opts.append("meanfield=%s" % meanfield)
        if quanta is not None:
            opts.append("quanta=%d" % quanta)
        if cm:
            opts.append("cm=yes")
        opts += ["%s=%r" % (name, float(value)) for name, value in grid.items() if value is not None]
        return opts

    @staticmethod
    def _selection(selection, layout):
        if lio.selection_tag(selection) and layout != "tree":
            raise ValueError("a selection of pair states needs layout='tree'")
        return ["%s=%d" % item for item in sorted((selection or {}).items())]

    def obmd(self, A, Z, name, central="hardcore", a=None, b=None, qmax=None, correlations=None, outdir=None, layout="tree", kmax=None, kstep=None, selection=None, shells=None, meanfield=None, quanta=None, cm=False):
        """Run ``obmd A Z name all iso <central> <outdir> [options]`` and return {channel: Distribution}.

        ``central`` is ``"hardcore"`` or ``"vmc"``; the other options default to the driver defaults
        (a=45, b=25, qmax=18, all correlations). ``layout="legacy"`` writes the old file names instead of one directory per run (see include/output_layout.h).
        ``kmax``, ``kstep``: the momentum grid (default 4.9 and 0.1 fm^-1).
        ``meanfield``: "ho" (default) or "ws" (Woods-Saxon; "wsfit": potential fitted with correlations; also in ``obdens``, ``obwd``, ``kinenergy``), ``quanta``: size of its expansion.
        ``selection``: only these pair states, e.g. ``{"lA": 0, "lB": 0, "S": 1}`` (keys nA, lA, nB, lB, S, T; needs ``layout="tree"``).
        ``shells``: "yes" or "pairs", also write the split by pairs of shells (into the run directory below ``outdir``; ``read_shell_table``, ``read_shell_columns``)."""
        outdir = os.path.abspath(outdir or os.path.join(self.workdir, "out", "obmd_%s_%s" % (name, central)))
        os.makedirs(outdir, exist_ok=True)
        self._run("obmd", [A, Z, name, "all", "iso", central, outdir] + self._options(a, b, qmax, correlations, layout, meanfield, quanta, cm, kmax=kmax, kstep=kstep) + self._selection(selection, layout) + (["shells=" + shells] if shells else []))
        if layout == "tree":
            outdir = lio.find_run(outdir, name, lio.make_tag(central, a, b, correlations, kmax, kstep, meanfield=meanfield, quanta=quanta, cm=cm))
        return lio.load_channels(outdir, "dens", name, selection)

    def obdens(self, A, Z, name, central="hardcore", a=None, b=None, correlations=None, rmax=None, rstep=None, selection=None, meanfield=None, quanta=None, cm=False, charge=False):
        """Run ``obdens A Z name <central> <outdir> [options]`` and return {channel: Density}. ``rmax``, ``rstep``: the radii (default 15 and 0.1 fm). ``selection`` as in ``obmd``;
        ``cm``: remove the motion of the centre of mass (also in ``obmd`` and ``kinenergy``); ``charge``: also the channel "charge", the charge density."""
        outdir = os.path.join(self.workdir, "out", "obdens_%s_%s" % (name, central))
        os.makedirs(outdir, exist_ok=True)
        self._run("obdens", [A, Z, name, central, outdir] + self._options(a, b, None, correlations, "tree", meanfield, quanta, cm, rmax=rmax, rstep=rstep) + self._selection(selection, "tree") + (["charge=yes"] if charge else []))
        return lio.load_channels(lio.find_run(outdir, name, lio.make_tag(central, a, b, correlations, None, None, rmax, rstep, meanfield=meanfield, quanta=quanta, cm=cm)), "obdens", name, selection)

    def spectral(self, A, Z, name, central="hardcore", a=None, b=None, correlations=None, kmax=None, kstep=None, Emax=None, Estep=None, energies=None, pke=False, outdir=None, cm=False, meanfield=None, quanta=None):
        """Run ``spectral A Z name <central> <outdir> [options]`` and return {"p", "n"}: ``SpectralFunction``. ``energies``: a dict or a file, see ``Nucleus.hole_energies``.
        ``pke``: also write the tables for event generators, ``spectral_pke.p.dat`` and ``spectral_pke.n.dat``, into the run directory below ``outdir`` (``read_pke``). ``cm``: remove the motion of the centre of mass.
        ``meanfield``, ``quanta`` as in ``obmd``."""
        outdir = os.path.abspath(outdir or os.path.join(self.workdir, "out", "spectral_%s_%s" % (name, central)))
        os.makedirs(outdir, exist_ok=True)
        options = self._options(a, b, None, correlations, meanfield=meanfield, quanta=quanta, cm=cm, kmax=kmax, kstep=kstep, Emax=Emax, Estep=Estep) + (["pke=yes"] if pke else [])
        if energies is not None:
            file = os.path.join(outdir, "energies_%s.txt" % name)
            text = lio.energies_text(energies)
            with open(file, "w") as f:
                f.write(text)
            options.append("energies=" + file)
        self._run("spectral", [A, Z, name, central, outdir] + options)
        rundir = lio.find_run(outdir, name, lio.make_tag(central, a, b, correlations, kmax, kstep, meanfield=meanfield, quanta=quanta, cm=cm))
        files = {species: os.path.join(rundir, "spectral.%s.dat" % species) for species, number in (("p", Z), ("n", A - Z)) if number > 0}
        return {species: lio.read_spectral(file) for species, file in files.items()}

    def obwd(self, A, Z, name, central="hardcore", a=None, b=None, qmax=None, correlations=None, layout="tree", kmax=None, kstep=None, rmax=None, rstep=None, selection=None, meanfield=None, quanta=None, cm=False):
        """Run ``obwd A Z name <central> [options]`` (writes into the sandbox bin/) and return {channel: Wigner}.
        ``kmax``, ``kstep``, ``rmax``, ``rstep``: the grids (fm^-1, fm; default as in the driver). ``selection`` as in ``obmd``; ``cm``: remove the motion of the centre of mass."""
        outdir = os.path.join(self.workdir, "out", "obwd_%s_%s" % (name, central))
        os.makedirs(outdir, exist_ok=True)
        # obwd writes to its working directory: use a separate bin dir per run so that runs do not mix
        rundir = os.path.join(outdir, "bin")
        os.makedirs(rundir, exist_ok=True)
        self._run("obwd", [A, Z, name, central] + self._options(a, b, qmax, correlations, layout, meanfield, quanta, cm, kmax=kmax, kstep=kstep, rmax=rmax, rstep=rstep) + self._selection(selection, layout), cwd=rundir)
        if layout == "tree":
            rundir = lio.find_run(rundir, name, lio.make_tag(central, a, b, correlations, kmax, kstep, rmax, rstep, meanfield=meanfield, quanta=quanta, cm=cm))
        return lio.load_channels(rundir, "wigner", name, selection)

    def normob_iso(self, nuclei, central="hardcore"):
        """Run ``normob_iso <nuclei> <central>`` (the first `nuclei` rows of the standard list, 1-19) and return the
        norm table {(A, Z): {pp, nn, np_p, np_n, p, n, total}}."""
        self._run("normob_iso", [nuclei, central])
        fn = "norms.dat" if central in ("hardcore", "hard", "1") else "norms_VMC.dat"
        return lio.read_norms(os.path.join(self.workdir, "results", fn))

    def rms_calc(self, nuclei, variants="lca3", cm=False):
        """Run ``rms_calc <nuclei>`` (first `nuclei` entries of 4He 9Be 12C 16O 27Al 40Ca 48Ca 56Fe 108Ag 197Au 208Pb, 1-11) and
        return {(label, A, Z): {column: rms in fm}}, see ``lca.read_rms``. Takes under a second for the light nuclei.
        ``variants`` is ``"lca3"`` (default: the definition) or ``"all"`` (also the LCA1 and LCA2 normalisations).
        ``cm``: radii relative to the centre of mass of the nucleus."""
        self._run("rms_calc", [nuclei, "variants=" + variants] + (["cm=yes"] if cm else []))
        return lio.read_rms(os.path.join(self.bindir, "rms4_cm.txt" if cm else "rms4.txt"))

    def rms_iso(self, nuclei, cm=False):
        """Run ``rms_iso <nuclei>``, the check of the radii of the first `nuclei` entries of the list of ``rms_calc`` (standard parameters, hard core) against stored values, and return
        {(A, Z): {"IPM", "LCA", "passed"}}, see ``lca.parse_rms_check``; with ``cm`` also "IPM_cm" and "LCA_cm", the radii relative to the centre of mass."""
        return lio.parse_rms_check(self._run("rms_iso", [nuclei] + (["cm=yes"] if cm else [])))

    def kinenergy(self, A, Z, name, central="hardcore", a=None, b=None, correlations=None, outdir=None, layout="tree", meanfield=None, quanta=None, cm=False):
        """Run ``kinenergy A Z name <central> <outdir> [options]`` and return a ``KinEnergy`` (kinetic energy per nucleon in MeV per
        isospin channel: ``kin["all"]["T_LCA"]``). There is no ``qmax`` (the momentum integral is analytic)."""
        outdir = os.path.abspath(outdir or os.path.join(self.workdir, "out", "kinenergy_%s_%s" % (name, central)))
        os.makedirs(outdir, exist_ok=True)
        self._run("kinenergy", [A, Z, name, central, outdir] + self._options(a, b, None, correlations, layout, meanfield, quanta, cm))
        if layout == "tree":
            return lio.read_kinenergy(os.path.join(lio.find_run(outdir, name, lio.make_tag(central, a, b, correlations, meanfield=meanfield, quanta=quanta, cm=cm)), "kinenergy.dat"))
        files = [f for f in os.listdir(outdir) if f.startswith("kinenergy_iso.%s." % name) and f.endswith(".dat")]
        if len(files) != 1:
            raise DriverError("kinenergy: expected one output file in %s, found %s" % (outdir, files))
        return lio.read_kinenergy(os.path.join(outdir, files[0]))

    def tbmd_td(self, A, Z, name, central="hardcore", **options):
        """Run ``tbmd_td A Z name central=<central> [options]`` (e.g. ``kmax=3, Kmax=2, angles="0,30"``; ``parts``, ``correlations``, ...); return
        {"pp", "nn", "np": PairDistribution}. Not normalised: use ``PairDistribution.normalise``; ``lca.add_pairs(d.values())`` gives all pairs."""
        return self._pair_driver("tbmd_td", A, Z, name, central, options)

    def tbmd_rel(self, A, Z, name, central="hardcore", **options):
        """Run ``tbmd_rel A Z name central=<central> [options]``: n2(k), as ``tbmd_td`` (``P`` is None, arrays [index of k])."""
        return self._pair_driver("tbmd_rel", A, Z, name, central, options)

    def _pair_driver(self, driver, A, Z, name, central, options):
        rundir = tempfile.mkdtemp(prefix="tbmd_", dir=self.workdir)
        self._run(driver, [A, Z, name, "central=%s" % central] + ["%s=%s" % item for item in options.items()], cwd=rundir)
        files = [lio.read_pair_distribution(os.path.join(rundir, f)) for f in os.listdir(rundir) if f.startswith("dens_")]
        return {d.pairs: d for d in files}

    def pairs(self, A, Z):
        """Run ``pairs A Z`` and return {(T1, T2): Pairs} for the four tables (pp (1, 1), nn (-1, -1), np (-1, 1) and all (0, 0))."""
        self._run("pairs", [A, Z])
        res = {}
        rdir = os.path.join(self.workdir, "results")
        for fn in sorted(os.listdir(rdir)):
            if fn.startswith("Pairs.%d.%d." % (A, Z)):
                p = lio.read_pairs(os.path.join(rdir, fn))
                res[(p.T1, p.T2)] = p
        return res

    def close(self):
        if self._tmp is not None:
            self._tmp.cleanup()
            self._tmp = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def run_obmd(A, Z, name, central="hardcore", **kw):
    """One-shot ``Runner.obmd`` in a temporary directory; results are fully loaded before cleanup."""
    threads = kw.pop("threads", None)
    with Runner(threads=threads) as r:
        return r.obmd(A, Z, name, central, **kw)


def run_obwd(A, Z, name, central="hardcore", **kw):
    threads = kw.pop("threads", None)
    with Runner(threads=threads) as r:
        return r.obwd(A, Z, name, central, **kw)
