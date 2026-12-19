"""Run the LCA drivers from Python.

The drivers must be started from a directory in which ``../data/mosh`` resolves and they cache Moshinsky brackets
there. ``Runner`` therefore works in a sandbox: ``<workdir>/bin`` as the working directory and
``<workdir>/data`` -> the repository's ``data`` (symlink, so the cache is shared), results in ``<workdir>/out``.
Nothing is written into the repository tree except new Moshinsky files in ``data/mosh``.

The repository is found through the ``LCA_ROOT`` environment variable or relative to this file
(``python/lca/run.py`` -> repository root). The code must be built and installed (``make install``).
"""
import os
import subprocess
import tempfile

from . import io as lio


def find_root(root=None):
    """Repository root containing ``bin/obmd`` and ``data/mosh``."""
    candidates = [root, os.environ.get("LCA_ROOT"), os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))]
    for c in candidates:
        if c and os.path.isfile(os.path.join(c, "bin", "obmd")) and os.path.isdir(os.path.join(c, "data", "mosh")):
            return os.path.abspath(c)
    raise FileNotFoundError("cannot find the LCA installation (bin/obmd, data/mosh): build with `make install` or set LCA_ROOT")


class DriverError(RuntimeError):
    """The driver exited with a non-zero status; the message holds its [Error] line (argument errors exit with 2)."""


class Runner:
    def __init__(self, root=None, workdir=None, threads=None):
        self.root = find_root(root)
        self._tmp = None
        if workdir is None:
            self._tmp = tempfile.TemporaryDirectory(prefix="lca_run_")
            workdir = self._tmp.name
        self.workdir = os.path.abspath(workdir)
        self.bindir = os.path.join(self.workdir, "bin")
        os.makedirs(self.bindir, exist_ok=True)
        os.makedirs(os.path.join(self.workdir, "results"), exist_ok=True)
        link = os.path.join(self.workdir, "data")
        if not os.path.exists(link):
            os.symlink(os.path.join(self.root, "data"), link)
        self.threads = threads

    def _run(self, driver, args, cwd=None):
        env = dict(os.environ)
        if self.threads:
            env["OMP_NUM_THREADS"] = str(self.threads)
        cmd = [os.path.join(self.root, "bin", driver)] + [str(a) for a in args]
        p = subprocess.run(cmd, cwd=cwd or self.bindir, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        if p.returncode != 0:
            err = [l for l in p.stdout.splitlines() if l.startswith("[Error]")]
            raise DriverError("%s exited with status %d: %s" % (driver, p.returncode, "; ".join(err) or p.stdout[-500:]))
        return p.stdout

    @staticmethod
    def _options(a, b, qmax, correlations):
        opts = []
        if a is not None:
            opts.append("a=%r" % float(a))
        if b is not None:
            opts.append("b=%r" % float(b))
        if qmax is not None:
            opts.append("qmax=%d" % qmax)
        if correlations is not None:
            opts.append("correlations=%s" % (correlations if isinstance(correlations, str) else ",".join(correlations)))
        return opts

    def obmd(self, A, Z, name, central="hardcore", a=None, b=None, qmax=None, correlations=None, outdir=None):
        """Run ``obmd A Z name all iso <central> <outdir> [options]`` and return {channel: Distribution}.

        ``central`` is ``"hardcore"`` or ``"vmc"``; the other options default to the driver defaults
        (a=45, b=25, qmax=10, all correlations)."""
        outdir = os.path.abspath(outdir or os.path.join(self.workdir, "out", "obmd_%s_%s" % (name, central)))
        os.makedirs(outdir, exist_ok=True)
        self._run("obmd", [A, Z, name, "all", "iso", central, outdir] + self._options(a, b, qmax, correlations))
        return lio.load_channels(outdir, "dens", name)

    def obwd(self, A, Z, name, central="hardcore", a=None, b=None, qmax=None, correlations=None):
        """Run ``obwd A Z name <central> [options]`` (writes into the sandbox bin/) and return {channel: Wigner}."""
        outdir = os.path.join(self.workdir, "out", "obwd_%s_%s" % (name, central))
        os.makedirs(outdir, exist_ok=True)
        # obwd writes to its working directory: use a separate bin dir per run so that runs do not mix
        rundir = os.path.join(outdir, "bin")
        os.makedirs(rundir, exist_ok=True)
        link = os.path.join(outdir, "data")
        if not os.path.exists(link):
            os.symlink(os.path.join(self.root, "data"), link)
        self._run("obwd", [A, Z, name, central] + self._options(a, b, qmax, correlations), cwd=rundir)
        return lio.load_channels(rundir, "wigner", name)

    def normob_iso(self, nuclei, central="hardcore"):
        """Run ``normob_iso <nuclei> <central>`` (the first `nuclei` rows of the standard list, 1-19) and return the
        norm table {(A, Z): {pp, nn, np_p, np_n, p, n, total}}."""
        self._run("normob_iso", [nuclei, central])
        fn = "norms.dat" if central in ("hardcore", "hard", "1") else "norms_VMC.dat"
        return lio.read_norms(os.path.join(self.workdir, "results", fn))

    def rms_calc(self, nuclei):
        """Run ``rms_calc <nuclei>`` (first `nuclei` entries of 4He 9Be 12C 16O 27Al 40Ca 48Ca 56Fe 108Ag 197Au 208Pb, 1-11) and
        return {(label, A, Z): {column: rms in fm}}, see ``lca.read_rms``. Takes under a second for the light nuclei."""
        self._run("rms_calc", [nuclei])
        return lio.read_rms(os.path.join(self.bindir, "rms4.txt"))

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
