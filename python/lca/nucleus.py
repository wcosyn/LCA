"""Calculations in the Python process, through the compiled module ``lca._core`` (built with ``cmake -DNMD_PYTHON=ON``).

The same calculations as the drivers ``radius``, ``kinenergy``, ``obmd`` and ``obwd``, without files: the results have full precision and
the types of the readers (``Distribution``, ``Wigner``, ``KinEnergy``)."""
import os

from . import io as lio

try:
    from . import _core
except ImportError as e:   # not built, or built for another Python version
    _core = None
    _import_error = e


def available():
    """True if the compiled module can be used."""
    return _core is not None


class Nucleus:
    """A nucleus with mass number ``A`` and proton number ``Z``. The pair data are kept, so several calculations share them.

    ``name`` is only a label. ``threads`` is the number of OpenMP threads (default: ``OMP_NUM_THREADS`` or all cores). ``cache`` is the directory
    for new Moshinsky brackets (default as for the drivers: ``LCA_CACHE_DIR`` or ``~/.cache/lca/mosh``).

    All methods take the settings of the drivers: ``central`` (``"hardcore"`` or ``"vmc"``), ``correlations`` (``"all"`` or some of
    ``central``, ``tensor``, ``spinisospin``, as text or list), ``a`` and ``b`` (MeV; hbar omega = a A^(-1/3) - b A^(-2/3)); ``obmd`` and
    ``obwd`` also ``qmax`` and the grids. Wrong values raise ``ValueError``.

    One calculation runs at a time, other Python threads can continue meanwhile. With ``multiprocessing`` use the start method ``spawn`` or
    ``forkserver``: OpenMP does not work in a process forked after a calculation."""

    def __init__(self, A, Z, name=None, threads=None, cache=None):
        if _core is None:
            raise ImportError("the compiled module lca._core is missing or was built for another Python version: build with "
                              "`cmake -DNMD_PYTHON=ON ..`, `make install` (%s)" % _import_error)
        self.A, self.Z = int(A), int(Z)
        self.name = name or "A%d_Z%d" % (self.A, self.Z)
        self.threads = int(threads or 0)
        self._nucleus = _core.Nucleus(self.A, self.Z, os.environ.get("LCA_MOSH_DIR") or _core.MOSH_DIR,
                                      os.path.abspath(cache) if cache else _core.default_cache_dir())

    @staticmethod
    def _settings(central="hardcore", correlations="all", a=45., b=25., qmax=18, kmax=4.9, kstep=0.1, rmax=None, rstep=None):
        if not isinstance(correlations, str):
            correlations = ",".join(correlations)
        s = _core.Settings(central, correlations, a, b, qmax)
        for name, value in (("rmax", rmax), ("rstep", rstep)):
            if value is not None and not value > 0:
                raise ValueError("%s must be positive (None: default)" % name)
        s.set_grid(kmax, kstep, rmax or 0., rstep or 0.)
        return s

    def _header(self, s, norms=None):
        """The information that the readers take from the header of a file."""
        params = {"A": self.A, "Z": self.Z, "qmax": s.qmax}
        prov = {"command": "lca.Nucleus (Python)", "A": str(self.A), "Z": str(self.Z), "name": self.name,
                "central correlation function": "hardcore" if s.hard else "vmc",
                "correlations": ",".join(c for c in ("central", "tensor", "spinisospin") if getattr(s, c)) or "none",
                "a": "%g" % s.a, "b": "%g" % s.b, "qmax": str(s.qmax), "code": _core.version()}
        return {"norms": norms or {}, "provenance": prov, "params": params, "timestamp": None}

    def _meta(self, s, channel=None):
        meta = {"name": self.name, "A": self.A, "Z": self.Z, "tag": s.tag(), "hard": s.hard, "central": s.central, "tensor": s.tensor,
                "spinisospin": s.spinisospin, "a": s.a, "b": s.b, "qmax": s.qmax, "nu": s.nu(self.A)}
        meta.update(lio.parse_tag(s.tag()))   # also the grids
        if channel:
            meta["channel"] = channel
        return meta

    def _norms(self, s):
        return {part: dict(zip(lio.NORM_NAMES, values)) for part, values in self._nucleus.norms(s, self.threads).items()}

    def norms(self, central="hardcore", correlations="all", a=45., b=25.):
        """Norms of the correlated state: {"mf", "corr", "total"} -> {pp, nn, np_p, np_n, p, n, total} (total = mf + corr).
        As in the file headers ``p`` and ``n`` are parts of the norm per nucleon (p + n = total); ``norms.dat`` has them times A/Z and A/N."""
        return self._norms(self._settings(central, correlations, a, b))

    def radius(self, central="hardcore", correlations="all", a=45., b=25.):
        """Root-mean-square radii in fm: {"all", "p", "n"} -> {"IPM", "LCA3"}. IPM = mean field; LCA3 = with correlations, every isospin
        channel divided by its own norm (the definition)."""
        radii = self._nucleus.radii(self._settings(central, correlations, a, b), self.threads)
        return {species: {"IPM": r[0], "LCA3": r[1]} for species, r in radii.items()}

    def kinenergy(self, central="hardcore", correlations="all", a=45., b=25.):
        """Kinetic energy in MeV as a ``KinEnergy``: ``kin["all"]["T_LCA"]``."""
        s = self._settings(central, correlations, a, b)
        rows = self._nucleus.kinenergy(s, self.threads)
        return lio.KinEnergy({ch: dict(zip(lio.KIN_COLUMNS, r)) for ch, r in zip(lio.KIN_CHANNELS, rows)}, self._header(s), self._meta(s))

    @staticmethod
    def _selection(selection):
        """The numbers nA, lA, nB, lB, S, T (-1: all)."""
        lio.selection_tag(selection)  # checks the names
        numbers = [int((selection or {}).get(key, -1)) for key in lio.SELECTION_KEYS]
        if max(numbers[4:]) > 1:
            raise ValueError("S and T are 0 or 1")
        return numbers

    def _distributions(self, result, s, selection, make):
        header = self._header(s, self._norms(s)["total"])
        tag = lio.selection_tag(selection)
        if tag:
            header["provenance"]["selection"] = tag[1:].replace("_", " ")
        return {ch: make(dict(zip(lio.COLUMNS, columns)), header, dict(self._meta(s, ch), selection=tag)) for ch, columns in zip(lio.CHANNELS, result["values"])}

    def obmd(self, central="hardcore", correlations="all", a=45., b=25., qmax=18, kmax=4.9, kstep=0.1, selection=None):
        """One-body momentum distributions, {channel: Distribution}, for k from 0 to ``kmax`` in steps of ``kstep`` (fm^-1, kmax <= 20).
        ``selection``: only these pair states, e.g. ``{"lA": 0, "lB": 0, "S": 1}`` (keys nA, lA of the bra, nB, lB of the ket, S, T; before the
        correlation operator acts). The norms stay those of all states. ``qmax`` has no effect here, it is kept for scripts."""
        s = self._settings(central, correlations, a, b, qmax, kmax, kstep)
        result = self._nucleus.obmd(s, self.threads, self._selection(selection))
        return self._distributions(result, s, selection, lambda cols, header, meta: lio.Distribution(result["k"], cols, header, meta))

    def obwd(self, central="hardcore", correlations="all", a=45., b=25., qmax=18, kmax=4.9, kstep=0.1, rmax=None, rstep=None, selection=None):
        """Wigner distributions, {channel: Wigner}, for k from 0 to ``kmax`` in steps of ``kstep`` (fm^-1, kmax <= 20) and r from 0 to ``rmax`` in
        steps of ``rstep`` (fm, rmax <= 20; default: 50 points, steps of 2.5 A^(1/3)/50). ``selection`` as in ``obmd``, ``qmax`` has no effect."""
        s = self._settings(central, correlations, a, b, qmax, kmax, kstep, rmax, rstep)
        result = self._nucleus.obwd(s, self.threads, self._selection(selection))
        return self._distributions(result, s, selection, lambda cols, header, meta: lio.Wigner(result["k"], result["r"], cols, header, meta))

    def __repr__(self):
        return "Nucleus(A=%d, Z=%d, name=%r)" % (self.A, self.Z, self.name)
