"""Calculations in the Python process, through the compiled module ``lca._core`` (built with ``cmake -DNMD_PYTHON=ON``).

The same calculations as the drivers ``radius``, ``kinenergy``, ``obmd``, ``obdens``, ``obwd``, ``tbmd_rel``, ``tbmd_td`` and ``spectral``, without files: the results have
full precision and the types of the readers (``Distribution``, ``Density``, ``Wigner``, ``KinEnergy``, ``PairDistribution``, ``SpectralFunction``)."""
import os

import numpy as np

from . import io as lio
from .run import PACKAGE

try:
    from . import _core
except ImportError as e:   # not built, or built for another Python version
    _core = None
    _import_error = e

_MOSH = os.path.join(PACKAGE, "data", "mosh")   # brackets of the installed package; in the repository they are in _core.MOSH_DIR


def available():
    """True if the compiled module can be used."""
    return _core is not None


def correlation_functions(r, central="hardcore"):
    """The correlation functions at the distances ``r`` = |r1 - r2| [fm] between two nucleons, as a dictionary of arrays.

    The correlation operator is 1 + ``central`` + ``tensor`` S12 (tau1.tau2) + ``spinisospin`` (sigma1.sigma2)(tau1.tau2), so ``central`` is
    -g_c and goes to -1 for a hard core. ``central="hardcore"`` or ``"vmc"`` selects the central function; the other two are the same for both."""
    if not available():
        raise ImportError("lca._core is not available (%s)" % _import_error)
    r = np.asarray(r, dtype=float)
    values = _core.correlation_functions(r.ravel(), central)
    return {name: v.reshape(r.shape) for name, v in zip(("central", "tensor", "spinisospin"), values)}


# how cm=True treats the densities and momentum distributions with a Woods-Saxon mean field (text of the provenance, as src/driver_steps.cpp)
DENSITY_AT_REST = "exactly from the mean field, approximately from the correlated part (oscillator with the same radius)"

# the same for the spectral function
SHELLS_AT_REST = "approximately, numbers of pairs and corrections from the oscillator with the same radius, sum as obmd"
PARTS_AT_REST = "approximately, strengths of the shells and correlated parts from the oscillator with the same radius, sum as obmd"


class Nucleus:
    """A nucleus with mass number ``A`` and proton number ``Z``. The pair data are kept, so several calculations share them.

    ``name`` is only a label. ``threads`` is the number of OpenMP threads (default: ``OMP_NUM_THREADS`` or all cores). ``cache`` is the directory
    for new Moshinsky brackets (default as for the drivers: ``LCA_CACHE_DIR`` or ``~/.cache/lca/mosh``).

    All methods take the settings of the drivers: ``central`` (``"hardcore"`` or ``"vmc"``), ``correlations`` (``"all"``, ``"none"`` = the mean
    field, normalised, or some of ``central``, ``tensor``, ``spinisospin``, as text or list), ``a`` and ``b`` (MeV; hbar omega = a A^(-1/3) - b A^(-2/3)); ``obmd`` and
    ``obwd`` also ``qmax`` and the grids. Wrong values raise ``ValueError``.

    ``meanfield="ws"``: the nucleons are in the shells of a Woods-Saxon potential instead of an oscillator; ``a`` and ``b`` then only choose the
    oscillator functions of the expansion (up to ``quanta`` oscillator quanta, default: those of the last shell + 10) and hardly matter. Not available
    with it: ``obmd_shells`` with a selection of pair states. The parameters of the potential are those of arXiv:0709.3525, fitted to spectra
    without correlations; ``potential`` replaces some of them, e.g. ``{"V": 50., "radius": 1.25, "offset": 0.1}`` (depth V + V_surface A^(-1/3) in
    MeV, isospin strength kappa, R = radius A^(1/3) + offset and diffuseness a in fm, spin-orbit strength lambda_ and radius_so); only with ``"ws"``.
    ``meanfield="wsfit"``: parameters fitted to measured charge densities and separation energies with all correlations and ``cm=True``, different for
    the two central correlation functions. What is said about ``"ws"`` holds for it too, except for ``potential``.

    ``cm=True`` removes the motion of the centre of mass of the nucleus from ``radius``, ``kinenergy``, ``obmd``, ``obdens``, ``charge``, ``spectral``
    and ``tbmd_td`` (exact for the oscillator; with ``meanfield="ws"`` ``spectral`` approximately, its integral over E is ``obmd``; ``radius`` and ``kinenergy`` with the second moments of the centre of
    mass in the mean field, ``obmd``, ``obdens`` and ``charge`` exact for the mean field and approximate for the correlated part, for A >= 3, ``tbmd_td`` approximately: the
    correction of the oscillator with the same radius; a selection of pair states in ``obmd`` and ``obdens`` and the parts of ``obmd_shells`` approximately,
    their sums are ``obmd`` and ``obdens``; ``obwd`` as ``obmd``: exact for the mean field, approximate for the correlated part and for
    selections; ``obwd``, ``tbmd_td`` and ``obmd_shells`` need A >= 3; ``tbmd_rel`` does not depend on it).

    One calculation runs at a time, other Python threads can continue meanwhile. With ``multiprocessing`` use the start method ``spawn`` or
    ``forkserver``: OpenMP does not work in a process forked after a calculation."""

    def __init__(self, A, Z, name=None, threads=None, cache=None, meanfield="ho", quanta=None, cm=False, potential=None):
        if _core is None:
            raise ImportError("the compiled module lca._core is missing or was built for another Python version: build with "
                              "`cmake -DNMD_PYTHON=ON ..`, `make install`, or install the package with `pip install .` (%s)" % _import_error)
        self.A, self.Z = int(A), int(Z)
        self.name = name or "A%d_Z%d" % (self.A, self.Z)
        self.threads = int(threads or 0)
        self.meanfield, self.quanta, self.cm = meanfield, int(quanta or 0), bool(cm)
        self._potential = dict(potential) if potential else None
        self._settings()  # checks the mean field
        self._nucleus = _core.Nucleus(self.A, self.Z, os.environ.get("LCA_MOSH_DIR") or (_MOSH if os.path.isdir(_MOSH) else _core.MOSH_DIR),
                                      os.path.abspath(cache) if cache else _core.default_cache_dir())

    def _settings(self, central="hardcore", correlations="all", a=45., b=25., qmax=18, kmax=4.9, kstep=0.1, rmax=None, rstep=None):
        if not isinstance(correlations, str):
            correlations = ",".join(correlations)
        s = _core.Settings(central, correlations, a, b, qmax)
        for name, value in (("rmax", rmax), ("rstep", rstep)):
            if value is not None and not value > 0:
                raise ValueError("%s must be positive (None: default)" % name)
        s.set_grid(kmax, kstep, rmax or 0., rstep or 0.)
        s.set_mean_field(self.meanfield, self.quanta)
        if self._potential is not None:
            if self.meanfield != "ws":
                raise ValueError('potential= needs meanfield="ws"')
            values = s.woods_saxon()   # the default ones
            unknown = sorted(set(self._potential) - set(values))
            if unknown:
                raise ValueError("unknown parameter of the potential: %s (known: %s)" % (", ".join(unknown), ", ".join(sorted(values))))
            values.update(self._potential)
            s.set_potential(**values)
        s.cm = self.cm
        return s

    def _header(self, s, norms=None, centre="approximately, correction of the oscillator with the same radius"):
        """The information that the readers take from the header of a file."""
        params = {"A": self.A, "Z": self.Z, "qmax": s.qmax}
        prov = {"command": "lca.Nucleus (Python)", "A": str(self.A), "Z": str(self.Z), "name": self.name,
                "central correlation function": "hardcore" if s.hard else "vmc",
                "correlations": ",".join(c for c in ("central", "tensor", "spinisospin") if getattr(s, c)) or "none",
                "a": "%g" % s.a, "b": "%g" % s.b, "code": _core.version()}
        if self.meanfield != "ho":
            prov["mean field"] = "Woods-Saxon" + (", fitted with correlations" if self.meanfield == "wsfit" else ", own parameters" if self._potential else "")
        if self.cm:
            prov["centre of mass"] = "motion of the nucleus removed" + ("" if self.meanfield == "ho" else " " + centre)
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

    def shell_energies(self, a=45., b=25., central="hardcore"):
        """Energies in MeV of the shells in the Woods-Saxon potential: {"p", "n"} -> {shell: energy}; empty for the oscillator. ``central`` matters for ``meanfield="wsfit"`` only."""
        return self._nucleus.shell_energies(self._settings(central, a=a, b=b))

    def norms(self, central="hardcore", correlations="all", a=45., b=25.):
        """Norms of the correlated state: {"mf", "corr", "total"} -> {pp, nn, np_p, np_n, p, n, total} (total = mf + corr).
        As in the file headers ``p`` and ``n`` are parts of the norm per nucleon (p + n = total); ``norms.dat`` has them times A/Z and A/N."""
        return self._norms(self._settings(central, correlations, a, b))

    def radius(self, central="hardcore", correlations="all", a=45., b=25.):
        """Root-mean-square radii in fm: {"all", "p", "n"} -> {"IPM", "LCA3"}. IPM = mean field; LCA3 = with correlations, every isospin
        channel divided by its own norm (the definition). With ``cm=True`` relative to the centre of mass."""
        radii = self._nucleus.radii(self._settings(central, correlations, a, b), self.threads)
        return {species: {"IPM": r[0], "LCA3": r[1]} for species, r in radii.items()}

    def kinenergy(self, central="hardcore", correlations="all", a=45., b=25.):
        """Kinetic energy in MeV as a ``KinEnergy``: ``kin["all"]["T_LCA"]``."""
        s = self._settings(central, correlations, a, b)
        rows = self._nucleus.kinenergy(s, self.threads)
        return lio.KinEnergy({ch: dict(zip(lio.KIN_COLUMNS, r)) for ch, r in zip(lio.KIN_CHANNELS, rows)},
                             self._header(s, centre="with the second moments of the centre of mass in the mean field"), self._meta(s))

    @staticmethod
    def _selection(selection):
        """The numbers nA, lA, nB, lB, S, T (-1: all)."""
        lio.selection_tag(selection)  # checks the names
        numbers = [int((selection or {}).get(key, -1)) for key in lio.SELECTION_KEYS]
        if max(numbers[4:]) > 1:
            raise ValueError("S and T are 0 or 1")
        return numbers

    @staticmethod
    def _measured(measured):
        """The selections [S, T] of the measured pair (-1: all), more than one with "each"."""
        measured = measured or {}
        if not set(measured) <= {"S", "T"} or any(v not in (0, 1, "each") for v in measured.values()):
            raise ValueError("measured has S and T of the measured pair, 0, 1 or \"each\"")
        S, T = [(0, 1) if measured.get(key) == "each" else (int(measured.get(key, -1)),) for key in "ST"]
        return [[s, t] for s in S for t in T]

    def _distributions(self, result, s, selection, make, **method):
        tag = lio.selection_tag(selection)
        header = self._header(s, self._norms(s)["total"], **({} if tag else method))
        if tag:
            header["provenance"]["selection"] = tag[1:].replace("_", " ")
        return {ch: make(dict(zip(lio.COLUMNS, columns)), header, dict(self._meta(s, ch), selection=tag)) for ch, columns in zip(lio.CHANNELS, result["values"])}

    def obmd(self, central="hardcore", correlations="all", a=45., b=25., qmax=18, kmax=4.9, kstep=0.1, selection=None):
        """One-body momentum distributions, {channel: Distribution}, for k from 0 to ``kmax`` in steps of ``kstep`` (fm^-1, kmax <= 20).
        ``selection``: only these pair states, e.g. ``{"lA": 0, "lB": 0, "S": 1}`` (keys nA, lA of the bra, nB, lB of the ket, S, T; before the
        correlation operator acts). The norms stay those of all states. ``qmax`` has no effect here, it is kept for scripts."""
        s = self._settings(central, correlations, a, b, qmax, kmax, kstep)
        result = self._nucleus.obmd(s, self.threads, self._selection(selection))
        return self._distributions(result, s, selection, lambda cols, header, meta: lio.Distribution(result["k"], cols, header, meta), centre=DENSITY_AT_REST)

    def obdens(self, central="hardcore", correlations="all", a=45., b=25., r=None, selection=None):
        """Densities rho(r) in fm^-3, {channel: Density}, at the distances ``r`` (fm, ascending, <= 20; default 0 to 15 in steps of 0.1). The integral of r^2 rho(r)
        is the number of nucleons; r is the distance from the centre of the potential, with ``cm=True`` from the centre of mass, as for the radii. ``selection`` as in ``obmd``."""
        s = self._settings(central, correlations, a, b)
        r = np.arange(151) * 0.1 if r is None else np.atleast_1d(np.asarray(r, dtype=float))
        result = self._nucleus.obdens(s, self.threads, self._selection(selection), list(r))
        return self._distributions(result, s, selection, lambda cols, header, meta: lio.Density(result["r"], cols, header, meta), centre=DENSITY_AT_REST)

    def charge(self, central="hardcore", correlations="all", a=45., b=25., r=None):
        """Charge density in e fm^-3 as a ``Density``, ``r`` as in ``obdens``: the densities of protons and neutrons folded with the charge distributions of the
        nucleons (form factors of Kelly, Phys. Rev. C 70, 068202, and the Darwin-Foldy term). int r^2 rho dr = Z. ``meta["charge_radius"]``: rms charge
        radius in fm, {"IPM", "LCA3"}. To compare with electron scattering use ``Nucleus(..., cm=True)``."""
        s = self._settings(central, correlations, a, b)
        r = np.arange(151) * 0.1 if r is None else np.atleast_1d(np.asarray(r, dtype=float))
        result = self._nucleus.charge(s, self.threads, list(r))
        meta = dict(self._meta(s, "charge"), charge_radius=dict(zip(("IPM", "LCA3"), result["radius"])))
        return lio.Density(r, dict(zip(lio.COLUMNS, result["values"])), self._header(s, self._norms(s)["total"], centre=DENSITY_AT_REST), meta)

    def obmd_shells(self, central="hardcore", correlations="all", a=45., b=25., kmax=4.9, kstep=0.1, selection=None, cut=2.):
        """The momentum distribution of ``obmd`` split by pairs of shells (of the two nucleons before the correlation operator), a ``ShellSplit``. All pairs in one
        calculation: less than a second up to A = 48, about 15 s for 208Pb. ``cut`` (fm^-1): the integrals ``high`` are over k > cut; the other arguments as in ``obmd``.
        With ``cm=True`` a pair of shells is the state of the pair without the motion of the nucleus that is closest to these shells, ``numbers`` is the number of such pairs
        (``meanfield="ws"``: of the oscillator with the same radius)."""
        s = self._settings(central, correlations, a, b, 18, kmax, kstep)
        result = self._nucleus.obmd_shells(s, self.threads, self._selection(selection), cut)
        columns = lambda values: dict(zip(("mf",) + lio.COLUMNS[3:], values))
        def part(values, norm, high):
            cols = {"mf": values[0], "corr": values[1:].sum(axis=0), "total": values.sum(axis=0)}
            cols.update(columns(values))
            sums = [dict(columns(x), corr=sum(x[1:]), total=sum(x)) for x in (norm, high)]
            return lio.ShellPart(cols, *sums)
        pairs = {(channel, i, j): part(*rest) for channel, i, j, _, *rest in result["pairs"]}
        numbers = {(channel, i, j): n for channel, i, j, n, *_ in result["pairs"]}
        shells = {species + shell: part(*rest) for species, shell, *rest in result["shells"]}
        header = self._header(s, self._norms(s)["total"], centre=SHELLS_AT_REST)
        return lio.ShellSplit(result["k"], cut, pairs, numbers, shells, header, dict(self._meta(s), selection=lio.selection_tag(selection)))

    def hole_energies(self, energies=None, a=45., b=25.):
        """The energies of the holes of ``spectral`` in MeV: {"separation": {"p", "n"}, "threshold": {"pp", "nn", "np"}, "0s1/2 p": {"mean", "shape"[, "width"]}, ...}, the defaults with the
        changes ``energies`` (a dict of the same form with the values to change, or a file, see ``data/energies``). Shapes: "auto" (Breit-Wigner, the width grows with the energy), "gauss", "bw"
        (both with ``width``, full width at half maximum)."""
        return lio.parse_energies(self._nucleus.hole_energies(self._settings(a=a, b=b), lio.energies_text(energies)))

    def spectral(self, central="hardcore", correlations="all", a=45., b=25., p=None, Emax=600., Estep=1., energies=None):
        """The spectral functions P(p, E), {"p", "n"}: ``SpectralFunction``. ``p``: momenta in fm^-1 (ascending, <= 20; default 0 to 4.9 in steps of 0.1), bins of E of ``Estep`` MeV from 0 to
        ``Emax``; ``energies``: changes of the energies of the holes as in ``hole_energies``, e.g. ``{"0s1/2 p": {"mean": 40.5, "width": 23.5}}``. The sum over E is n(p) for any energies.
        A >= 3."""
        s = self._settings(central, correlations, a, b)
        p = np.arange(50) * 0.1 if p is None else np.atleast_1d(np.asarray(p, dtype=float))
        bins = int(round(Emax / Estep)) if Estep > 0 else 0
        if bins < 1 or abs(bins * Estep - Emax) > 1e-6 * Emax:
            raise ValueError("Emax must be a multiple of Estep")
        result = self._nucleus.spectral(s, self.threads, lio.energies_text(energies), list(p), Estep, bins)
        used, header, functions = lio.parse_energies(result["energies"]), self._header(s, self._norms(s)["total"], centre=PARTS_AT_REST), {}
        for species, other, d in zip("pn", "np", result["species"]):
            if not d:
                continue
            one, two = sum(d["1h"].values()), d["2h"][0] + d["2h"][1]
            columns = {"total": one + two, "1h": one, "2h": two}
            columns.update({"1h[%s]" % shell: values for shell, values in d["1h"].items()})
            columns.update({"2h[%s]" % species: d["2h"][0], "2h[%s]" % other: d["2h"][1]})
            functions[species] = lio.SpectralFunction(p, result["E"], Estep, columns, species, used, header["provenance"], self._meta(s))
        return functions

    def obwd(self, central="hardcore", correlations="all", a=45., b=25., qmax=18, kmax=4.9, kstep=0.1, rmax=None, rstep=None, selection=None):
        """Wigner distributions, {channel: Wigner}, for k from 0 to ``kmax`` in steps of ``kstep`` (fm^-1, kmax <= 20) and r from 0 to ``rmax`` in
        steps of ``rstep`` (fm, rmax <= 20; default: 50 points, steps of 2.5 A^(1/3)/50). ``selection`` as in ``obmd``, ``qmax`` has no effect.
        With ``cm=True`` k and r are the momentum and the position with respect to the centre of mass, the integrals over r and k are those of ``obmd`` and ``obdens``."""
        s = self._settings(central, correlations, a, b, qmax, kmax, kstep, rmax, rstep)
        result = self._nucleus.obwd(s, self.threads, self._selection(selection))
        return self._distributions(result, s, selection, lambda cols, header, meta: lio.Wigner(result["k"], result["r"], cols, header, meta), centre=DENSITY_AT_REST)

    def _pair_distributions(self, s, selection, measured, k, P, Kmax, odd, angles, parts, triplets, terms, separation=None):
        if P is not None and len(np.shape(P)) != 1 or len(np.shape(k)) != 1:
            raise ValueError("k and P are lists of momenta")
        k, P = np.array(k, dtype=float), None if P is None else np.array(P, dtype=float)
        if P is not None and not len(P):
            raise ValueError("no values of P")
        selections = self._measured(measured)
        results = self._nucleus.pairs(s, self.threads, self._selection(selection), selections, k, [] if P is None else P, Kmax, bool(odd), list(angles), 0. if separation is None else separation, parts, triplets, terms)
        provenance = dict(self._header(s)["provenance"], normalised="no")
        if parts != "all":
            provenance["parts"] = parts
        chosen = " ".join("%s=%d" % (key, selection[key]) for key in lio.SELECTION_KEYS if (selection or {}).get(key, -1) >= 0)
        if chosen:
            provenance["selection"] = chosen

        def distributions(result, chosen):
            header = dict(provenance)
            if max(chosen) >= 0:
                header["measured"] = " ".join("m%s=%d" % (key, value) for key, value in zip("ST", chosen) if value >= 0)
            return {pairs: lio.PairDistribution(P, k, d["columns"], pairs, d["integrals"], d["pair_norm"], d["triplets"], "none", dict(header, pairs=pairs))
                    for pairs, d in zip(("pp", "nn", "np"), result)}
        if "each" not in (measured or {}).values():
            return distributions(results[0], selections[0])
        return {tuple(None if x < 0 else x for x in chosen): distributions(result, chosen) for chosen, result in zip(selections, results)}

    def tbmd_rel(self, central="hardcore", correlations="all", a=45., b=25., k=None, parts="all", triplets=True, terms=True, selection=None, measured=None):
        """Relative two-body momentum distribution n2(k) (pairs per k^2 dk, k = |k1 - k2|/2), {"pp", "nn", "np": PairDistribution}.

        ``k``: ascending momenta in fm^-1, any spacing, up to 10 (default 0 to 4.9 in steps of 0.1). ``dist["total"]`` etc. are arrays [index of k], with
        the columns of the driver: ``mf``, ``corr`` (two-body), ``3b``, ``total``, with ``triplets`` ``3b[pp+p]`` ..., with ``terms`` the correlated part
        per correlation function, ``central`` ... ``te/si``. ``parts``: "all", "2b" (without the three-body part) or "3b" (only this part).
        ``selection`` as in ``obmd``, of the correlated pair. ``measured``: only measured pairs with this total spin and isospin, e.g. ``{"S": 1, "T": 0}``;
        in the three-body part they are not those of the correlated pair. The parts S = 0, 1 and T = 0, 1 add up to everything.
        ``{"S": "each", "T": "each"}`` calculates them together, hardly longer than one of them: the result is then {(S, T): {"pp", "nn", "np"}} (``None`` for one that is not selected).

        Not divided by the norms, as the files of the driver: ``dist.normalise("pair")`` or ``("triplet")`` does that with the exact norms;
        ``lca.add_pairs(result.values())`` gives all pairs."""
        s = self._settings(central, correlations, a, b)
        return self._pair_distributions(s, selection, measured, np.arange(50) * 0.1 if k is None else k, None, 0, False, (), parts, triplets, terms)

    def tbmd_td(self, central="hardcore", correlations="all", a=45., b=25., k=None, P=None, Kmax=0, odd=False, angles=(), parts="all", triplets=True, terms=True, selection=None, measured=None, separation=None):
        """Two-body momentum distribution n2(k, P) (pairs per k^2 dk P^2 dP, P = |k1 + k2|), {"pp", "nn", "np": PairDistribution}.

        ``k``, ``P``: ascending momenta in fm^-1, any spacing, up to 20, at most 250000 points (default 0 to 4.95 in steps of 0.05). Arrays [index of P,
        index of k]. ``angles`` (degrees, at most 20): also n2(k, P, theta), theta between k and P, in the columns ``total@30`` ..., per dcos(theta);
        n2(k, P) is its integral over cos(theta). ``Kmax`` (even): also the multipoles ``mf2``, ... of the angle; for the three-body part use
        ``angles``, its multipoles do not end. ``odd=True``: for the np pairs k is (k_n - k_p)/2, neutron minus proton, instead of the average over both
        directions. Then there are odd multipoles (``mf1``, ``mf3``, ...), and theta and 180 - theta differ: k_n^2 - k_p^2 = 2 k P cos(theta), the neutron
        is the faster one for theta < 90. They vanish if protons and neutrons fill the same shells. ``separation`` (fm): also the part of the pairs with |r1 - r2|
        below this value, columns ``mf_close`` and ``corr_close``; the three-body part is not divided. It is the Wigner distribution of the relative motion, integrated over these
        separations, so it can be negative or larger than ``mf`` and ``corr``. The other arguments, the columns and the norms are as in ``tbmd_rel``."""
        s = self._settings(central, correlations, a, b)
        grid = np.arange(100) * 0.05
        return self._pair_distributions(s, selection, measured, grid if k is None else k, grid if P is None else P, Kmax, odd, angles, parts, triplets, terms, separation)

    def pair_numbers(self, selection=None):
        """Numbers of pp, nn and np pairs of the mean field, {"pp", "nn", "np"}, with ``selection`` those in the selected states of relative motion:
        ``{"nA": 0, "lA": 0, "nB": 0, "lB": 0}`` counts the pairs with n = 0, l = 0, the estimate of the number of correlated pairs."""
        result = self.tbmd_rel(correlations="none", k=[0.], parts="2b", terms=False, triplets=False, selection=selection)
        return {pairs: d.integrals["mf"] for pairs, d in result.items()}

    def pair_states(self):
        """Pair counting by shells: which pairs of the mean field are in which state of relative motion. A list of dicts with ``type`` (pp, nn, np), ``shell1``, ``shell2`` (for np those of the
        neutron and of the proton), the relative quantum numbers ``n``, ``l``, ``S``, ``j`` (l + S), ``T``, and ``pairs``, the number of pairs summed over the c.m. motion. All numbers add up to
        A(A-1)/2. With ``meanfield="ws"`` ``n`` belongs to the oscillator functions of the expansion."""
        names = ("type", "shell1", "shell2", "n", "l", "S", "j", "T", "pairs")
        return [dict(zip(names, row)) for row in self._nucleus.pair_states(self._settings(), self.threads)]

    def shell_pair_numbers(self, **state):
        """Numbers of pairs of every two shells, {(type, shell1, shell2): number}, all of them or those with the given relative quantum numbers ``n``, ``l``, ``S``, ``j``, ``T``:
        ``shell_pair_numbers(n=0, l=0)`` divides ``pair_numbers({"nA": 0, "lA": 0, "nB": 0, "lB": 0})`` over the shells."""
        if not set(state) <= {"n", "l", "S", "j", "T"}:
            raise ValueError("the quantum numbers are n, l, S, j, T")
        numbers = {}
        for row in self.pair_states():
            key = (row["type"], row["shell1"], row["shell2"])
            numbers[key] = numbers.get(key, 0.) + (row["pairs"] if all(row[name] == value for name, value in state.items()) else 0.)
        return numbers

    def __repr__(self):
        return "Nucleus(A=%d, Z=%d, name=%r)" % (self.A, self.Z, self.name)
