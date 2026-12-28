"""Readers for the text output of the LCA drivers.

All files start with ``#`` comment lines. Recognised (old and new files alike):

* ``# provenance: key = value``  (command, A, Z, a, b, qmax, code version, ...), see ``include/provenance.h``
* legacy lines ``# qmax = 10``, ``# A = 4  Z = 2``, ``# central = 1 tensor = 1 spinisospin = 1``
* ``# norm = pp nn np_p np_n p n total`` (momentum distributions) / ``# norms ...`` (Wigner distributions)

The rows of the driver output are sorted by k (and r) since the writers collect the rows of the threads (older files have them in
completion order); the readers sort anyway, so files of both kinds read the same.
"""
import os
import re
import numpy as np

_trap = getattr(np, "trapezoid", None) or np.trapz  # numpy 2 renamed trapz

#: pair channels in the order of the header norm line
NORM_NAMES = ("pp", "nn", "np_p", "np_n", "p", "n", "total")
#: column names (after k and, for Wigner, r) in the order of the files
COLUMNS = ("mf", "corr", "total", "central", "tensor", "spinisospin",
           "central_tensor", "central_spinisospin", "tensor_spinisospin")
#: file name code -> channel, with the optional .p/.n suffix
_PAIRCODES = {"11": "pp", "-1-1": "nn", "-11": "np", "00": "all"}
#: the seven channels written by `obmd ... iso` / `obwd`
CHANNELS = ("pp", "nn", "np_p", "np_n", "all_p", "all_n", "all")

_NAME_RE = re.compile(
    r"^(?P<kind>dens_iso_ob\d*|wigner_iso_ob\d*)"
    r"(?:\.hard(?P<hard>[01])\.nu(?P<nu>[0-9.eE+-]+?))?"
    r"\.(?P<pairs>11|-1-1|-11|00)\.(?P<flags>\d{3})\.(?P<name>.+?)\.-1-1-1-1(?:\.(?P<nucleon>[pn]))?(?:_sorted)?$")


#: file of the tree layout (``layout=tree``): ``<name>/<tag>/obmd.<channel>.dat``, see include/output_layout.h
_TREE_RE = re.compile(r"^(?P<kind>obmd|obwd|obdens)\.(?P<channel>pp|nn|np_p|np_n|all_p|all_n|all|charge)(?P<selection>(?:_(?:nA|lA|nB|lB|S|T)\d+)*)\.dat$")
_TAG_RE = re.compile(r"^(?P<central>hardcore|vmc)_(?P<corr>all|none|[cts]+)_a(?P<a>[0-9.eE+-]+)_b(?P<b>[0-9.eE+-]+?)(?:_q(?P<qmax>\d+))?(?P<ws>_ws(?:fit|own)?)?(?:_quanta(?P<quanta>\d+))?(?P<cm>_cm)?"
                     r"(?:_kmax(?P<kmax>[0-9.eE+-]+))?(?:_kstep(?P<kstep>[0-9.eE+-]+))?(?:_rmax(?P<rmax>[0-9.eE+-]+))?(?:_rstep(?P<rstep>[0-9.eE+-]+))?$")


def parse_tag(tag):
    """Settings encoded in the directory name ``<central>_<correlations>_a<a>_b<b>[_ws|_wsfit|_wsown][_cm][_kmax<>][_kstep<>][_rmax<>][_rstep<>]`` of the tree
    layout (``options::Settings::tag()``): dict with hard, central, tensor, spinisospin, a, b, qmax, kmax, kstep, rmax, rstep
    (grids that are not in the name: the default; rmax, rstep: None, they depend on A). Directories from before #152 have ``_q<qmax>`` after b; without it qmax is None."""
    m = _TAG_RE.match(tag)
    if not m:
        raise ValueError("not a settings tag: %s" % tag)
    d = m.groupdict()
    corr = {"all": "cts", "none": ""}.get(d["corr"], d["corr"])
    return {"hard": d["central"] == "hardcore", "central": "c" in corr, "tensor": "t" in corr, "spinisospin": "s" in corr,
            "a": float(d["a"]), "b": float(d["b"]), "qmax": int(d["qmax"]) if d["qmax"] else None,
            "meanfield": (d["ws"] or "_ho")[1:], "quanta": int(d["quanta"]) if d["quanta"] else None, "cm": bool(d["cm"]),
            "kmax": float(d["kmax"] or 4.9), "kstep": float(d["kstep"] or 0.1),
            "rmax": float(d["rmax"]) if d["rmax"] else None, "rstep": float(d["rstep"]) if d["rstep"] else None}


def make_tag(central="hardcore", a=None, b=None, correlations=None, kmax=None, kstep=None, rmax=None, rstep=None, meanfield=None, quanta=None, cm=False):
    """The directory name of the tree layout for the settings of a driver (the inverse of ``parse_tag``; None = default of the drivers)."""
    central = {"hard": "hardcore", "1": "hardcore", "soft": "vmc", "0": "vmc"}.get(str(central), central)
    names = correlations.split(",") if isinstance(correlations, str) else list(correlations or ["all"])
    letters = "".join(c[0] for c in ("central", "tensor", "spinisospin") if c in names)
    corr = "all" if "all" in names or letters == "cts" else letters or "none"
    grid = "".join("_%s%g" % (name, value) for name, value, standard in (("kmax", kmax, 4.9), ("kstep", kstep, 0.1), ("rmax", rmax, None), ("rstep", rstep, None))
                   if value is not None and value != standard)
    field = "" if meanfield in (None, "ho") else "_" + meanfield + ("_quanta%d" % quanta if quanta else "")
    field += "_cm" if cm else ""
    return "%s_%s_a%g_b%g%s%s" % (central, corr, 45 if a is None else a, 25 if b is None else b, field, grid)


#: quantum numbers of a selection of pair states, in the order of the file names
SELECTION_KEYS = ("nA", "lA", "nB", "lB", "S", "T")


def selection_tag(selection=None):
    """End of the file names for a selection of pair states: ``{"nA": 0, "S": 1}`` -> ``"_nA0_S1"`` (nothing selected: ``""``)."""
    selection = selection or {}
    wrong = sorted(set(selection) - set(SELECTION_KEYS))
    if wrong:
        raise ValueError("unknown quantum number %s, the selection has %s" % (", ".join(wrong), ", ".join(SELECTION_KEYS)))
    return "".join("_%s%d" % (key, selection[key]) for key in SELECTION_KEYS if selection.get(key, -1) >= 0)


def parse_filename(path):
    """Metadata encoded in an output file name: kind, hard (None for old files), nu, pairs, flags, name, nucleon.

    ``channel`` combines pairs and nucleon suffix into one of CHANNELS. For a file of the tree layout
    (``<name>/<tag>/obmd.<channel>.dat``) the nucleus name and the settings come from the directories (keys ``name``, ``tag``,
    ``hard``, ``central``, ``tensor``, ``spinisospin``, ``a``, ``b``, ``qmax``; no ``nu``, the readers add it with the mass number of the header),
    ``selection`` is the end of the name for a selection of pair states (``selection_tag``)."""
    t = _TREE_RE.match(os.path.basename(path))
    if t:
        d = t.groupdict()
        parent = os.path.dirname(os.path.abspath(path))
        d["tag"] = os.path.basename(parent)
        d["name"] = os.path.basename(os.path.dirname(parent))
        d.update(parse_tag(d["tag"]))
        return d
    m = _NAME_RE.match(os.path.basename(path))
    if not m:
        raise ValueError("not an LCA output file name: %s" % path)
    d = m.groupdict()
    d["hard"] = None if d["hard"] is None else d["hard"] == "1"
    d["nu"] = None if d["nu"] is None else float(d["nu"])
    pairs = _PAIRCODES[d["pairs"]]
    d["pairs"] = pairs
    d["channel"] = pairs if d["nucleon"] is None else "%s_%s" % (pairs, d["nucleon"])
    d["central"], d["tensor"], d["spinisospin"] = (c == "1" for c in d["flags"])
    return d


def _numbers(text):
    return [float(x) for x in text.split()]


def read_header(path):
    """Parse the comment header. Returns a dict with ``provenance`` (dict of str), ``params`` (legacy numeric
    parameters such as qmax, A, Z), ``norms`` (dict pp, nn, np_p, np_n, p, n, total, or {}) and ``timestamp``."""
    prov, params, norms = {}, {}, {}
    timestamp = None
    with open(path) as f:
        for line in f:
            if not line.startswith("#"):
                break
            body = line[1:].strip()
            if body.startswith("provenance:"):
                k, _, v = body[len("provenance:"):].partition("=")
                prov[k.strip()] = v.strip()
            elif re.match(r"norms?\b", body):
                vals = _numbers(body.split("=", 1)[1] if "=" in body else body.split(None, 1)[1])
                norms = dict(zip(NORM_NAMES, vals))
            elif re.match(r"\d{4}-\d\d-\d\d", body):
                timestamp = body
            else:
                for k, v in re.findall(r"(\w+)\s*=\s*(-?[0-9.eE+-]+)(?=\s|$|#)", body):
                    try:
                        params[k] = int(v) if re.fullmatch(r"-?\d+", v) else float(v)
                    except ValueError:
                        pass
    return {"provenance": prov, "params": params, "norms": norms, "timestamp": timestamp}


def _data(path):
    rows = np.loadtxt(path, comments="#", ndmin=2)
    if rows.shape[0] == 0:
        raise ValueError("no data rows in %s" % path)
    return rows


class Distribution:
    """One-body momentum distribution n(k) of a channel.

    Attributes: ``k`` (fm^-1), the columns as arrays (``mf``, ``corr``, ``total``, ``central``, ``tensor``,
    ``spinisospin`` and the cross terms), ``norms`` (header norms), ``provenance``, ``params``, ``meta`` (file name info).
    ``mf`` and ``total`` are divided by the channel norm (``total = mf + corr``)."""

    def __init__(self, k, cols, header, meta=None, path=None):
        self.k = k
        self.columns = cols
        for name, v in cols.items():
            setattr(self, name, v)
        self.norms = header["norms"]
        self.provenance = header["provenance"]
        self.params = header["params"]
        self.meta = meta or {}
        self.path = path

    def integrate(self, column="total", kmax=None):
        """int 4 pi k^2 f(k) dk (trapezoid on the k grid; the grid of the drivers stops at 4.9 fm^-1)."""
        k, f = self.k, self.columns[column]
        if kmax is not None:
            sel = k <= kmax
            k, f = k[sel], f[sel]
        return _trap(4 * np.pi * k ** 2 * f, k)

    def __repr__(self):
        return "Distribution(%s, %d k points, k=[%g, %g])" % (self.meta.get("channel", self.path), len(self.k), self.k[0], self.k[-1])


def _meta(path, header):
    """Metadata of the file name ({} for other names). The names of the tree layout have a and b, not nu [fm^-2]: computed here."""
    try:
        meta = parse_filename(path)
    except ValueError:
        return {}
    A = header["params"].get("A")
    if "nu" not in meta and A:
        meta["nu"] = 938. * (meta["a"] * A ** (-1. / 3) - meta["b"] * A ** (-2. / 3)) / 197.327 ** 2
    return meta


def read_distribution(path):
    """Read a momentum distribution file (``obmd.<channel>.dat`` or ``dens_iso_ob5.*``); rows are sorted by k."""
    rows = _data(path)
    rows = rows[np.argsort(rows[:, 0], kind="stable")]
    if rows.shape[1] != 1 + len(COLUMNS):
        raise ValueError("%s: expected %d columns, found %d" % (path, 1 + len(COLUMNS), rows.shape[1]))
    cols = {name: rows[:, 1 + i] for i, name in enumerate(COLUMNS)}
    header = read_header(path)
    return Distribution(rows[:, 0], cols, header, _meta(path, header), path)


class Density:
    """Density rho(r) of a channel (``obdens``): ``r`` (fm) and the columns and other attributes of ``Distribution``, in fm^-3; int r^2 rho dr = number of nucleons."""

    def __init__(self, r, cols, header, meta=None, path=None):
        self.r = r
        self.columns = cols
        for name, v in cols.items():
            setattr(self, name, v)
        self.norms = header["norms"]
        self.provenance = header["provenance"]
        self.params = header["params"]
        self.meta = meta or {}
        self.path = path

    def integral(self, column="total", power=0):
        """int r^2 r^power rho(r) dr on the grid (trapezoid)."""
        return _trap(self.r ** (2 + power) * self.columns[column], self.r)

    def rms(self, column="total"):
        """Root-mean-square radius on the grid (fm)."""
        return float(np.sqrt(self.integral(column, 2) / self.integral(column)))

    def __repr__(self):
        return "Density(%s, %d r points, r=[%g, %g])" % (self.meta.get("channel", self.path), len(self.r), self.r[0], self.r[-1])


def read_density(path):
    """Read a density file (``obdens.<channel>.dat``)."""
    rows = _data(path)
    if rows.shape[1] != 1 + len(COLUMNS):
        raise ValueError("%s: expected %d columns, found %d" % (path, 1 + len(COLUMNS), rows.shape[1]))
    header = read_header(path)
    return Density(rows[:, 0], {name: rows[:, 1 + i] for i, name in enumerate(COLUMNS)}, header, _meta(path, header), path)


class Wigner:
    """Wigner distribution W(k, r) of a channel on a regular (k, r) grid.

    ``k`` (nk), ``r`` (nr, fm) and the columns as arrays of shape (nk, nr). ``mf`` is the *un-normalised* mean field
    (it integrates to the particle number); the normalised total is ``total = mf / norm + corr`` with the channel norm
    (``norm`` attribute, taken from the header: pp, nn, np_p, np_n for pair channels; the all-nucleon total for all*)."""

    def __init__(self, k, r, cols, header, meta=None, path=None):
        self.k, self.r, self.columns = k, r, cols
        for name, v in cols.items():
            setattr(self, name, v)
        self.norms = header["norms"]
        self.provenance = header["provenance"]
        self.params = header["params"]
        self.meta = meta or {}
        self.path = path

    @property
    def norm(self):
        ch = self.meta.get("channel")
        key = {"all": "total", "all_p": "total", "all_n": "total"}.get(ch, ch)
        return self.norms.get(key)

    def momentum_distribution(self, column="total"):
        """int d^3r W(k, r) as a function of k (trapezoid in r). Equals 4 pi n(k) up to the r cut-off of the grid."""
        trap = _trap
        return trap(4 * np.pi * self.r ** 2 * self.columns[column], self.r, axis=1)

    def r2_moment(self, column="total"):
        """<r^2> = int d^3k d^3r r^2 W / int d^3k d^3r W on the grid (biased low by the grid cut-off: ~2% for 4He)."""
        trap = _trap
        w = self.columns[column]
        kk = 4 * np.pi * self.k ** 2
        num = trap(kk * trap(4 * np.pi * self.r ** 4 * w, self.r, axis=1), self.k)
        den = trap(kk * trap(4 * np.pi * self.r ** 2 * w, self.r, axis=1), self.k)
        return num / den

    def __repr__(self):
        return "Wigner(%s, %d k x %d r)" % (self.meta.get("channel", self.path), len(self.k), len(self.r))


def read_wigner(path):
    """Read a Wigner distribution file (``obwd.<channel>.dat`` or ``wigner_iso_ob2.*``) onto a (k, r) grid."""
    rows = _data(path)
    if rows.shape[1] != 2 + len(COLUMNS):
        raise ValueError("%s: expected %d columns, found %d" % (path, 2 + len(COLUMNS), rows.shape[1]))
    rows = rows[np.lexsort((rows[:, 1], rows[:, 0]))]
    k = np.unique(rows[:, 0])
    r = np.unique(rows[:, 1])
    if len(k) * len(r) != rows.shape[0]:
        raise ValueError("%s: rows do not form a regular (k, r) grid (%d k x %d r vs %d rows)" % (path, len(k), len(r), rows.shape[0]))
    cols = {name: rows[:, 2 + i].reshape(len(k), len(r)) for i, name in enumerate(COLUMNS)}
    header = read_header(path)
    return Wigner(k, r, cols, header, _meta(path, header), path)


def read_provenance_json(path):
    """Read the machine-readable sidecar ``<output>.provenance.json`` written by ``normob_iso`` / ``rms_calc``.
    ``path`` is the output file (the suffix is added) or the sidecar itself. Returns the dict with the keys
    ``command``, ``parameters`` (str -> str), ``code`` (describe, state, commit, branch, diff_sha1, changed_files),
    ``build`` and ``run``."""
    import json
    if not path.endswith(".provenance.json"):
        path += ".provenance.json"
    with open(path) as f:
        return json.load(f)


def read_norms(path):
    """Read ``norms.dat`` / ``norms_VMC.dat``. Returns a dict (A, Z) -> dict(pp, nn, np_p, np_n, p, n, total).
    A ``<path>.provenance`` sidecar, if present, is available through ``read_header``."""
    out = {}
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) != 9 or not re.match(r"^\d+$", parts[0]):
                continue
            out[(int(parts[0]), int(parts[1]))] = dict(zip(NORM_NAMES, map(float, parts[2:])))
    return out


#: column names of the rms table written by rms_calc (rms radii in fm; all nucleons, protons, neutrons, neutron-proton difference "s")
RMS_COLUMNS = ("allIPM", "allLCA", "allLCA2", "allLCA3", "pIPM", "pLCA1", "pLCA2", "pLCA3",
               "nIPM", "nLCA1", "nLCA2", "nLCA3", "sIPM", "sLCA1", "sLCA2", "sLCA3")

#: columns of the default table (``rms_calc N``, ``variants=lca3``): mean field and the LCA3 definition only
RMS_COLUMNS_LCA3 = ("allIPM", "allLCA3", "pIPM", "pLCA3", "nIPM", "nLCA3", "sIPM", "sLCA3")


def read_rms(path):
    """Read the table written by ``rms_calc`` (``rms4.txt``). Returns {(label, A, Z): {column: value}} with the labels
    hard, soft, MFfit, MFfitcorr, hardfit, hardfitcorr, softfit, softfitcorr (parameter sets, see main/rms_calc.cpp).
    IPM = mean field, LCA3 = the definition of the correlated radius (each isospin channel normalised with its own norm).
    The default table has the columns ``RMS_COLUMNS_LCA3``; a table written with ``variants=all`` has all ``RMS_COLUMNS``
    (also the LCA/LCA1 and LCA2 normalisations, which differ by up to 4e-3 fm; the proton/neutron LCA2 columns are unreliable)."""
    out = {}
    with open(path) as f:
        for line in f:
            parts = line.split()
            if line.startswith("#"):
                continue
            cols = {3 + len(RMS_COLUMNS): RMS_COLUMNS, 3 + len(RMS_COLUMNS_LCA3): RMS_COLUMNS_LCA3}.get(len(parts))
            if cols is None:
                continue
            out[(parts[0], int(parts[1]), int(parts[2]))] = dict(zip(cols, map(float, parts[3:])))
    return out


def parse_rms_check(text):
    """The output of ``rms_iso`` as {(A, Z): {"IPM", "LCA", "passed"}}: rms radii in fm of all nucleons with the motion of the centre of mass, and whether both agree with the stored values
    to 0.01 fm. LCA is divided by the norm of all pairs (the LCA2 column of ``rms_calc``). With ``cm=yes`` also "IPM_cm" and "LCA_cm", without that motion."""
    out, row = {}, None
    for line in text.splitlines():
        parts = line.split()
        if line.startswith("A: "):
            row = out[(int(parts[1]), int(parts[3]))] = {"passed": True}
        elif line.startswith("MF ") and row is not None:
            row["IPM"], row["LCA"] = float(parts[1]), float(parts[3])
        elif line.startswith("motion of the nucleus removed: MF ") and row is not None:
            row["IPM_cm"], row["LCA_cm"] = float(parts[6]), float(parts[8])
        elif line.startswith("[FAIL") and row is not None:
            row["passed"] = False
    return out


#: columns of the kinetic-energy table written by ``kinenergy`` (MeV per nucleon)
KIN_COLUMNS = ("T_IPM", "T_LCA", "T_mf", "T_corr")
#: rows of the kinetic-energy table: the four pair channels (contributions to the per-nucleon total) and the per-proton / per-neutron / per-nucleon values
KIN_CHANNELS = ("pp", "nn", "np_p", "np_n", "all_p", "all_n", "all")


class KinEnergy:
    """Kinetic energy per nucleon (MeV) from the ``kinenergy`` driver, per isospin channel.

    ``rows`` is {channel: {"T_IPM", "T_LCA", "T_mf", "T_corr"}}; ``kin[channel]`` is the same dict. ``pp``, ``nn``, ``np_p``, ``np_n``
    are the contributions of the pair channels to the kinetic energy per nucleon of the nucleus (they add up to ``all``), ``all_p`` /
    ``all_n`` / ``all`` the kinetic energy per proton / neutron / nucleon. T_IPM = mean field with unit norm, T_LCA = T_mf + T_corr, each
    channel divided by its own norm (the LCA3 definition, as for the radii). Also ``provenance`` and ``meta`` (file name info)."""

    def __init__(self, rows, header, meta=None, path=None):
        self.rows = rows
        self.provenance = header["provenance"]
        self.params = header["params"]
        self.meta = meta or {}
        self.path = path

    def __getitem__(self, channel):
        return self.rows[channel]

    def __repr__(self):
        return "KinEnergy(%s, T_IPM=%.3f, T_LCA=%.3f MeV/nucleon)" % (self.meta.get("name", self.path), self.rows["all"]["T_IPM"], self.rows["all"]["T_LCA"])


def read_kinenergy(path):
    """Read a ``kinenergy_iso.<name>.<tag>.dat`` file (or ``kinenergy.dat`` of the tree layout)."""
    rows = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            if len(parts) != 1 + len(KIN_COLUMNS) or parts[0] not in KIN_CHANNELS:
                raise ValueError("%s: unexpected row %r" % (path, line.strip()))
            rows[parts[0]] = dict(zip(KIN_COLUMNS, map(float, parts[1:])))
    missing = [c for c in KIN_CHANNELS if c not in rows]
    if missing:
        raise ValueError("%s: missing channels %s" % (path, missing))
    header = read_header(path)
    prov = header["provenance"]
    meta = {"name": prov.get("name"), "A": int(prov["A"]) if "A" in prov else None, "Z": int(prov["Z"]) if "Z" in prov else None}
    return KinEnergy(rows, header, meta, path)


class ShellPart:
    """The part of the momentum distribution from one pair of shells or one shell: ``part["corr"]`` is n(k) in fm^3, columns ``mf``, ``corr``, ``total`` and the correlated terms as in
    ``COLUMNS``; ``norm`` and ``high`` are dicts of the same columns with the integrals of k^2 n(k) over all k and over k > cut."""

    def __init__(self, cols, norm, high):
        self.cols, self.norm, self.high = cols, norm, high

    def __getitem__(self, column):
        return self.cols[column]

    def __repr__(self):
        return "ShellPart(%.4g nucleons, %.3g above the cut)" % (self.norm["total"], self.high["total"])

    def _add(self, other):
        add = lambda x, y: {c: x[c] + y[c] for c in x}
        return ShellPart(add(self.cols, other.cols), add(self.norm, other.norm), add(self.high, other.high))


class ShellSplit:
    """The momentum distribution split by pairs of shells (``lca.Nucleus.obmd_shells``), every channel divided by its own norm.

    The shells are those of the two nucleons before the correlation operator, "0p3/2" with n from 0. ``k``: momenta; ``cut``: lower limit of the integrals ``high``;
    ``pairs``: {(channel, shell1, shell2): ShellPart}, channels pp, nn, np_p, np_n, for np shell1 is that of the neutron and shell2 that of the proton; ``shells``: {"p0p3/2": ShellPart}, the
    protons and neutrons of one shell. The nucleons of a pp or nn pair cannot be told apart after the correlation operator, half of the correlated part goes to
    each of their shells. Both sets add up to the momentum distribution."""

    def __init__(self, k, cut, pairs, numbers, shells, header, meta=None):
        self.k, self.cut, self.pairs, self.numbers, self.shells, self.header, self.meta = k, cut, pairs, numbers, shells, header, meta or {}

    def __repr__(self):
        return "ShellSplit(%s, %d pairs of shells, %d shells, %d points)" % (self.meta.get("name"), len(self.table()), len(self.shells), len(self.k))

    def pair(self, kind, shell1, shell2):
        """The part of one pair of shells, ``kind`` = pp, nn, np (proton and neutron together, ``shell1`` of the neutron) or np_p, np_n."""
        if kind == "np":
            return self.pairs["np_p", shell1, shell2]._add(self.pairs["np_n", shell1, shell2])
        return self.pairs[kind, shell1, shell2]

    def table(self):
        """The rows of ``obmd_shells.dat``, the largest contribution to the high momenta first: dicts with ``type`` (pp, nn, np), ``shell1``, ``shell2`` (with the species, "n0p3/2"), ``pairs``
        (number of pairs), ``mf``, ``corr`` (numbers of nucleons), ``high`` (k > cut), ``share`` and ``sum`` (%), and the correlated terms of ``high``."""
        rows = []
        for (channel, i, j), number in self.numbers.items():
            if channel == "np_n":
                continue
            kind = channel[:2]
            part = self.pair(kind, i, j)
            row = {"type": kind, "shell1": ("p" if kind == "pp" else "n") + i, "shell2": ("n" if kind == "nn" else "p") + j, "pairs": number,
                   "mf": part.norm["mf"], "corr": part.norm["corr"], "high": part.high["total"], "share": None, "sum": None}
            row.update({c: part.high[c] for c in COLUMNS[3:]})
            rows.append(row)
        rows.sort(key=lambda row: -np.float32(row["high"]))   # float32: np pairs with interchanged shells are equal up to rounding errors
        total, running = sum(row["high"] for row in rows), 0.
        for row in rows:
            running += row["high"]
            row["share"], row["sum"] = 100. * row["high"] / total, 100. * running / total
        return rows


def read_shell_table(path):
    """Read ``obmd_shells.dat`` (``obmd ... shells=yes``): the rows of ``ShellSplit.table()``."""
    names, rows = ("type", "shell1", "shell2", "pairs", "mf", "corr", "high", "share", "sum") + COLUMNS[3:], []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            words = line.split()
            if len(words) != len(names):
                raise ValueError("%s: expected %d columns, found %d" % (path, len(names), len(words)))
            rows.append(dict(zip(names, words[:3] + [float(x) for x in words[3:]])))
    return rows


def read_shell_columns(path):
    """Read ``obmd_shells.<channel>.dat``: (k, {"p0p3/2" or "n0p3/2-p0s1/2": {"mf", "corr"}})."""
    names = None
    with open(path) as f:
        for line in f:
            if line.startswith("# k mf["):
                names = line.split()[2:]
                break
    data = _data(path)
    if names is None or data.shape[1] != 1 + len(names):
        raise ValueError("%s: not a file with a column per shell" % path)
    result = {}
    for i, name in enumerate(names):
        column, shell = name[:-1].split("[")
        result.setdefault(shell, {})[column] = data[:, 1 + i]
    return data[:, 0], result


class SpectralFunction:
    """The spectral function P(p, E) of the protons or the neutrons in fm^3/MeV (``lca.Nucleus.spectral``, ``read_spectral``), averages over bins of E.

    ``p`` (fm^-1), ``E`` (MeV, centres of the bins: separation energy plus excitation energy of the residual nucleus, without its recoil), ``step`` (MeV), ``species`` ("p" or "n");
    ``columns``: arrays [index of p, index of E] by the names of the file: ``total``, ``1h``, ``2h`` (one hole, two holes and a nucleon in the continuum), ``1h[0s1/2]``, ... by shell of the
    hole, ``2h[p]``, ``2h[n]`` by species of the second nucleon; ``f["2h"]`` is short for ``f.columns["2h"]``. ``energies``: the energies of the holes, a dict as in ``Nucleus.hole_energies``.
    int p^2 dp dE P is the number of nucleons."""

    def __init__(self, p, E, step, columns, species, energies, provenance=None, meta=None):
        self.p, self.E, self.step, self.columns, self.species, self.energies = p, E, step, columns, species, energies
        self.provenance, self.meta = provenance or {}, meta or {}

    def __getitem__(self, name):
        return self.columns[name]

    def __repr__(self):
        return "SpectralFunction(%s, %s, %d momenta, %d energies)" % (self.meta.get("name"), self.species, len(self.p), len(self.E))

    def momentum(self, column="total"):
        """n(p) in fm^3: the sum over the bins of E (for ``total`` the ``total`` of ``obmd``, less what is above the last bin)."""
        return self.columns[column].sum(axis=1) * self.step

    def mean_energy(self, column="total"):
        """Mean of E in MeV at every p (nan where the column is zero)."""
        P = self.columns[column]
        with np.errstate(invalid="ignore", divide="ignore"):
            return P @ self.E / P.sum(axis=1)


def energies_text(energies):
    """The lines of an energies file (``spectral ... energies=``) for a dict ``{"0s1/2 p": {"mean": 40.5, "width": 23.5, "shape": "gauss"}, "separation": {"p": 15.957}, "threshold":
    {"np": 27.411}}`` (MeV, all entries optional; width = full width at half maximum), for the name of a file, or for None (no changes)."""
    if energies is None:
        return ""
    if isinstance(energies, (str, os.PathLike)):
        with open(energies) as f:
            return f.read()
    lines = []
    for name, values in energies.items():
        if name in ("separation", "threshold"):
            lines += ["%s %s %r" % (name, which, float(value)) for which, value in values.items()]
        else:
            unknown = set(values) - {"mean", "width", "shape"}
            if unknown or len(name.split()) != 2:
                raise ValueError("energies: %r: give \"0s1/2 p\": {\"mean\", \"width\", \"shape\"}" % name)
            lines.append(name + "".join(" %s=%s" % (key, value if key == "shape" else repr(float(value))) for key, value in values.items()))
    return "\n".join(lines) + "\n"


def parse_energies(text):
    """The inverse of ``energies_text``: a dict from the lines of an energies file or of the header of ``spectral.*.dat``."""
    result = {}
    for line in text.splitlines():
        words = line.split("#")[0].split()
        if not words:
            continue
        if words[0] in ("separation", "threshold"):
            result.setdefault(words[0], {})[words[1]] = float(words[2])
        else:
            items = dict(word.split("=") for word in words[2:])
            result.setdefault(" ".join(words[:2]), {}).update({key: value if key == "shape" else float(value) for key, value in items.items()})
    return result


def read_spectral(path):
    """Read ``spectral.p.dat`` or ``spectral.n.dat``: a ``SpectralFunction``."""
    names, energies, inside = None, [], False
    with open(path) as f:
        for line in f:
            if not line.startswith("#"):
                break
            if line.startswith("# p[fm^-1] E[MeV]"):
                names, inside = line.split()[3:], False
            elif line.startswith("# energies of the holes"):
                inside = True
            elif inside:
                energies.append(line[1:].strip())
    data = _data(path)
    if names is None or data.shape[1] != 2 + len(names):
        raise ValueError("%s: not a spectral function" % path)
    p = np.unique(data[:, 0])
    size = len(data) // len(p)
    if len(data) != size * len(p) or np.any(data[:, 0].reshape(-1, size) != p[:, None]):
        raise ValueError("%s: rows are missing" % path)
    E = data[:size, 1]
    header = read_header(path)
    meta = {"name": header["provenance"].get("name"), "A": header["params"].get("A"), "Z": header["params"].get("Z")}
    columns = {name: data[:, 2 + i].reshape(-1, size) for i, name in enumerate(names)}
    return SpectralFunction(p, E, 2. * E[0], columns, os.path.basename(path).split(".")[-2], parse_energies("\n".join(energies)), header["provenance"], meta)


def read_pke(path):
    """Read a table for event generators (``spectral ... pke=yes``, or the ``pke*`` tables of GENIE and NuWro in this format): (p, E, P[index of p, index of E]) in MeV and MeV^-4,
    centres of the bins, 4 pi int p^2 dp dE P = number of nucleons (some tables: 1)."""
    with open(path) as f:
        words = f.read().split()
    nE, np_ = int(words[0]), int(words[1])
    values = np.array(words[6:], dtype=float)
    if len(values) != np_ * (1 + 2 * nE):
        raise ValueError("%s: expected %d momenta and %d energies" % (path, np_, nE))
    values = values.reshape(np_, 1 + 2 * nE)
    return values[:, 0], values[0, 1::2], values[:, 2::2]


class PairDistribution:
    """Two-body momentum distribution n2(k, P) of ``tbmd_td`` or n2(k) of ``tbmd_rel`` for one type of the measured pair.

    Attributes: ``P``, ``k`` (grids [fm^-1]); ``columns`` (names as in the file: ``mf``, ``corr``, ``3b``, ``total``, ``3b[np+p]``, ``mf2``, ``total@30``, ...);
    ``dist["corr"]`` is an array [index of P, index of k], for ``tbmd_rel`` [index of k] and ``P`` is None; ``pairs`` ("pp", "nn", "np", or "all" from ``add_pairs``); ``integrals`` (exact integrals of the parts), ``pair_norm`` and
    ``triplets`` ({"ppn": {"fraction", "norm", "columns"}}) from the header; ``normalisation`` ("none", "pair" or "triplet")."""

    def __init__(self, P, k, values, pairs, integrals, pair_norm, triplets, normalisation, provenance, path=None):
        self.P, self.k, self.values, self.pairs = P, k, values, pairs
        self.integrals, self.pair_norm, self.triplets = integrals, pair_norm, triplets
        self.normalisation, self.provenance, self.path = normalisation, provenance, path

    @property
    def columns(self):
        return list(self.values)

    @property
    def selection(self):
        """The selected states of the correlated pair as in the header, e.g. "lA=0 lB=0 S=1"; "" for all of them."""
        return self.provenance.get("selection", "")

    @property
    def measured(self):
        """The selected total spin and isospin of the measured pair as in the header, e.g. "mS=1 mT=0"; "" for all."""
        return self.provenance.get("measured", "")

    def __getitem__(self, column):
        return self.values[column]

    def __repr__(self):
        if self.P is None:
            return "PairDistribution(%s pairs, normalisation %s, %d points k)" % (self.pairs, self.normalisation, len(self.k))
        return "PairDistribution(%s pairs, normalisation %s, %d x %d points (P, k))" % (self.pairs, self.normalisation, len(self.P), len(self.k))

    def integral(self, column="total"):
        """Integral over k^2 dk P^2 dP (``tbmd_rel``: k^2 dk) on the grid (trapezoid rule)."""
        if self.P is None:
            return float(_trap(self.values[column] * self.k ** 2, self.k))
        return float(_trap(_trap(self.values[column] * self.k ** 2, self.k, axis=1) * self.P ** 2, self.P))

    def _copy(self, values, normalisation):
        return PairDistribution(self.P, self.k, values, self.pairs, self.integrals, self.pair_norm, self.triplets, normalisation, self.provenance, self.path)

    def normalise(self, how="pair"):
        """A normalised copy, whose parts together integrate to the number of pairs (with a selection of states: divided by the norm of all states).

        ``"pair"``: one norm for the measured pair type. ``"triplet"``: one for every charge of the third nucleon (ppp and ppn for measured pp), like the
        channels of ``obmd``; the mean field and the two-body part are divided over the triplets by the number of possible third nucleons. The columns
        of ``tbmd_rel`` per correlation function (``central`` ... ``te/si``) are not split by triplet, they are left out then."""
        if self.normalisation != "none":
            raise ValueError("already normalised (%s)" % self.normalisation)
        if self.pair_norm is None:
            raise ValueError("no norms: normalise the pp, nn and np pairs and add them (add_pairs)")
        if how == "pair":
            return self._copy({c: v / self.pair_norm for c, v in self.values.items()}, how)
        if how != "triplet":
            raise ValueError("how must be 'pair' or 'triplet'")
        if not self.triplets:
            raise ValueError("no such pairs, or no third nucleon")
        factor = sum(t["fraction"] / t["norm"] for t in self.triplets.values())
        inverse = {column: 1. / t["norm"] for t in self.triplets.values() for column in t["columns"]}
        values = {}
        for column, value in self.values.items():
            split = re.match(r"3b(.*)\[(.+)\]$", column)
            if split:  # a channel without a triplet in this nucleus is zero
                values[column] = value * inverse.get("3b[%s]" % split.group(2), 1.)
            elif column.startswith(("mf", "corr")):
                values[column] = value * factor
        result = {}
        for column in self.values:  # the sums, in the order of the file
            part = re.match(r"(3b|total)([^\[]*)$", column)
            if part is None:
                if column in values:
                    result[column] = values[column]
                continue
            suffix = part.group(2)
            channels = [v for c, v in values.items() if c.startswith("3b" + suffix + "[")]
            has_three = "3b" + suffix in self.values
            if has_three and not channels:
                raise ValueError("the norm per triplet needs the columns 3b[...] (written unless triplets=no)")
            total = sum(channels) if has_three else 0.
            result[column] = total if part.group(1) == "3b" else values["mf" + suffix] + values["corr" + suffix] + total
        return self._copy(result, how)


def add_pairs(distributions):
    """The sum of the pp, nn and np distributions (``PairDistribution``, all normalised in the same way) as the distribution of all pairs."""
    distributions = list(distributions)
    if sorted(d.pairs for d in distributions) != ["nn", "np", "pp"]:
        raise ValueError("add_pairs needs the pp, nn and np pairs")
    first = distributions[0]
    if any(d.normalisation != first.normalisation for d in distributions):
        raise ValueError("different normalisations")
    if any(d.selection != first.selection for d in distributions):
        raise ValueError("different selections of the correlated pair")
    if any(d.measured != first.measured for d in distributions):
        raise ValueError("different selections of the measured pair")
    for d in distributions:
        for x, y in ((d.P, first.P), (d.k, first.k)):
            if (x is None) != (y is None) or (x is not None and (len(x) != len(y) or not np.allclose(x, y))):
                raise ValueError("different grids")
    values = {}
    for d in distributions:
        for column, value in d.values.items():
            values[column] = values[column] + value if column in values else value
    return PairDistribution(first.P, first.k, values, "all", {}, None, {}, first.normalisation, first.provenance)


def read_pair_distribution(path):
    """Read a ``dens_td.*`` file of ``tbmd_td`` or a ``dens_rel.*`` file of ``tbmd_rel`` (not of ``tbmd_rel_triplets``)."""
    names, rows, integrals, triplets, pair_norm = None, [], {}, {}, None
    with open(path) as f:
        for line in f:
            if line.startswith(("#P", "#k")):
                names = line[1:].split()
            elif line.startswith("#"):
                text = line[1:].strip()
                m = re.match(r"integral (\S+) = (\S+)", text)
                if m:
                    integrals[m.group(1)] = float(m.group(2))
                m = re.match(r"pair norm = (\S+)", text)
                if m:
                    pair_norm = float(m.group(1))
                m = re.match(r"triplet (\S+): fraction = (\S+), norm = (\S+), columns = (.+)", text)
                if m:
                    triplets[m.group(1)] = {"fraction": float(m.group(2)), "norm": float(m.group(3)), "columns": m.group(4).split()}
            elif line.strip():
                rows.append([float(x) for x in line.split()])
    code = re.match(r"dens_(?:td|rel)\.(11|-1-1|-11|00)\.", os.path.basename(path))
    if names is None or not rows or code is None:
        raise ValueError("%s: not a file of tbmd_td or tbmd_rel" % path)
    data = np.array(rows)
    provenance = read_header(path)["provenance"]
    normalisation = "pair" if provenance.get("normalised") == "yes" else "none"
    if names[0] == "k":
        values = {name: data[:, i + 1] for i, name in enumerate(names[1:])}
        return PairDistribution(None, data[:, 0], values, _PAIRCODES[code.group(1)], integrals, pair_norm, triplets, normalisation, provenance, path)
    P, k = np.unique(data[:, 0]), np.unique(data[:, 1])
    if data.shape != (len(P) * len(k), len(names)):
        raise ValueError("%s: incomplete grid" % path)
    data = data[np.lexsort((data[:, 1], data[:, 0]))]
    values = {name: data[:, i + 2].reshape(len(P), len(k)) for i, name in enumerate(names[2:])}
    return PairDistribution(P, k, values, _PAIRCODES[code.group(1)], integrals, pair_norm, triplets, normalisation, provenance, path)


class Pairs:
    """Pair counting of ``pairs`` for one isospin combination (file ``Pairs.<A>.<Z>.<T1>.<T2>``).

    Attributes: ``A``, ``Z``, ``T1``, ``T2`` (+1 proton, -1 neutron, 0 all), ``A1``, ``A2`` (nucleons of the two species);
    ``total`` (number of pairs); ``l_distribution`` (number of pairs per relative orbital momentum l, array; the file stops when 99.9% are
    counted, ``l_sum`` = counted pairs); ``counts`` maps the labels of the file, e.g. ``"(0 0 0)"`` (n l S) or ``"(0 0 0 0)"`` (n l S L),
    with ``-`` for a summed index, to the number of pairs."""

    def __init__(self, A, Z, T1, T2, A1, A2, counts, l_distribution, l_sum, total, header, path=None):
        self.A, self.Z, self.T1, self.T2, self.A1, self.A2 = A, Z, T1, T2, A1, A2
        self.counts = counts
        self.l_distribution = np.array(l_distribution)
        self.l_sum = l_sum
        self.total = total
        self.provenance = header["provenance"]
        self.path = path

    def __repr__(self):
        return "Pairs(A=%d, Z=%d, T1=%d, T2=%d, %g pairs)" % (self.A, self.Z, self.T1, self.T2, self.total)


def read_pairs(path):
    """Read a ``Pairs.<A>.<Z>.<T1>.<T2>`` table written by ``pairs`` (the ``PairsPerShell.*`` tables are not parsed)."""
    A = Z = T1 = T2 = A1 = A2 = None
    counts, ldist = {}, []
    l_sum = total = None
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith("#"):
                body = s[1:].strip()
                m = re.match(r"^(\d+) (\d+)$", body)
                if m:
                    A, Z = int(m.group(1)), int(m.group(2))
                m = re.match(r"^T([12]) (-?\d+)\s+A[12] (\d+)$", body)
                if m:
                    if m.group(1) == "1":
                        T1, A1 = int(m.group(2)), int(m.group(3))
                    else:
                        T2, A2 = int(m.group(2)), int(m.group(3))
                continue
            m = re.match(r"^(\([^)]*\))\s+(\S+)$", s)
            if not m:
                continue
            label, val = m.group(1), m.group(2)
            if label == "(- - -)":
                a, _, b = val.partition("/")
                l_sum, total = float(a), float(b)
                continue
            lm = re.match(r"^\(- (\d+) -\)$", label)
            if lm:
                if int(lm.group(1)) != len(ldist):
                    raise ValueError("%s: l rows out of order at %s" % (path, label))
                ldist.append(float(val))
            else:
                counts[label] = float(val)
    if None in (A, Z, T1, T2, A1, A2, l_sum):
        raise ValueError("%s: not a Pairs table" % path)
    return Pairs(A, Z, T1, T2, A1, A2, counts, ldist, l_sum, total, read_header(path), path)


def load_channels(directory, kind="dens", name=None, selection=None):
    """Read all files of a run in ``directory`` into {channel: Distribution|Wigner|Density}.

    ``kind`` is ``"dens"``, ``"wigner"`` or ``"obdens"`` (tree layout only); ``name`` restricts to one nucleus name. ``directory`` is the output directory of the
    legacy layout or a run directory ``<name>/<tag>`` of the tree layout (see ``find_run``). ``selection``: the files of
    this selection of pair states (``{"nA": 0, "S": 1}``, tree layout only; default: the files with all states)."""
    prefix, tree_prefix, reader = {"dens": ("dens_iso_ob", "obmd.", read_distribution), "wigner": ("wigner_iso_ob", "obwd.", read_wigner),
                                   "obdens": ("obdens.", "obdens.", read_density)}[kind]
    res = {}
    for fn in sorted(os.listdir(directory)):
        if not (fn.startswith(prefix) or (fn.startswith(tree_prefix) and fn.endswith(".dat"))):
            continue
        try:
            meta = parse_filename(os.path.join(directory, fn))
        except ValueError:
            continue
        if name is not None and meta["name"] != name or meta.get("selection", "") != selection_tag(selection):
            continue
        res[meta["channel"]] = reader(os.path.join(directory, fn))
    return res


def find_run(outdir, name, tag=None):
    """Run directory ``<outdir>/<name>/<tag>`` of the tree layout (``layout=tree``). Without ``tag`` the directory must be unique."""
    base = os.path.join(outdir, name)
    tags = sorted(d for d in os.listdir(base) if os.path.isdir(os.path.join(base, d))) if tag is None else [tag]
    if len(tags) != 1:
        raise ValueError("%s: expected one run directory, found %s" % (base, tags))
    return os.path.join(base, tags[0])
