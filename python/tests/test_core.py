"""Tests of the compiled module (``lca.Nucleus``) against the drivers. ctest sets LCA_REQUIRE_CORE: 1 (built with -DNMD_PYTHON=ON) = a missing
module is an error, 0 = skip."""
import os
import re
import tempfile
import threading
import unittest

import numpy as np

import lca
from lca import io as lio, nucleus

REQUIRE = os.environ.get("LCA_REQUIRE_CORE")
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


@unittest.skipIf(REQUIRE == "0" or (REQUIRE != "1" and not nucleus.available()), "compiled module not built (-DNMD_PYTHON=ON)")
class TestCore(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory(prefix="lca_core_")
        cls.addClassCleanup(tmp.cleanup)
        cls.cache = tmp.name

    def nucleus(self, A, Z, name=None, threads=2):
        return lca.Nucleus(A, Z, name, threads=threads, cache=self.cache)

    def compare(self, new, old, columns=lio.COLUMNS):
        """Every channel and column against the driver files, printed with 4 significant digits (norms: 6)."""
        self.assertEqual(list(new), list(lca.CHANNELS))
        for ch in lca.CHANNELS:
            np.testing.assert_allclose(new[ch].k, old[ch].k, atol=1e-6)
            for c in columns:
                x, y = getattr(new[ch], c), getattr(old[ch], c)
                self.assertEqual(x.shape, y.shape)
                np.testing.assert_allclose(x, y, rtol=5.1e-4, atol=1e-15, err_msg="%s %s" % (ch, c))
            for n, v in old[ch].norms.items():
                self.assertAlmostEqual(new[ch].norms[n], v, delta=1e-5 * abs(v), msg="%s norm %s" % (ch, n))
            for key in ("hard", "central", "tensor", "spinisospin", "a", "b", "qmax", "channel"):
                self.assertEqual(new[ch].meta[key], old[ch].meta[key], key)
            self.assertAlmostEqual(new[ch].meta["nu"], old[ch].meta["nu"], places=12)
            self.assertNotIn("qmax", new[ch].provenance)   # has no effect
            for key in ("A", "Z", "name", "central correlation function", "a", "b"):
                self.assertEqual(new[ch].provenance[key], old[ch].provenance[key], key)

    def test_distributions_match_the_drivers(self):
        """Li7: all channels differ (N != Z)."""
        n = self.nucleus(7, 3, "Li7")
        other = dict(central="vmc", correlations=["central", "tensor"], a=40., b=-0.36, qmax=6)
        with lca.Runner(threads=2) as r:
            self.compare(n.obmd(), r.obmd(7, 3, "Li7"))
            self.compare(n.obmd(**other), r.obmd(7, 3, "Li7", **other))
            new, old = n.obwd(), r.obwd(7, 3, "Li7")
            self.compare(new, old)
            for ch in lca.CHANNELS:
                np.testing.assert_allclose(new[ch].r, old[ch].r, rtol=5.1e-4)
                self.assertAlmostEqual(new[ch].norm, old[ch].norm, delta=1e-5)
            kin, ref = n.kinenergy(**{k: v for k, v in other.items() if k != "qmax"}), r.kinenergy(7, 3, "Li7", "vmc", other["a"], other["b"], "central,tensor")
            for ch in lio.KIN_CHANNELS:
                for c in lio.KIN_COLUMNS:
                    self.assertAlmostEqual(kin[ch][c], ref[ch][c], delta=2e-4, msg="%s %s" % (ch, c))

    def compare_pairs(self, new, old):
        """Pair types, columns, norms and values against the driver files (6 significant digits; norms 9)."""
        self.assertEqual(sorted(new), sorted(old))
        for pairs, ref in old.items():
            d = new[pairs]
            self.assertEqual((d.pairs, d.columns, d.normalisation, d.selection, d.measured), (ref.pairs, ref.columns, ref.normalisation, ref.selection, ref.measured))
            np.testing.assert_allclose(d.k, ref.k, rtol=1e-5, atol=1e-12)
            if ref.P is None:
                self.assertIsNone(d.P)
            else:
                np.testing.assert_allclose(d.P, ref.P, rtol=1e-5, atol=1e-12)
            self.assertEqual(list(d.integrals), list(ref.integrals))
            for name, value in ref.integrals.items():
                self.assertAlmostEqual(d.integrals[name], value, delta=1e-8 * max(1., abs(value)), msg=name)
            self.assertAlmostEqual(d.pair_norm, ref.pair_norm, delta=1e-8)
            self.assertEqual(sorted(d.triplets), sorted(ref.triplets))
            for name, t in ref.triplets.items():
                self.assertEqual(d.triplets[name]["columns"], t["columns"])
                for key in ("fraction", "norm"):
                    self.assertAlmostEqual(d.triplets[name][key], t[key], delta=1e-8, msg="%s %s" % (name, key))
            for how in ("none", "pair", "triplet"):
                x, y = (d, ref) if how == "none" else (d.normalise(how), ref.normalise(how))
                for column in y.columns:   # interference terms that vanish are noise of 1e-14
                    # odd multipoles: the sum of channels with opposite signs, each printed with 6 digits
                    atol = 1e-6 * np.max(np.abs(y[column])) if re.match(r"(mf|corr|3b)[13](\[|$)", column) else 1e-10
                    np.testing.assert_allclose(x[column], y[column], rtol=2e-5, atol=atol, err_msg="%s %s %s" % (pairs, column, how))

    def test_pair_distributions_match_the_drivers(self):
        """Li7: pp, nn and np all differ (N != Z)."""
        n = self.nucleus(7, 3, "Li7")
        with lca.Runner(threads=2) as r:
            self.compare_pairs(n.tbmd_rel(), r.tbmd_rel(7, 3, "Li7"))
            self.compare_pairs(n.tbmd_rel(central="vmc", correlations="central,tensor", a=40., b=20., selection={"lA": 0, "S": 1}, k=np.arange(11) * 0.3, terms=False, triplets=False, parts="2b"),
                               r.tbmd_rel(7, 3, "Li7", "vmc", correlations="central,tensor", a=40, b=20, lA=0, S=1, kmax=3, kstep=0.3, terms="no", triplets="no", parts="2b"))
            grid = dict(k=np.arange(7) * 0.5, P=np.arange(5) * 0.4)
            options = dict(kmax=3, kstep=0.5, Pmax=1.6, Pstep=0.4)
            self.compare_pairs(n.tbmd_td(Kmax=2, angles=(90, 0, 30, 30), terms=True, **grid), r.tbmd_td(7, 3, "Li7", Kmax=2, angles="0,30,90", terms="yes", **options))
            odd = n.tbmd_td(Kmax=3, odd=True, angles=(30, 150), **grid)
            self.compare_pairs(odd, r.tbmd_td(7, 3, "Li7", Kmax=3, odd="yes", angles="30,150", **options))
            self.compare_pairs(n.tbmd_td(separation=2.5, **grid), r.tbmd_td(7, 3, "Li7", separation=2.5, **options))
            self.compare_pairs(n.tbmd_td(parts="3b", central="vmc", **grid), r.tbmd_td(7, 3, "Li7", "vmc", parts="3b", **options))
            self.compare_pairs(n.tbmd_td(measured={"S": 1, "T": 0}, selection={"S": 1}, **grid), r.tbmd_td(7, 3, "Li7", measured_S=1, measured_T=0, S=1, **options))
            self.compare_pairs(n.tbmd_rel(measured={"S": 0}, parts="2b"), r.tbmd_rel(7, 3, "Li7", measured_S=0, parts="2b"))
            self.compare_pairs({p: d for p, d in n.tbmd_td().items()}, r.tbmd_td(7, 3, "Li7"))

    def test_correlation_functions(self):
        """The n(k, P = 0) of a T = 0 pair of 4He in closed form: 0s state times the functions, S and D wave (sees the argument, signs and factors)."""
        k, r = np.arange(9) * 0.5, np.arange(1, 1601) * 0.01
        nu = 938 * (45 * 4**(-1 / 3) - 25 * 4**(-2 / 3)) / 197.327**2
        phi = np.exp(-nu * r**2 / 4)
        x = np.outer(np.maximum(k, 1e-3), r)
        j0, j2 = np.sin(x) / x, (3 / x**2 - 1) * np.sin(x) / x - 3 * np.cos(x) / x**2
        for central in ("hardcore", "vmc"):
            f = lca.correlation_functions(r, central=central)
            s, d = 1 + f["central"] - 3 * f["spinisospin"], -3 * np.sqrt(8) * f["tensor"]
            expected = (j0 @ (r**2 * phi * s))**2 + (j2 @ (r**2 * phi * d))**2
            n = self.nucleus(4, 2, "He4").tbmd_td(k=k, P=[0.], central=central, parts="2b")
            n = (n["np"]["total"] - n["pp"]["total"])[0]
            np.testing.assert_allclose(n / n[0], expected / expected[0], rtol=1e-4)
        self.assertEqual(lca.correlation_functions(1.).keys(), {"central", "tensor", "spinisospin"})
        with self.assertRaises(ValueError):
            lca.correlation_functions([1.], central="none")

    def test_separation(self):
        """The part of the close pairs grows to everything, also with the norm divided out; the other columns do not change."""
        n = self.nucleus(7, 3, "Li7")
        grid = dict(k=np.arange(7) * 0.5, P=np.arange(5) * 0.4)
        plain, near, far = n.tbmd_td(**grid), n.tbmd_td(separation=1.5, **grid), n.tbmd_td(separation=20., **grid)
        for pairs in ("pp", "nn", "np"):
            self.assertEqual(list(near[pairs].columns), list(plain[pairs].columns) + ["mf_close", "corr_close"])
            for column in plain[pairs].columns:   # sums of threads: not bit-identical
                np.testing.assert_allclose(near[pairs][column], plain[pairs][column], rtol=1e-9, atol=1e-12)
            a, b = near[pairs].normalise("pair"), far[pairs].normalise("pair")
            for part in ("mf", "corr"):
                np.testing.assert_allclose(b[part + "_close"], b[part], rtol=1e-6, atol=1e-8 * np.abs(b[part]).max())
            self.assertLess(a["mf_close"][0, 0], 0.7 * a["mf"][0, 0])

    def test_odd_multipoles(self):
        """np pairs of 7Li with k = (k_n - k_p)/2: sum rule for the kinetic energies, the average over theta and 180 - theta; pp unchanged."""
        n = self.nucleus(7, 3)
        k, P = np.arange(41) * 0.1, np.arange(41) * 0.125
        grid = dict(k=k, P=P, angles=(30, 150))
        odd, even = n.tbmd_td(Kmax=3, odd=True, **grid), n.tbmd_td(Kmax=2, **grid)
        d, e = odd["np"], even["np"]
        # int kP n_1/3 = NZ/2 (<p^2>_n - <p^2>_p); mean field: protons (2*3/2 + 5/2)/3, neutrons (2*3/2 + 2*5/2)/4 nu
        nu = 938. * (45. * 7 ** (-1. / 3) - 25. * 7 ** (-2. / 3)) / 197.327 ** 2
        moment = np.sum(d["mf1"] * k ** 3 * P[:, None] ** 3) * 0.1 * 0.125 / 3
        self.assertAlmostEqual(moment, 12 * 0.5 * (2. - 11. / 6) * nu, delta=2e-4)
        for column in ("mf", "corr", "3b"):
            np.testing.assert_allclose(d[column], e[column], rtol=1e-12)
            np.testing.assert_allclose(0.5 * (d[column + "@30"] + d[column + "@150"]), e[column + "@30"], rtol=1e-9, atol=1e-15)
        self.assertGreater(np.max(np.abs(d["total@30"] - d["total@150"])), 1e-3 * np.max(d["total@30"]))
        self.assertIn("3b1[np+p]", d.columns)
        self.assertNotIn("mf1", odd["pp"].columns)
        self.assertEqual(list(odd["pp"].columns), list(even["pp"].columns))
        normalised = d.normalise("triplet")
        np.testing.assert_allclose(normalised["mf1"] / normalised["mf"], d["mf1"] / d["mf"], rtol=1e-12)

    def test_centre_of_mass_and_charge(self):
        n, free = lca.Nucleus(7, 3, "Li7", cm=True), lca.Nucleus(7, 3, "Li7")
        with lca.Runner() as r:
            files = r.obdens(7, 3, "Li7", cm=True, charge=True)
            kin = r.kinenergy(7, 3, "Li7", cm=True)
            momentum = r.obmd(7, 3, "Li7", cm=True)
            wigner = r.obwd(7, 3, "Li7", cm=True, kmax=1., kstep=0.25, rmax=4., rstep=1.)
        rest = n.obwd(kmax=1., kstep=0.25, rmax=4., rstep=1.)
        self.compare(rest, wigner)
        self.assertTrue(wigner["all_p"].meta["cm"])
        self.assertGreater(rest["all_p"].mf[0, 0], 1.05 * free.obwd(kmax=1., kstep=0.25, rmax=4., rstep=1.)["all_p"].mf[0, 0])
        charge = n.charge()
        self.assertTrue(files["charge"].meta["cm"] and charge.meta["cm"] and not free.obmd()["all"].meta["cm"])
        np.testing.assert_allclose(files["charge"].total, charge.total, rtol=2e-3, atol=1e-9)
        np.testing.assert_allclose(files["all_p"].total, n.obdens()["all_p"].total, rtol=2e-3, atol=1e-9)
        np.testing.assert_allclose(momentum["all_n"].total, n.obmd()["all_n"].total, rtol=2e-3, atol=1e-9)
        self.assertAlmostEqual(kin["all_p"]["T_LCA"], n.kinenergy()["all_p"]["T_LCA"], 5)
        self.assertAlmostEqual(charge.integral(), 3., 4)
        self.assertAlmostEqual(charge.rms(), charge.meta["charge_radius"]["LCA3"], 3)
        nu = charge.meta["nu"]
        for species in ("all", "p", "n"):
            for kind in ("IPM", "LCA3"):
                self.assertAlmostEqual(free.radius()[species][kind] ** 2 - n.radius()[species][kind] ** 2, 1.5 / (7 * nu), 10)
        ws = lca.Nucleus(7, 3, meanfield="ws", cm=True)
        for wrong in (lambda: lca.Nucleus(2, 1, meanfield="ws", cm=True).obdens(), lambda: lca.Nucleus(2, 1, meanfield="ws", cm=True).obmd(), lambda: ws.obmd_shells(selection={"S": 1}),
                      lambda: lca.Nucleus(2, 1, meanfield="ws", cm=True).obmd_shells(), lambda: lca.Nucleus(2, 1, meanfield="ws", cm=True).tbmd_td(k=[1.], P=[1.], selection={"S": 1}), lambda: lca.Nucleus(2, 1, meanfield="ws", cm=True).obwd(), lambda: lca.Nucleus(2, 1, cm=True).obwd(), lambda: lca.Nucleus(2, 1, cm=True).obmd_shells(),
                      lambda: lca.Nucleus(2, 1, cm=True).tbmd_td(k=[1.], P=[1.])):
            self.assertRaises((ValueError, RuntimeError), wrong)

    def test_wigner_at_rest_woods_saxon(self):
        """obwd with cm and Woods-Saxon functions: driver and Python agree, the integral over r is obmd with cm."""
        n, grid = lca.Nucleus(4, 2, "He4", meanfield="ws", cm=True), dict(kmax=1., kstep=0.5, rmax=12., rstep=0.25)
        w, momentum = n.obwd(**grid), n.obmd(kmax=1., kstep=0.5)
        with lca.Runner() as r:
            self.compare(w, r.obwd(4, 2, "He4", meanfield="ws", cm=True, **grid))
        p = w["all_p"]
        self.assertIn("approximately", p.provenance["centre of mass"])
        np.testing.assert_allclose((p.r ** 2 * p.total).sum(axis=1) * 0.25, momentum["all_p"].total, rtol=1e-5)

    def test_parts_at_rest(self):
        """cm with a selection of pair states and with the split by shells: files and Python results agree, the parts add up."""
        n = lca.Nucleus(7, 3, "Li7", cm=True)
        selection = {"S": 1}
        with lca.Runner() as r:
            momentum = r.obmd(7, 3, "Li7", cm=True, selection=selection)["all_p"]
            density = r.obdens(7, 3, "Li7", cm=True, selection=selection)["all_p"]
            r.obmd(7, 3, "Li7", cm=True, shells="yes", outdir=r.workdir)
            path = lca.io.find_run(r.workdir, "Li7", "hardcore_all_a45_b25_cm")
            k, columns = lca.read_shell_columns(os.path.join(path, "obmd_shells.all_p.dat"))
            with open(os.path.join(path, "obmd_shells.dat")) as f:
                self.assertIn("Relative to the centre of mass", f.read())
        np.testing.assert_allclose(momentum.total, n.obmd(selection=selection)["all_p"].total, rtol=2e-3, atol=1e-9)
        np.testing.assert_allclose(density.total, n.obdens(selection=selection)["all_p"].total, rtol=2e-3, atol=1e-9)
        parts = [n.obmd(selection={"S": S})["all_p"].total for S in (0, 1)]
        np.testing.assert_allclose(sum(parts), n.obmd()["all_p"].total, rtol=1e-9)
        split = n.obmd_shells()
        np.testing.assert_allclose(sum(part["total"] for name, part in split.shells.items() if name[0] == "p"), n.obmd()["all_p"].total, rtol=1e-9)
        np.testing.assert_allclose(columns["p0s1/2"]["mf"], split.shells["p0s1/2"]["mf"], rtol=2e-3, atol=1e-9)
        self.assertAlmostEqual(sum(split.numbers[key] for key in split.numbers if key[0] == "np_p"), 12., 7)

    def test_woods_saxon_parts_at_rest(self):
        """cm with Woods-Saxon functions for a selection and for the split by shells: files and Python results agree, the parts add up."""
        n = lca.Nucleus(4, 2, "He4", meanfield="ws", cm=True)
        with lca.Runner() as r:
            density = r.obdens(4, 2, "He4", cm=True, meanfield="ws", selection={"S": 1})["all_p"]
            r.obmd(4, 2, "He4", cm=True, meanfield="ws", shells="yes", outdir=r.workdir)
            path = lca.io.find_run(r.workdir, "He4", "hardcore_all_a45_b25_ws_cm")
            k, columns = lca.read_shell_columns(os.path.join(path, "obmd_shells.all_p.dat"))
            with open(os.path.join(path, "obmd_shells.dat")) as f:
                self.assertIn("This division is an approximation", f.read())
        parts = [n.obdens(selection={"S": S})["all_p"] for S in (0, 1)]
        np.testing.assert_allclose(density.total, parts[1].total, rtol=2e-3, atol=1e-9)
        np.testing.assert_allclose(parts[0].total + parts[1].total, n.obdens()["all_p"].total, rtol=1e-9, atol=1e-10)
        split = n.obmd_shells()
        self.assertIn("approximately", split.header["provenance"]["centre of mass"])
        np.testing.assert_allclose(columns["p0s1/2"]["mf"], split.shells["p0s1/2"]["mf"], rtol=2e-3, atol=1e-9)
        np.testing.assert_allclose(split.shells["p0s1/2"]["mf"], n.obmd()["all_p"].mf, rtol=1e-6, atol=1e-9)

    def test_woods_saxon_at_rest(self):
        """cm with Woods-Saxon functions: the files of the drivers and the Python results agree, tbmd_rel does not change."""
        n = lca.Nucleus(4, 2, "He4", meanfield="ws", cm=True)
        with lca.Runner() as r:
            momentum = r.obmd(4, 2, "He4", meanfield="ws", cm=True)
            pairs = r.tbmd_td(4, 2, "He4", meanfield="ws", cm="yes", kmax=2., kstep=0.5, Pmax=1., Pstep=0.5)
        self.assertIn("exactly from the mean field", momentum["all_p"].provenance["centre of mass"])
        self.assertEqual(momentum["all_p"].provenance["centre of mass"], n.obmd()["all_p"].provenance["centre of mass"])
        np.testing.assert_allclose(momentum["all_p"].total, n.obmd()["all_p"].total, rtol=2e-3, atol=1e-9)
        k, P = np.arange(5) * 0.5, np.arange(3) * 0.5
        with lca.Runner() as r:
            kinetic = r.kinenergy(4, 2, "He4", meanfield="ws", cm=True)
            density = r.obdens(4, 2, "He4", meanfield="ws", cm=True)["all_p"]
        moving, own = lca.Nucleus(4, 2, "He4", meanfield="ws"), n.kinenergy()
        self.assertIn("second moments", kinetic.provenance["centre of mass"])
        self.assertEqual(kinetic.provenance["centre of mass"], own.provenance["centre of mass"])
        rho = n.obdens()["all_p"]
        self.assertIn("exactly from the mean field", density.provenance["centre of mass"])
        self.assertEqual(density.provenance["centre of mass"], rho.provenance["centre of mass"])
        np.testing.assert_allclose(density.total, rho.total, atol=1e-3 * rho.total[0])
        self.assertAlmostEqual(rho.integral(), 2., delta=1e-4)
        self.assertAlmostEqual(n.charge().integral(), 2., delta=1e-4)
        for column in ("T_IPM", "T_LCA"):
            self.assertAlmostEqual(kinetic["all"][column], own["all"][column], delta=1e-4)
        self.assertAlmostEqual(moving.kinenergy()["all"]["T_IPM"] - own["all"]["T_IPM"], 3.516, delta=0.002)
        self.assertAlmostEqual(n.radius()["p"]["IPM"], 1.59937, delta=1e-5)
        both, free = n.tbmd_td(k=k, P=P)["np"], lca.Nucleus(4, 2, "He4", meanfield="ws").tbmd_td(k=k, P=P)["np"]
        np.testing.assert_allclose(pairs["np"]["total"], both["total"], rtol=1e-3, atol=1e-9)
        self.assertTrue(np.all(both["total"][0] > 2.4 * free["total"][0]))
        np.testing.assert_allclose(n.tbmd_rel(k=k)["np"]["total"], lca.Nucleus(4, 2, "He4", meanfield="ws").tbmd_rel(k=k)["np"]["total"], rtol=1e-10)

    def test_pairs_at_rest(self):
        """n2(k, P) with cm: another shape in P, the same integral over P and the same n2(k)."""
        n, free = lca.Nucleus(7, 3, "Li7", cm=True), lca.Nucleus(7, 3, "Li7")
        k, P = np.array([0.5, 1.5]), np.linspace(0., 12., 121)
        a, b = n.tbmd_td(k=k, P=P), free.tbmd_td(k=k, P=P)
        for pairs in ("pp", "nn", "np"):
            x, y = a[pairs], b[pairs]
            self.assertGreater(x["mf"][0, 0], 1.2 * y["mf"][0, 0])
            for column in ("mf", "corr", "3b", "total"):
                np.testing.assert_allclose((x[column] * P[:, None] ** 2).sum(axis=0), (y[column] * P[:, None] ** 2).sum(axis=0), rtol=1e-4)  # equal steps
            np.testing.assert_allclose(n.tbmd_rel(k=k)[pairs]["total"], free.tbmd_rel(k=k)[pairs]["total"], rtol=1e-10)
            self.assertEqual(x.pair_norm, y.pair_norm)
        self.assertIn("centre of mass", a["np"].provenance)
        with lca.Runner() as r:
            f = r.tbmd_td(7, 3, "Li7", cm="yes", kmax=2, kstep=0.5, Pmax=2, Pstep=0.5)["np"]
        m = n.tbmd_td(k=np.arange(5) * 0.5, P=np.arange(5) * 0.5)["np"]
        np.testing.assert_allclose(f["total"], m["total"], atol=1e-5 * m["total"].max())
        self.assertEqual(f.provenance["centre of mass"], m.provenance["centre of mass"])

    def test_density(self):
        """rho(r) against the driver files (4 digits), its moments against norms and radii, a selection, wrong values."""
        n = self.nucleus(7, 3, "Li7")
        rho = n.obdens(central="vmc", b=20.)
        with lca.Runner(threads=2) as r:
            for ref, new in ((r.obdens(7, 3, "Li7", "vmc", b=20), rho), (r.obdens(7, 3, "Li7", rmax=6, rstep=0.25, selection={"lA": 1, "S": 1}), n.obdens(r=np.arange(25) * 0.25, selection={"lA": 1, "S": 1}))):
                self.assertEqual(sorted(ref), sorted(lio.CHANNELS))
                for ch in ref:
                    np.testing.assert_allclose(new[ch].r, ref[ch].r, atol=1e-12)
                    for c in lio.COLUMNS:
                        np.testing.assert_allclose(new[ch].columns[c], ref[ch].columns[c], rtol=6e-4, atol=1e-12, err_msg="%s %s" % (ch, c))
        self.assertAlmostEqual(rho["all_p"].integral(), 3., delta=1e-6)
        self.assertAlmostEqual(rho["all_n"].integral(), 4., delta=1e-6)
        radii = n.radius(central="vmc", b=20.)
        self.assertAlmostEqual(rho["all"].rms(), radii["all"]["LCA3"], delta=1e-6)
        self.assertAlmostEqual(rho["all"].rms("mf"), radii["all"]["IPM"], delta=0.05)
        for wrong in (dict(r=[]), dict(r=[2., 1.]), dict(r=[21.]), dict(r=[-1.]), dict(selection={"S": 2})):
            with self.assertRaises(ValueError, msg=str(wrong)):
                n.obdens(**wrong)

    def test_measured_pair(self):
        """S and T of the measured pair: sums for every column, integrals, normalisation of all states, exchange symmetry."""
        n = self.nucleus(7, 3)
        k = np.linspace(0., 10., 201)
        full = n.tbmd_rel(k=k)
        parts = {(S, T): n.tbmd_rel(k=k, measured={"S": S, "T": T}) for S in (0, 1) for T in (0, 1)}
        for pairs, ref in full.items():
            for column in ref.columns:
                np.testing.assert_allclose(sum(p[pairs][column] for p in parts.values()), ref[column], atol=1e-10 * np.max(np.abs(ref["total"])), err_msg=pairs + column)
        for (S, T), p in parts.items():
            for pairs, d in p.items():
                self.assertEqual(d.measured, "mS=%d mT=%d" % (S, T))
                self.assertEqual(d.pair_norm, full[pairs].pair_norm)
                self.assertAlmostEqual(d.integral("3b"), d.integrals["3b"], delta=1e-3 * max(d.integrals["3b"], 1e-6))
                if T == 0 and pairs != "np":
                    self.assertEqual(np.max(np.abs(d["total"])), 0.)
            if S == T:  # odd orbital momentum of the measured pair: nothing at k = 0, except for the part quadratic in the correlation operator (positive), see the manual
                self.assertLess(abs(p["np"]["mf"][0] + p["np"]["corr"][0]), 1e-9 * full["np"]["mf"][0])
                self.assertTrue(0. < p["np"]["3b"][0] < 3e-3 * full["np"]["total"][0])
        with self.assertRaises(ValueError):
            lca.add_pairs([parts[0, 0]["np"], parts[0, 1]["np"]])
        def compare(each, single):  # "each": the same from one calculation
            self.assertEqual(each["np"].provenance, single["np"].provenance)
            self.assertEqual(each["np"].integrals.keys(), single["np"].integrals.keys())
            for column in single["np"].columns:
                np.testing.assert_allclose(each["np"][column], single["np"][column], atol=1e-11 * np.max(np.abs(single["np"]["total"])), err_msg=column)
        together = n.tbmd_rel(k=k, measured={"S": "each", "T": "each"})
        self.assertEqual(list(together), [(0, 0), (0, 1), (1, 0), (1, 1)])
        for chosen in parts:
            compare(together[chosen], parts[chosen])
        small = dict(k=[0.5, 2.], P=[0.3, 1.])
        together = n.tbmd_td(measured={"S": "each"}, **small)
        self.assertEqual(list(together), [(0, None), (1, None)])
        compare(together[1, None], n.tbmd_td(measured={"S": 1}, **small))
        with self.assertRaises(ValueError):
            n.tbmd_td(measured={"T": "each"}, Kmax=1, odd=True, **small)

    def test_pair_grids_and_norms(self):
        """Any ascending list of points; the integral on a good grid is the number of pairs for both ways to normalise."""
        n = self.nucleus(7, 3)
        k = np.concatenate([np.linspace(0., 3., 61), np.linspace(3.1, 10., 47)])
        rel = n.tbmd_rel(k=k)
        points = [0.05, 1., 3.1]
        few = n.tbmd_rel(k=points)
        for pairs, number in (("pp", 3), ("nn", 6), ("np", 12)):
            self.assertEqual(rel[pairs].integrals["mf"], number)
            for how in ("pair", "triplet"):
                self.assertAlmostEqual(rel[pairs].normalise(how).integral(), number, delta=2e-3 * number)
            for i, x in enumerate(points):
                np.testing.assert_allclose(few[pairs]["total"][i], rel[pairs]["total"][int(np.argmin(abs(k - x)))], rtol=1e-9)
        P = np.array([0.3, 1.1])
        td = n.tbmd_td(k=points, P=P, angles=(90,))["np"]
        self.assertEqual(td["total@90"].shape, (2, 3))
        np.testing.assert_allclose(td["total"][1], n.tbmd_td(k=points, P=[1.1])["np"]["total"][0], rtol=1e-9)
        everything = lca.add_pairs(d.normalise() for d in rel.values())
        self.assertAlmostEqual(everything.integral(), 21., delta=0.05)

    def test_mean_field_and_pair_numbers(self):
        """correlations="none": norm 1, the distribution integrates to Z and N. Pairs: all of them, and in the state n = l = 0 (pair counting)."""
        n = self.nucleus(9, 4)
        self.assertAlmostEqual(n.norms(correlations="none")["total"]["total"], 1., delta=1e-9)
        m = n.obmd(correlations="none", kmax=10.)
        for channel, number in (("all_p", 4), ("all_n", 5)):
            self.assertAlmostEqual(m[channel].integrate("total") / (4 * np.pi), number, delta=1e-4)
            self.assertEqual(np.max(np.abs(m[channel].corr)), 0.)
        self.assertEqual(n.pair_numbers(), {"pp": 6., "nn": 10., "np": 20.})
        # n = l = 0: 10B, 40Ca and 48Ca equal the table of the owner's CaFe analysis (2025), which has 4.16 for 12C (small coefficients left out)
        for (A, Z), (pp, np_) in {(10, 5): (37 / 12, 13.), (12, 6): (25 / 6, 52 / 3), (40, 20): (23.125, 92.5), (48, 20): (23.125, 111.)}.items():
            counted = self.nucleus(A, Z).pair_numbers({"nA": 0, "lA": 0, "nB": 0, "lB": 0})
            self.assertAlmostEqual(counted["pp"], pp, delta=1e-6)
            self.assertAlmostEqual(counted["np"], np_, delta=1e-6)

    def test_pair_states(self):
        """Pair counting by shells against ``pair_numbers`` (two-body distribution) for both mean fields, and against numbers that follow by hand."""
        for meanfield in ("ho", "ws"):
            n = lca.Nucleus(13, 6, cache=self.cache, meanfield=meanfield)
            for state in ({}, {"n": 0, "l": 0}, {"l": 1}, {"S": 1, "T": 0}, {"n": 1, "l": 0, "S": 0}):
                selection = {key + side if key in "nl" else key: value for key, value in state.items() for side in "AB"}
                numbers, reference = n.shell_pair_numbers(**state), n.pair_numbers(selection)
                for kind in ("pp", "nn", "np"):
                    self.assertAlmostEqual(sum(x for key, x in numbers.items() if key[0] == kind), reference[kind], delta=2e-3 if meanfield == "ws" else 1e-9, msg=str((meanfield, kind, state)))
        n = self.nucleus(13, 6)
        every, waves = n.shell_pair_numbers(), n.shell_pair_numbers(l=0)
        for key, number in {("pp", "0s1/2", "0s1/2"): 1., ("np", "0s1/2", "0p3/2"): 8., ("nn", "0p3/2", "0p1/2"): 4., ("np", "0p1/2", "0p3/2"): 4., ("nn", "0p3/2", "0p3/2"): 6.}.items():
            self.assertAlmostEqual(every[key], number, delta=1e-9)
        self.assertAlmostEqual(waves["np", "0s1/2", "0s1/2"], 4., delta=1e-9)    # both nucleons in 0s: no other wave
        self.assertAlmostEqual(waves["np", "0s1/2", "0p3/2"], 4., delta=1e-9)    # one quantum: in the relative or in the c.m. motion
        self.assertAlmostEqual(sum(row["pairs"] for row in n.pair_states() if row["type"] == "np" and row["shell2"] == "0s1/2" and row["shell1"] == "0s1/2" and row["S"] == 1), 3., delta=1e-9)
        with self.assertRaises(ValueError):
            n.shell_pair_numbers(L=0)

    def test_pair_errors(self):
        n = self.nucleus(4, 2)
        for wrong in (dict(k=[]), dict(k=[1., 0.5]), dict(k=[-0.1, 1.]), dict(k=[1., 10.5]), dict(k=[float("nan")]), dict(k=1.), dict(k=[1.], parts="4b"),
                      dict(k=[1.], selection={"S": 2}), dict(k=[1.], selection={"x": 0}), dict(k=[1.], measured={"S": 2}), dict(k=[1.], measured={"l": 0})):
            with self.assertRaises(ValueError, msg=str(wrong)):
                n.tbmd_rel(**wrong)
        for wrong in (dict(P=[]), dict(P=[2., 1.]), dict(P=[25.]), dict(Kmax=3), dict(odd=True), dict(odd=True, Kmax=1, measured={"T": 1}), dict(Kmax=-2), dict(angles=(200.,)), dict(angles=range(21)), dict(separation=-1.), dict(separation=25.), dict(separation=2., parts="3b"),
                      dict(k=np.linspace(0, 5, 501), P=np.linspace(0, 5, 501))):
            with self.assertRaises(ValueError, msg=str(wrong)):
                n.tbmd_td(**dict(dict(k=[1.], P=[1.]), **wrong))

    def test_norms_and_radii(self):
        n = self.nucleus(9, 4)
        ref = lca.read_norms(os.path.join(REPO, "results", "norms.dat"))[(9, 4)]
        norms = n.norms()
        weight = {"p": 4. / 9, "n": 5. / 9}   # norms.dat has these two per proton / neutron, norms() and the file headers per nucleon
        for name, v in ref.items():
            self.assertAlmostEqual(norms["total"][name] / weight.get(name, 1.), v, delta=5.1e-5, msg=name)
        for name in lio.NORM_NAMES:
            self.assertAlmostEqual(norms["mf"][name] + norms["corr"][name], norms["total"][name], delta=1e-12)
        self.assertAlmostEqual(n.norms(correlations="central")["mf"]["total"], 1., delta=1e-9)
        rms = lca.read_rms(os.path.join(REPO, "test", "reference", "rms4_light.txt"))
        for A, Z in ((4, 2), (9, 4)):
            radii, row = self.nucleus(A, Z).radius(), rms[("hard", A, Z)]
            for s in ("all", "p", "n"):
                for column in ("IPM", "LCA3"):
                    self.assertAlmostEqual(radii[s][column], row[s + column], delta=2e-4, msg="%d %s %s" % (A, s, column))

    def test_grids(self):
        """A grid that is not the default: directory name, digits of the files, values, compared with the drivers."""
        n = self.nucleus(4, 2)
        with lca.Runner(threads=2) as r:
            grid = dict(kmax=1., kstep=0.0125)
            mom, ref = n.obmd(**grid)["all"], r.obmd(4, 2, "He4", **grid)["all"]
            self.assertEqual(ref.meta["tag"], "hardcore_all_a45_b25_kmax1_kstep0.0125")
            self.assertEqual((ref.meta["kmax"], ref.meta["kstep"], ref.meta["rmax"]), (1., 0.0125, None))
            self.assertEqual(mom.meta["tag"], ref.meta["tag"])
            self.assertEqual(ref.provenance["momentum grid"], "81 points from 0 to 1 fm^-1, step 0.0125")
            np.testing.assert_allclose(ref.k, np.arange(81) * 0.0125, atol=1e-5)
            np.testing.assert_allclose(mom.total, ref.total, rtol=6e-4)
            grid = dict(kmax=1., kstep=0.5, rmax=1., rstep=0.0125)
            w, ref = n.obwd(**grid)["all"], r.obwd(4, 2, "He4", **grid)["all"]
            self.assertEqual(ref.columns["total"].shape, (3, 81))
            np.testing.assert_allclose(ref.r, np.arange(81) * 0.0125, atol=1e-5)
            np.testing.assert_allclose(w.columns["total"], ref.columns["total"], atol=6e-4 * w.columns["total"].max())
        for bad in (dict(kmax=21.), dict(kmax=0.), dict(kstep=0.), dict(kstep=float("nan"))):
            for method in (n.obmd, n.obwd):
                with self.assertRaises(ValueError, msg=str(bad)):
                    method(**bad)
        for bad in (dict(rmax=0.), dict(rstep=-1.), dict(rmax=25.), dict(kstep=0.01, rmax=10., rstep=0.01)):
            with self.assertRaises(ValueError, msg=str(bad)):
                n.obwd(**bad)

    def test_fitted_potential(self):
        """meanfield="wsfit" and own parameters of the potential."""
        fit = lca.Nucleus(4, 2, "He4", cache=self.cache, meanfield="wsfit", cm=True)
        parameters = fit._settings("vmc").woods_saxon()
        self.assertNotEqual(parameters, fit._settings().woods_saxon())   # not the same as for the hard core
        own = lca.Nucleus(4, 2, "He4", cache=self.cache, meanfield="ws", cm=True, potential=parameters)
        soft, hard = fit.obmd(central="vmc", kmax=2., kstep=0.5)["all"], fit.obmd(kmax=2., kstep=0.5)["all"]   # the functions are made again
        self.assertEqual(soft.meta["tag"], "vmc_all_a45_b25_wsfit_cm_kmax2_kstep0.5")
        self.assertEqual(soft.meta["meanfield"], "wsfit")
        np.testing.assert_allclose(own.obmd(central="vmc", kmax=2., kstep=0.5)["all"].mf, soft.mf, rtol=1e-12)
        self.assertGreater(np.max(abs(hard.mf / soft.mf - 1)), 1e-3)
        self.assertEqual(own.shell_energies(), fit.shell_energies(central="vmc"))
        with lca.Runner() as r:
            np.testing.assert_allclose(r.obmd(4, 2, "He4", central="vmc", kmax=2., kstep=0.5, meanfield="wsfit", cm=True)["all"].total, soft.total, rtol=2e-3)
        for wrong in (dict(meanfield="ws", potential={"depth": 50.}), dict(meanfield="ho", potential={"V": 50.}), dict(meanfield="ws", potential={"a": -1.})):
            with self.assertRaises(ValueError): lca.Nucleus(4, 2, **wrong)

    def test_woods_saxon(self):
        """The Woods-Saxon mean field: against the drivers, energies, the nucleus is made again for another a, and what is not there for it."""
        n = lca.Nucleus(7, 3, "Li7", threads=2, cache=self.cache, meanfield="ws", quanta=5)
        ho = self.nucleus(7, 3)
        with lca.Runner(threads=2) as r:
            new, old = n.obmd(kmax=2., kstep=0.5), r.obmd(7, 3, "Li7", kmax=2., kstep=0.5, meanfield="ws", quanta=5)
            self.compare(new, old)
            kin, ref = n.kinenergy(), r.kinenergy(7, 3, "Li7", meanfield="ws", quanta=5)
            for ch in lio.KIN_CHANNELS:
                self.assertAlmostEqual(kin[ch]["T_LCA"], ref[ch]["T_LCA"], delta=1e-6 * ref[ch]["T_LCA"])
        self.assertEqual(new["pp"].meta["tag"], "hardcore_all_a45_b25_ws_quanta5_kmax2_kstep0.5")
        self.assertEqual((new["pp"].meta["meanfield"], new["pp"].meta["quanta"]), ("ws", 5))
        self.assertIn("neutron", " ".join(old["pp"].provenance))
        energies = n.shell_energies()
        self.assertEqual(list(energies["n"]), ["0s1/2", "0p3/2"])
        self.assertLess(energies["n"]["0s1/2"], energies["n"]["0p3/2"])
        self.assertEqual(ho.shell_energies(), {"p": {}, "n": {}})
        self.assertGreater(abs(n.radius()["n"]["IPM"] - ho.radius()["n"]["IPM"]), 0.01)
        first = n.radius()
        n.radius(a=40.)
        self.assertAlmostEqual(n.radius()["p"]["LCA3"], first["p"]["LCA3"], places=9)
        pairs = n.tbmd_rel(k=[0.5, 1.], parts="2b")
        self.assertGreater(pairs["np"]["total"][0], 0.)
        whole = n.tbmd_rel(k=[0.5, 1.])
        np.testing.assert_allclose(whole["np"]["mf"] + whole["np"]["corr"], pairs["np"]["total"], rtol=1e-10)
        np.testing.assert_allclose(whole["np"]["total"] - pairs["np"]["total"], whole["np"]["3b"], rtol=1e-8)
        self.assertTrue((whole["np"]["3b"] > 0.).all())
        split = n.obmd_shells(kmax=2., kstep=0.5)
        protons = sum(split.shells[s]["total"] for s in split.shells if s.startswith("p"))
        np.testing.assert_allclose(protons, new["all_p"].total, rtol=5e-3)
        with self.assertRaises(lca.nucleus._core.Error): n.obmd_shells(selection=dict(S=1))
        with self.assertRaises(ValueError): lca.Nucleus(7, 3, meanfield="hf")
        with self.assertRaises(ValueError): lca.Nucleus(7, 3, quanta=8)

    def test_no_state_between_calculations(self):
        """The same numbers, whatever was calculated before with this or another nucleus."""
        fresh = self.nucleus(4, 2).obmd()["all"]
        n, m = self.nucleus(4, 2), self.nucleus(6, 3)
        n.obwd(central="vmc", a=38.)
        m.obmd(a=50.)
        n.kinenergy(correlations="central")
        again = n.obmd()["all"]
        np.testing.assert_allclose(again.total, fresh.total, rtol=1e-11)
        self.assertGreater(np.abs(n.obmd(a=38.)["all"].total - fresh.total).max(), 1e-3)   # the settings arrive

    def test_python_threads(self):
        """Calculations started at the same time wait for each other and do not mix."""
        n = self.nucleus(6, 3)
        a = [40., 45., 50., 55.]
        expected = [n.obmd(a=x)["all"].total for x in a]
        for _ in range(4):   # without the lock most rounds fail or crash
            n = self.nucleus(6, 3)   # nothing prepared yet: the first calculation builds the pair data
            results = [None] * len(a)
            start = threading.Barrier(len(a))

            def work(i):
                start.wait()
                results[i] = n.obmd(a=a[i])["all"].total
            workers = [threading.Thread(target=work, args=(i,)) for i in range(len(a))]
            for w in workers:
                w.start()
            for w in workers:
                w.join()
            for got, want in zip(results, expected):
                self.assertIsNotNone(got)
                np.testing.assert_allclose(got, want, rtol=1e-11)

    def test_arrays_are_independent(self):
        d = self.nucleus(2, 1).obmd()
        before = d["all"].total.copy()
        d["pp"].total[:] = -1.
        d["all"].mf[:] = -1.
        np.testing.assert_array_equal(d["all"].total, before)

    def test_split_by_shells(self):
        """obmd_shells against obmd (the parts add up), the files of the driver, and exact numbers of the mean field."""
        n = self.nucleus(7, 3, "Li7")
        for selection in (None, {"S": 1}):
            split, whole = n.obmd_shells(selection=selection), n.obmd(selection=selection)
            for column in lio.COLUMNS:
                pairs = {ch: sum(part[column] for (channel, _, _), part in split.pairs.items() if channel == ch) for ch in ("pp", "nn", "np_p", "np_n")}
                pairs["all_p"], pairs["all_n"] = (sum(part[column] for shell, part in split.shells.items() if shell[0] == s) for s in "pn")
                for ch, values in pairs.items():
                    np.testing.assert_allclose(values, getattr(whole[ch], column), rtol=1e-9, atol=1e-12, err_msg="%s %s %s" % (ch, column, selection))
        split = n.obmd_shells()
        self.assertAlmostEqual(sum(row["mf"] + row["corr"] for row in split.table()), 7., places=9)
        np.testing.assert_allclose([sum(row["pairs"] for row in split.table() if row["type"] == t) for t in ("pp", "nn", "np")], [3, 6, 12], rtol=1e-12)
        # mean field of a shell: that of the oscillator, with the weight (Z-1)/(A-1)/norm(pp) + N/(A-1)/norm(np)
        norms, nu = n.norms()["total"], split.meta["nu"]
        for name, nucleons, l, like, other, a, b in (("p0s1/2", 2, 0, 2, 4, "pp", "np_p"), ("p0p3/2", 1, 1, 2, 4, "pp", "np_p"), ("n0s1/2", 2, 0, 3, 3, "nn", "np_n"), ("n0p3/2", 2, 1, 3, 3, "nn", "np_n")):
            x = split.k ** 2 / nu
            wave = 4. / np.sqrt(np.pi) * nu ** -1.5 * np.exp(-x) * (1. if l == 0 else 2. / 3. * x)
            np.testing.assert_allclose(split.shells[name]["mf"], nucleons * wave * (like / norms[a] + other / norms[b]) / 6., rtol=1e-9, atol=1e-13, err_msg=name)
        self.assertGreater(split.shells["p0s1/2"].high["total"], 0.)
        self.assertLess(n.obmd_shells(cut=3.).table()[0]["high"], split.table()[0]["high"])
        with self.assertRaises(ValueError):
            n.obmd_shells(cut=-1.)

        with lca.Runner(threads=2) as r, tempfile.TemporaryDirectory(prefix="lca_shells_") as out:
            r.obmd(7, 3, "Li7", outdir=out, shells="pairs")
            run = lca.find_run(out, "Li7")
            for new, old in zip(split.table(), lca.read_shell_table(os.path.join(run, "obmd_shells.dat"))):
                for key, value in old.items():
                    if isinstance(value, str):
                        self.assertEqual(new[key], value)
                    else:
                        self.assertAlmostEqual(new[key], value, delta=6e-4 if key in ("pairs", "share", "sum") else 1e-4 * abs(value) + 1e-12, msg=key)
            for ch, parts in (("all_p", {k: v for k, v in split.shells.items() if k[0] == "p"}), ("all_n", {k: v for k, v in split.shells.items() if k[0] == "n"}),
                              ("pp", {"p%s-p%s" % k[1:]: v for k, v in split.pairs.items() if k[0] == "pp"}), ("np_n", {"n%s-p%s" % k[1:]: v for k, v in split.pairs.items() if k[0] == "np_n"})):
                k, columns = lca.read_shell_columns(os.path.join(run, "obmd_shells.%s.dat" % ch))
                np.testing.assert_allclose(k, split.k, atol=1e-6)
                self.assertEqual(set(columns), set(parts))
                for name, part in parts.items():
                    for c in ("mf", "corr"):
                        np.testing.assert_allclose(columns[name][c], part[c], rtol=6e-5, atol=1e-13)

    def test_spectral(self):
        """Spectral function against obmd (sum over E), the files of the driver, and the table for event generators."""
        n = self.nucleus(7, 3, "Li7")
        change = {"0s1/2 p": {"mean": 25., "width": 8., "shape": "gauss"}, "threshold": {"np": 12.}}
        energies = n.hole_energies(change)
        self.assertEqual(energies["0s1/2 p"], change["0s1/2 p"])
        self.assertEqual(energies["threshold"], dict(n.hole_energies()["threshold"], np=12.))
        self.assertEqual(n.hole_energies(energies), energies)   # the result can be used as input
        for options in ({}, dict(central="vmc", energies=change)):
            f, whole = n.spectral(Emax=3000., Estep=5., **options), n.obmd(central=options.get("central", "hardcore"))
            for species in "pn":
                np.testing.assert_allclose(f[species].momentum(), whole["all_" + species].total, rtol=1e-3)
                np.testing.assert_allclose(f[species]["1h"] + f[species]["2h[p]"] + f[species]["2h[n]"], f[species]["total"], rtol=1e-12)
        # above the Fermi momentum the energy is that of the recoil, at p = 0 that of the 0s shell
        self.assertGreater(f["p"].mean_energy()[40], 200.)
        self.assertAlmostEqual(f["p"].mean_energy("1h[0s1/2]")[0], 25., delta=0.3)

        with lca.Runner(threads=2) as r, tempfile.TemporaryDirectory(prefix="lca_spectral_") as out:
            old = r.spectral(7, 3, "Li7", central="vmc", kmax=2., kstep=0.5, Emax=300., Estep=2., energies=change, pke=True, outdir=out)
            new = n.spectral(central="vmc", p=np.arange(5) * 0.5, Emax=300., Estep=2., energies=change)
            for species in "pn":
                x, y = new[species], old[species]
                np.testing.assert_allclose(x.p, y.p, atol=1e-6)
                np.testing.assert_allclose(x.E, y.E, atol=1e-6)
                self.assertEqual((x.step, x.species, x.energies, list(x.columns)), (y.step, y.species, y.energies, list(y.columns)))
                for name in x.columns:
                    np.testing.assert_allclose(x[name], y[name], rtol=5.1e-4, atol=1e-15, err_msg=name)
                # MeV: centres of the bins, 4 pi int p^2 dp dE P = number of nucleons
                p, E, P = lca.read_pke(os.path.join(lca.find_run(out, "Li7"), "spectral_pke.%s.dat" % species))
                self.assertEqual((len(p), p[0], p[1] - p[0], E[0], E[-1]), (40, 5., 10., 1., 299.))
                same = n.spectral(central="vmc", p=p / 197.327, Emax=300., Estep=2., energies=change)[species]
                np.testing.assert_allclose(4. * np.pi * 197.327 ** 3 * P, same["total"], rtol=1e-3, atol=1e-15)
                total = 4. * np.pi * (p[:, None] ** 2 * P).sum() * 10. * 2.
                number = {"p": 3., "n": 4.}[species]
                self.assertTrue(0.88 * number < total < number, total)   # the rest is above 400 MeV/c and 300 MeV
            with open(os.path.join(lca.find_run(out, "Li7"), "spectral_pke.p.dat")) as table:
                self.assertEqual([table.readline().split() for _ in range(3)], [["150", "40"], ["0", "0"], ["300", "400"]])

    def test_spectral_at_rest(self):
        """Without the motion of the centre of mass: obmd with cm, the numbers of nucleons in the shells of the mean field, and the driver."""
        n = lca.Nucleus(12, 6, "C12", cache=self.cache, cm=True)
        f, whole = n.spectral(Emax=3000., Estep=5.), n.obmd()
        for species in "pn":
            np.testing.assert_allclose(f[species].momentum(), whole["all_" + species].total, rtol=1e-3)
        p = np.arange(61) * 0.1
        mf = n.spectral(correlations="none", p=p, Emax=200., Estep=1.)["p"]
        number = [(p ** 2 * mf[name].sum(axis=1)).sum() * 0.1 for name in ("1h[0s1/2]", "1h[0p3/2]")]
        np.testing.assert_allclose(number, [2. - 4. / 11., 4. * 12. / 11.], rtol=1e-4)
        with lca.Runner(threads=2) as r:
            old = r.spectral(12, 6, "C12", kmax=2., kstep=0.5, Emax=300., Estep=2., cm=True)["p"]
        new = n.spectral(p=np.arange(5) * 0.5, Emax=300., Estep=2.)["p"]
        self.assertEqual(old.provenance["centre of mass"], new.provenance["centre of mass"])
        for name in new.columns:
            np.testing.assert_allclose(new[name], old[name], rtol=5.1e-4, atol=1e-15, err_msg=name)

    def test_spectral_woods_saxon(self):
        """Woods-Saxon functions: obmd with the same mean field, and the driver."""
        n = lca.Nucleus(13, 6, "C13", cache=self.cache, meanfield="ws")
        change = {"separation": {"p": 17.5, "n": 4.9}, "threshold": {"pp": 32., "nn": 24., "np": 25.}}
        f, whole = n.spectral(Emax=3000., Estep=5., energies=change), n.obmd()
        for species in "pn":
            np.testing.assert_allclose(f[species].momentum(), whole["all_" + species].total, rtol=2e-3)
        with lca.Runner(threads=2) as r:
            old = r.spectral(13, 6, "C13", kmax=2., kstep=0.5, Emax=300., Estep=2., energies=change, meanfield="ws")["n"]
        new = n.spectral(p=np.arange(5) * 0.5, Emax=300., Estep=2., energies=change)["n"]
        for name in new.columns:
            np.testing.assert_allclose(new[name], old[name], rtol=5.1e-4, atol=1e-15, err_msg=name)

    def test_spectral_woods_saxon_at_rest(self):
        """Woods-Saxon functions without the motion of the centre of mass: obmd with the same settings, and the driver."""
        n = lca.Nucleus(12, 6, "C12", cache=self.cache, meanfield="ws", cm=True)
        f, whole = n.spectral(p=np.arange(5) * 0.5, Emax=300., Estep=2.), n.obmd(kstep=0.5)
        np.testing.assert_allclose(f["p"].momentum()[:4], whole["all_p"].total[:4], rtol=1e-3)
        with lca.Runner(threads=2) as r:
            old = r.spectral(12, 6, "C12", kmax=2., kstep=0.5, Emax=300., Estep=2., meanfield="ws", cm=True)["p"]
        self.assertIn("sum as obmd", old.provenance["centre of mass"])
        self.assertEqual(old.provenance["centre of mass"], f["p"].provenance["centre of mass"])
        for name in f["p"].columns:
            np.testing.assert_allclose(f["p"][name], old[name], rtol=1e-3, atol=1e-10, err_msg=name)

    def test_energies_files(self):
        """The files in data/energies belong to their nucleus and change the energies."""
        folder = os.path.join(REPO, "data", "energies")
        numbers = {"C12": (12, 6), "O16": (16, 8), "Ar40": (40, 18), "Ca40": (40, 20)}
        self.assertEqual(sorted(os.listdir(folder)), sorted(name + ".txt" for name in numbers))
        for name, (A, Z) in numbers.items():
            n, file = self.nucleus(A, Z, name), os.path.join(folder, name + ".txt")
            new, old = n.hole_energies(file), n.hole_energies()
            self.assertEqual(set(new), set(old))
            for key, values in lca.parse_energies(lca.energies_text(file)).items():
                self.assertNotEqual(new[key], old[key])
                for item, value in values.items():
                    self.assertEqual(new[key][item], value)
            for s in "pn":   # the order of the energies is that of the shells
                self.assertGreater(new["0s1/2 " + s]["mean"], new["0p3/2 " + s]["mean"])

    def test_spectral_errors(self):
        n = self.nucleus(4, 2)
        for bad in (dict(Estep=0.), dict(Estep=7.), dict(Emax=-1.), dict(p=[-1.]), dict(p=[1., 0.5]), dict(energies={"0s1/2": {"mean": 30.}}), dict(energies={"0s1/2 p": {"position": 30.}})):
            with self.assertRaises(ValueError, msg=str(bad)):
                n.spectral(**bad)
        for bad in ({"0p1/2 p": {"mean": 30.}}, {"0s1/2 p": {"mean": 3.}}, {"0s1/2 p": {"width": 3., "shape": "auto"}}):   # not occupied, below the separation energy, no such setting
            with self.assertRaises(nucleus._core.Error, msg=str(bad)):
                n.hole_energies(bad)
        with self.assertRaises((nucleus._core.Error, ValueError)):
            self.nucleus(2, 1).spectral()

    def test_errors(self):
        for A, Z in ((4, 5), (4, -1), (1, 1), (0, 0)):
            with self.assertRaises(ValueError):
                self.nucleus(A, Z)
        with self.assertRaises(nucleus._core.Error):   # an error of the library, at the latest in the first calculation
            self.nucleus(400, 150).norms()
        n = self.nucleus(4, 2)
        for bad in (dict(central="x"), dict(correlations="central,foo"), dict(correlations="tensor"), dict(a=-5.), dict(a=float("nan")), dict(b=-1001.), dict(a=1., b=25.)):
            for method in (n.norms, n.radius, n.kinenergy, n.obmd, n.obwd):
                with self.assertRaises(ValueError, msg=str(bad)):
                    method(**bad)
        for q in (0, 31):
            with self.assertRaises(ValueError):
                n.obmd(qmax=q)
        self.assertAlmostEqual(n.norms()["total"]["total"], 1.32678, delta=1e-5)   # still usable


if __name__ == "__main__":
    unittest.main()
