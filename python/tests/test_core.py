"""Tests of the compiled module (``lca.Nucleus``) against the drivers. ctest sets LCA_REQUIRE_CORE: 1 (built with -DNMD_PYTHON=ON) = a missing
module is an error, 0 = skip."""
import os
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
            for key in ("A", "Z", "name", "central correlation function", "a", "b", "qmax"):
                self.assertEqual(new[ch].provenance[key], old[ch].provenance[key], key)

    def test_distributions_match_the_drivers(self):
        """Li7: all channels differ (N != Z)."""
        n = self.nucleus(7, 3, "Li7")
        other = dict(central="vmc", correlations=["central", "tensor"], a=40., b=20., qmax=6)
        with lca.Runner(threads=2) as r:
            self.compare(n.obmd(), r.obmd(7, 3, "Li7"))
            self.compare(n.obmd(**other), r.obmd(7, 3, "Li7", **other))
            new, old = n.obwd(), r.obwd(7, 3, "Li7")
            self.compare(new, old)
            for ch in lca.CHANNELS:
                np.testing.assert_allclose(new[ch].r, old[ch].r, rtol=5.1e-4)
                self.assertAlmostEqual(new[ch].norm, old[ch].norm, delta=1e-5)
            kin, ref = n.kinenergy(**{k: v for k, v in other.items() if k != "qmax"}), r.kinenergy(7, 3, "Li7", "vmc", 40., 20., "central,tensor")
            for ch in lio.KIN_CHANNELS:
                for c in lio.KIN_COLUMNS:
                    self.assertAlmostEqual(kin[ch][c], ref[ch][c], delta=2e-4, msg="%s %s" % (ch, c))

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
            self.assertEqual(ref.meta["tag"], "hardcore_all_a45_b25_q18_kmax1_kstep0.0125")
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

    def test_errors(self):
        for A, Z in ((4, 5), (4, -1), (1, 1), (0, 0)):
            with self.assertRaises(ValueError):
                self.nucleus(A, Z)
        with self.assertRaises(nucleus._core.Error):   # an error of the library, at the latest in the first calculation
            self.nucleus(400, 150).norms()
        n = self.nucleus(4, 2)
        for bad in (dict(central="x"), dict(correlations="central,foo"), dict(correlations="tensor"), dict(a=-5.), dict(a=float("nan")), dict(b=-1.), dict(a=1., b=25.)):
            for method in (n.norms, n.radius, n.kinenergy, n.obmd, n.obwd):
                with self.assertRaises(ValueError, msg=str(bad)):
                    method(**bad)
        for q in (0, 31):
            with self.assertRaises(ValueError):
                n.obmd(qmax=q)
        self.assertAlmostEqual(n.norms()["total"]["total"], 1.32678, delta=1e-5)   # still usable


if __name__ == "__main__":
    unittest.main()
