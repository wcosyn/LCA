"""Runs the real drivers (needs `make install`); skipped otherwise. He4 takes a few seconds."""
import os
import unittest

import numpy as np

import lca

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
HAVE_BIN = os.path.isfile(os.path.join(REPO, "bin", "obmd")) and os.path.isfile(os.path.join(REPO, "bin", "obwd"))


@unittest.skipUnless(HAVE_BIN, "drivers not installed")
class TestRun(unittest.TestCase):
    def test_bad_arguments_raise(self):
        with lca.Runner(threads=2) as r:
            with self.assertRaises(lca.run.DriverError) as cm:
                r.obmd(4, 5, "He4")
            self.assertIn("Z = 5", str(cm.exception))

    def test_obmd_he4_matches_pin(self):
        with lca.Runner(threads=4) as r:
            ch = r.obmd(4, 2, "He4", "hardcore")
        self.assertEqual(set(ch), set(lca.CHANNELS))
        pin = np.loadtxt(os.path.join(REPO, "test", "reference", "obmd_He4_00.txt"), comments="#")
        pin = pin[np.argsort(pin[:, 0])]
        a = ch["all"]
        np.testing.assert_allclose(a.k, pin[:, 0])
        for i, name in enumerate(("mf", "corr", "total")):
            np.testing.assert_allclose(getattr(a, name), pin[:, 1 + i], atol=1e-5 * np.abs(pin[:, 1 + i]).max())
        self.assertIn("obmd", a.provenance["command"])
        self.assertEqual(a.provenance["A"], "4")
        self.assertEqual(a.provenance["central correlation function"], "hardcore")
        self.assertAlmostEqual(a.norms["total"], 1.32678)
        self.assertAlmostEqual(a.meta["nu"], 0.443898)

    def test_correlations_option(self):
        with lca.Runner(threads=4) as r:
            ch = r.obmd(4, 2, "He4", "vmc", qmax=6, correlations="central,tensor")
        a = ch["all"]
        self.assertFalse(a.meta["spinisospin"])
        self.assertEqual(a.provenance["qmax"], "6")
        self.assertTrue(np.all(a.spinisospin == 0))

    def test_rms_calc(self):
        with lca.Runner(threads=2) as r:
            t = r.rms_calc(2, variants="all")
            t3 = r.rms_calc(2)
        ref = lca.read_rms(os.path.join(REPO, "test", "reference", "rms4_light.txt"))
        self.assertEqual(len(t), 16)                       # 8 parameter sets x 2 nuclei
        for key, row in t.items():
            self.assertEqual(set(row), set(lca.RMS_COLUMNS))
            for col, v in row.items():
                self.assertAlmostEqual(v, ref[key][col], delta=1e-4)
        self.assertEqual(set(t3), set(t))                  # default table: IPM and LCA3 columns only, same numbers
        for key, row in t3.items():
            self.assertEqual(set(row), set(lca.RMS_COLUMNS_LCA3))
            for col, v in row.items():
                self.assertAlmostEqual(v, ref[key][col], delta=1e-4)
        with self.assertRaises(lca.run.DriverError):
            lca.Runner(threads=2).rms_calc(0)

    def test_norm_table(self):
        with lca.Runner(threads=2) as r:
            t = r.normob_iso(2, "hardcore")
            self.assertAlmostEqual(t[(4, 2)]["total"], 1.3268, places=4)
            pj = lca.read_provenance_json(os.path.join(r.workdir, "results", "norms.dat"))
        self.assertIn("normob_iso", pj["command"])
        self.assertEqual(pj["parameters"]["number of nuclei"], "2")
        self.assertIn(pj["code"]["state"], ("clean", "dirty", "unknown"))
        self.assertEqual(pj["parameters"]["Moshinsky data directory"], os.path.join(REPO, "data", "mosh"))
        self.assertTrue(pj["run"]["omp_max_threads"] >= 1)

    def test_json_provenance_per_run(self):
        with lca.Runner() as r:
            r.obmd(4, 2, "He4", "vmc", qmax=6, correlations="central,tensor")
            r.obwd(4, 2, "He4", "hardcore", qmax=6, correlations="central")
            out = os.path.join(r.workdir, "out")
            pj = lca.read_provenance_json(os.path.join(out, "obmd_He4_vmc", "obmd.He4.vmc_ct_a45_b25_q6"))
            self.assertEqual(pj["parameters"]["qmax"], "6")
            self.assertEqual(pj["parameters"]["correlations"], "central(vmc),tensor")
            self.assertIn("obmd", pj["command"])
            pw = lca.read_provenance_json(os.path.join(out, "obwd_He4_hardcore", "bin", "obwd.He4.hardcore_c_a45_b25_q6"))
            self.assertEqual(pw["parameters"]["A"], "4")
            self.assertIn("obwd", pw["command"])

    def test_tree_layout(self):
        # same numbers as the legacy layout, in <name>/<tag>/obmd.<channel>.dat, with the settings read from the directory
        with lca.Runner() as r:
            # Li7 (N != Z): np_p and np_n differ, so a swapped channel order would show
            leg = r.obmd(7, 3, "Li7", "vmc", qmax=6)
            tree = r.obmd(7, 3, "Li7", "vmc", qmax=6, layout="tree")
            self.assertEqual(sorted(leg), sorted(tree))
            self.assertEqual(sorted(tree), sorted(lca.CHANNELS))
            for ch in lca.CHANNELS:
                for col in ("mf", "corr", "total"):
                    np.testing.assert_allclose(getattr(tree[ch], col), getattr(leg[ch], col), rtol=1e-9, atol=1e-12)
            m = tree["np_p"].meta
            self.assertEqual((m["kind"], m["channel"], m["name"], m["tag"]), ("obmd", "np_p", "Li7", "vmc_all_a45_b25_q6"))
            self.assertTrue(not m["hard"] and m["qmax"] == 6 and m["central"] and m["tensor"] and m["spinisospin"])
            self.assertEqual(tree["np_p"].provenance["output layout"], "tree")
            pj = lca.read_provenance_json(os.path.join(os.path.dirname(tree["pp"].path), "obmd"))
            self.assertEqual(pj["parameters"]["output layout"], "tree")
            w = r.obwd(4, 2, "He4", "hardcore", qmax=6, correlations="central", layout="tree")
            self.assertEqual(sorted(w), sorted(lca.CHANNELS))
            self.assertEqual(w["all"].meta["tag"], "hardcore_c_a45_b25_q6")

    def test_obmd_records_integration_settings(self):
        with lca.Runner(threads=2) as r:
            a = r.obmd(4, 2, "He4", "hardcore")["all"]
        self.assertIn("gauss-legendre per P grid cell, pmax 8, order 4", a.provenance["radial integral"])
        self.assertIn("composite gauss-legendre upper 12 panel 0.25 order 12", a.provenance["correlation function integrals"])


if __name__ == "__main__":
    unittest.main()
