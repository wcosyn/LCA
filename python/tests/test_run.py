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
        self.assertAlmostEqual(a.meta["nu"], 0.443898, places=6)

    def test_correlations_option(self):
        with lca.Runner(threads=4) as r:
            ch = r.obmd(4, 2, "He4", "vmc", qmax=6, correlations="central,tensor")
        a = ch["all"]
        self.assertFalse(a.meta["spinisospin"])
        self.assertEqual(a.provenance["qmax"], "6")
        self.assertTrue(np.all(a.spinisospin == 0))

    def test_all_options_and_several_settings(self):
        """All five options at once (the drivers used to refuse the fifth), and runs with different settings in one sandbox."""
        with lca.Runner(threads=2) as r:
            for run in (r.obmd, r.obwd, r.kinenergy):
                q = {} if run == r.kinenergy else {"qmax": 3}
                for central, a, b in (("hard", 40.5, 25), ("vmc", 45., 20.)):
                    out = run(2, 1, "d", central, a=a, b=b, correlations="spinisospin,central", **q)
                    p = (out if run == r.kinenergy else out["all"]).provenance
                    self.assertEqual((p["central correlation function"], float(p["a"]), float(p["b"]), "tensor" in p["correlations"]),
                                     ("hardcore" if central == "hard" else "vmc", a, b, False))
                run(2, 1, "d")
            options = ["a=40", "b=20", "qmax=3", "correlations=central", "layout=tree"]
            r._run("radius", [2, 1, "d", "vmc", r.workdir] + options)
            r._run("lca_all", [2, 1, "d", "vmc", r.workdir] + options + ["steps=radius,obmd"])
            with self.assertRaises(lca.run.DriverError):
                r._run("radius", [2, 1, "d", "vmc", r.workdir] + options + ["a=40"])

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

    def test_kinenergy(self):
        with lca.Runner(threads=2) as r:
            k = r.kinenergy(4, 2, "He4", "hardcore", layout="legacy")
            kt = r.kinenergy(4, 2, "He4", "hardcore")
            kc = r.kinenergy(4, 2, "He4", "vmc", correlations="central")
        # pinned from the driver (checked against n(k) integrals in the PR that added it)
        self.assertAlmostEqual(k["all"]["T_IPM"], 13.8162, places=3)
        self.assertAlmostEqual(k["all"]["T_LCA"], 27.7588, places=3)
        self.assertAlmostEqual(k["all"]["T_mf"], 10.4246, places=3)
        self.assertAlmostEqual(k["all"]["T_LCA"], k["all"]["T_mf"] + k["all"]["T_corr"], places=4)
        self.assertEqual(k.provenance["central correlation function"], "hardcore")
        # the four pair channels add up to the per-nucleon total
        for col in lca.KIN_COLUMNS:
            self.assertAlmostEqual(sum(k[c][col] for c in ("pp", "nn", "np_p", "np_n")), k["all"][col], places=4)
        for c in lca.KIN_CHANNELS:
            self.assertAlmostEqual(kt[c]["T_LCA"], k[c]["T_LCA"], places=6)
        self.assertEqual(kt.provenance["output layout"], "tree")
        self.assertEqual(kc.provenance["correlations"], "central(vmc)")
        self.assertNotAlmostEqual(kc["all"]["T_LCA"], k["all"]["T_LCA"], places=1)
        with self.assertRaises(lca.run.DriverError):
            lca.Runner(threads=2).kinenergy(4, 5, "He4")

    def test_pairs(self):
        with lca.Runner(threads=2) as r:
            t = r.pairs(9, 4)
        self.assertEqual(set(t), {(1, 1), (-1, -1), (-1, 1), (0, 0)})
        self.assertEqual(t[(1, 1)].total, 6.)        # Z(Z-1)/2 proton pairs
        self.assertEqual(t[(-1, -1)].total, 10.)     # N(N-1)/2 with N = 5
        self.assertEqual(t[(-1, 1)].total, 20.)      # N Z
        self.assertEqual(t[(0, 0)].total, 36.)       # A(A-1)/2
        self.assertAlmostEqual(t[(1, 1)].counts["(0 0 0)"], 2.19444, places=5)
        self.assertAlmostEqual(t[(1, 1)].l_distribution.sum(), t[(1, 1)].l_sum, places=5)
        self.assertIn("pairs", t[(1, 1)].provenance["command"])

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
            pj = lca.read_provenance_json(os.path.join(out, "obmd_He4_vmc", "He4", "vmc_ct_a45_b25_q6", "obmd"))
            self.assertEqual(pj["parameters"]["qmax"], "6")
            self.assertEqual(pj["parameters"]["correlations"], "central(vmc),tensor")
            self.assertIn("obmd", pj["command"])
            pw = lca.read_provenance_json(os.path.join(out, "obwd_He4_hardcore", "bin", "He4", "hardcore_c_a45_b25_q6", "obwd"))
            self.assertEqual(pw["parameters"]["A"], "4")
            self.assertIn("obwd", pw["command"])

    def test_tree_layout(self):
        # same numbers as the legacy layout, in <name>/<tag>/obmd.<channel>.dat, with the settings read from the directory
        with lca.Runner() as r:
            # Li7 (N != Z): np_p and np_n differ, so a swapped channel order would show
            leg = r.obmd(7, 3, "Li7", "vmc", qmax=6, layout="legacy")
            tree = r.obmd(7, 3, "Li7", "vmc", qmax=6)
            self.assertEqual(sorted(leg), sorted(tree))
            self.assertEqual(sorted(tree), sorted(lca.CHANNELS))
            self.assertAlmostEqual(tree["all"].meta["nu"], leg["all"].meta["nu"], places=6)
            for ch in lca.CHANNELS:
                for col in ("mf", "corr", "total"):
                    np.testing.assert_allclose(getattr(tree[ch], col), getattr(leg[ch], col), rtol=1e-9, atol=1e-12)
            m = tree["np_p"].meta
            self.assertEqual((m["kind"], m["channel"], m["name"], m["tag"]), ("obmd", "np_p", "Li7", "vmc_all_a45_b25_q6"))
            self.assertTrue(not m["hard"] and m["qmax"] == 6 and m["central"] and m["tensor"] and m["spinisospin"])
            self.assertEqual(tree["np_p"].provenance["output layout"], "tree")
            pj = lca.read_provenance_json(os.path.join(os.path.dirname(tree["pp"].path), "obmd"))
            self.assertEqual(pj["parameters"]["output layout"], "tree")
            w = r.obwd(4, 2, "He4", "hardcore", qmax=6, correlations="central")
            self.assertEqual(sorted(w), sorted(lca.CHANNELS))
            self.assertEqual(w["all"].meta["tag"], "hardcore_c_a45_b25_q6")

    def test_obmd_records_integration_settings(self):
        with lca.Runner(threads=2) as r:
            a = r.obmd(4, 2, "He4", "hardcore")["all"]
        self.assertIn("composite gauss-legendre upper 9 panel 1 order 10", a.provenance["radial integral"])
        self.assertIn("composite gauss-legendre upper 12 panel 0.25 order 12", a.provenance["correlation function integrals"])


if __name__ == "__main__":
    unittest.main()
