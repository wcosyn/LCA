"""Runs the real drivers (needs `make install`); skipped otherwise. He4 takes a few seconds."""
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np

import lca

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
try:
    ROOT = lca.find_root()   # the repository or the installed package
except FileNotFoundError:
    ROOT = None


@unittest.skipUnless(ROOT, "drivers not installed")
class TestRun(unittest.TestCase):
    def test_command(self):
        """``python -m lca <driver>``: arguments, working directory, data and exit status."""
        def run(*args, **env):
            environment = {k: v for k, v in os.environ.items() if k not in ("LCA_MOSH_DIR", "LCA_RESULTS_DIR")}
            environment.update(env, LCA_ROOT=ROOT, PYTHONPATH=os.path.dirname(lca.run.PACKAGE), LCA_CACHE_DIR=os.path.join(work, "cache"))
            p = subprocess.run([sys.executable, "-m", "lca"] + list(args), cwd=work, env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
            return p.returncode, p.stdout
        with tempfile.TemporaryDirectory() as work:
            code, text = run()
            self.assertEqual(code, 0)
            self.assertIn(" obmd obwd ", text)
            code, text = run("radius", "4", "2", "He4", "hardcore", ".", "layout=tree")
            self.assertEqual(code, 0, text)
            provenance = lca.read_provenance_json(os.path.join(lca.find_run(work, "He4"), "radius.provenance.json"))
            self.assertEqual(provenance["parameters"]["Moshinsky data directory"], os.path.join(ROOT, "data", "mosh"))
            self.assertEqual(run("radius", "4", "5", "He4", "hardcore", ".")[0], 2)
            code, text = run("nothing")
            self.assertEqual(code, 2)
            self.assertIn("[Error] unknown driver", text)
            code, text = run("pairs", "4", "2")
            self.assertEqual(code, 0, text)
            self.assertTrue(os.path.exists(os.path.join(work, "Pairs.4.2.0.0")))
            os.mkdir(os.path.join(work, "tables"))
            self.assertEqual(run("pairs", "4", "2", LCA_RESULTS_DIR="tables")[0], 0)
            self.assertTrue(os.path.exists(os.path.join(work, "tables", "Pairs.4.2.0.0")))

    def test_data_path(self):
        self.assertTrue(os.path.isfile(lca.data_path("energies", "C12.txt")))
        self.assertTrue(os.path.isfile(lca.data_path("radii", "charge_radii.txt")))
        self.assertRaises(FileNotFoundError, lca.data_path, "energies", "C99.txt")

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

    def test_tbmd_rel(self):
        with lca.Runner(threads=4) as r:
            d = r.tbmd_rel(7, 3, "Li7")
            td = r.tbmd_td(7, 3, "Li7", kmax=1, kstep=0.5, Pmax=8, Pstep=0.1)
        self.assertEqual(set(d), {"pp", "nn", "np"})
        terms = ["central", "tensor", "spiniso", "ce/te", "ce/si", "te/si"]
        for p, count in (("pp", 3), ("nn", 6), ("np", 12)):
            x = d[p]
            self.assertIsNone(x.P)
            self.assertEqual((x.pair_norm, x.triplets), (td[p].pair_norm, td[p].triplets))
            np.testing.assert_allclose(sum(x[c] for c in terms), x["corr"] + x["3b"], rtol=1e-4, atol=1e-4)
            for how in ("pair", "triplet"):
                y, z = x.normalise(how), td[p].normalise(how)
                self.assertAlmostEqual(y.integral() / count, 1., delta=0.002)
                over_P = 0.1 * (z["total"] * z.P[:, None] ** 2).sum(axis=0)
                np.testing.assert_allclose(y["total"][[0, 5, 10]], over_P, rtol=1e-4)
                self.assertEqual("central" in y.columns, how == "pair")
        self.assertAlmostEqual(lca.add_pairs(x.normalise() for x in d.values()).integral() / 21, 1., delta=0.002)
        self.assertRaises(ValueError, lca.add_pairs, [d["pp"], d["nn"], td["np"]])

    def test_tbmd_td_selection(self):
        grid = dict(kstep=0.5, Pstep=0.5)
        with lca.Runner(threads=4) as r:
            full = r.tbmd_td(7, 3, "Li7", **grid)
            spin = [r.tbmd_td(7, 3, "Li7", S=S, **grid) for S in (0, 1)]
        self.assertEqual((full["np"].selection, spin[1]["np"].selection), ("", "S=1"))
        for p in full:
            for i in full[p].integrals:
                self.assertAlmostEqual(sum(s[p].integrals[i] for s in spin), full[p].integrals[i], places=6)
            for how in ("pair", "triplet"):  # the norms are those of all states, so the normalised parts add up as well
                y = full[p].normalise(how)
                np.testing.assert_allclose(sum(s[p].normalise(how)["total"] for s in spin), y["total"], rtol=1e-4, atol=1e-5 * y["total"].max())
        self.assertRaises(ValueError, lca.add_pairs, [full["pp"], full["nn"], spin[0]["np"]])

    def test_tbmd_td_norms(self):
        with lca.Runner(threads=4) as r:
            d = r.tbmd_td(7, 3, "Li7", kstep=0.15, Pstep=0.15, Kmax=2, angles="30")
            he3 = r.tbmd_td(3, 2, "He3", kstep=1, Pstep=1)
            two = r.tbmd_td(7, 3, "Li7", kstep=1, Pstep=1, parts="2b")
            deuteron = r.tbmd_td(2, 1, "d", kstep=1, Pstep=1)
        self.assertEqual(set(d), {"pp", "nn", "np"})
        counts = {"pp": 3, "nn": 6, "np": 12}
        for p, count in counts.items():
            x, i = d[p], d[p].integrals
            self.assertAlmostEqual(i["mf"], count)
            self.assertAlmostEqual((i["mf"] + i["corr"] + i["3b"]) / x.pair_norm, count, places=6)
            self.assertAlmostEqual(sum(t["fraction"] for t in x.triplets.values()), 1., places=7)
            for t in x.triplets.values():  # every triplet is normalised to its share of the pairs
                split = sum(i[c] for c in t["columns"])
                self.assertAlmostEqual((t["fraction"] * (i["mf"] + i["corr"]) + split) / t["norm"], t["fraction"] * count, places=6)
            for how in ("pair", "triplet"):
                y = x.normalise(how)
                self.assertAlmostEqual(y.integral() / count, 1., delta=0.01)
                for s in ("", "@30"):
                    np.testing.assert_allclose(y["mf" + s] + y["corr" + s] + y["3b" + s], y["total" + s], rtol=1e-4, atol=1e-9)
                self.assertRaises(ValueError, y.normalise, how)
        # pp: written out, C_pp and C_np from the integrals; 1 other proton, 4 neutrons
        i, t = d["pp"].integrals, d["pp"].triplets
        self.assertEqual({k: v["columns"] for k, v in t.items()}, {"ppp": ["3b[pp+p]"], "ppn": ["3b[np+p]"]})
        self.assertAlmostEqual(t["ppp"]["norm"], (0.2 * (3 + i["corr"]) + 2 * i["corr"]) / 0.6, places=6)
        self.assertAlmostEqual(t["ppn"]["norm"], (0.8 * (3 + i["corr"]) + 2 * d["np"].integrals["corr"]) / 2.4, places=6)
        y = d["pp"].normalise("triplet")
        for s in ("", "2", "@30"):
            np.testing.assert_allclose(y["3b%s[np+p]" % s], d["pp"]["3b%s[np+p]" % s] / t["ppn"]["norm"])
        total = lca.add_pairs(d.values())
        np.testing.assert_allclose(total["corr"], d["pp"]["corr"] + d["nn"]["corr"] + d["np"]["corr"], rtol=1e-14)
        np.testing.assert_allclose(total["3b[np+p]"], d["pp"]["3b[np+p]"] + d["np"]["3b[np+p]"], rtol=1e-14)
        np.testing.assert_array_equal(total["3b[pp+p]"], d["pp"]["3b[pp+p]"])
        self.assertAlmostEqual(lca.add_pairs(x.normalise() for x in d.values()).integral() / 21, 1., delta=0.01)
        self.assertRaises(ValueError, total.normalise)
        self.assertRaises(ValueError, lca.add_pairs, [d["pp"], d["nn"]])
        self.assertEqual(lca.add_pairs(d[p].normalise() for p in counts).normalisation, "pair")
        self.assertEqual(set(he3["pp"].triplets), {"ppn"})  # there is no third proton
        self.assertEqual(he3["nn"].normalise("pair").integral(), 0.)
        self.assertRaises(ValueError, he3["nn"].normalise, "triplet")
        factor = sum(v["fraction"] / v["norm"] for v in two["np"].triplets.values())
        np.testing.assert_allclose(two["np"].normalise("triplet")["total"], (two["np"]["mf"] + two["np"]["corr"]) * factor)
        self.assertRaises(ValueError, deuteron["np"].normalise, "triplet")
        self.assertGreater(deuteron["np"].normalise("pair").integral(), 0.)

    def test_correlations_option(self):
        with lca.Runner(threads=4) as r:
            ch = r.obmd(4, 2, "He4", "vmc", qmax=6, correlations="central,tensor")
        a = ch["all"]
        self.assertFalse(a.meta["spinisospin"])
        self.assertNotIn("qmax", a.provenance)   # has no effect on this distribution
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
        with lca.Runner(threads=2) as r:                    # without the motion of the centre of mass
            rest, check = r.rms_calc(2, variants="all", cm=True), r.rms_iso(2, cm=True)
            plain = r.rms_iso(1)
        for (label, A, Z), row in rest.items():
            a, b = {"hard": (45., 25.), "MFfit": (41.5063, 15.8653)}.get(label, (None, None))
            if a is None:
                continue
            centre = 1.5 / (A * 938. * (a * A ** (-1. / 3) - b * A ** (-2. / 3)) / 197.327 ** 2)
            for col, v in row.items():
                if col[0] != "s" and "LCA2" not in col:
                    self.assertAlmostEqual(ref[(label, A, Z)][col] ** 2 - v ** 2, centre, delta=1e-3)
        radii = [lca.Nucleus(A, Z, cm=True).radius() for A, Z in ((4, 2), (9, 4))] if lca.nucleus.available() else []
        for (A, Z), radius in zip(((4, 2), (9, 4)), radii):
            self.assertAlmostEqual(rest[("hard", A, Z)]["pLCA3"], radius["p"]["LCA3"], delta=1e-4)
        self.assertEqual(set(plain[(4, 2)]), {"IPM", "LCA", "passed"})
        self.assertEqual(list(check), [(4, 2), (9, 4)])
        for (A, Z), row in check.items():
            self.assertTrue(row["passed"])
            for kind, col in (("IPM", "allIPM"), ("LCA", "allLCA2")):
                self.assertAlmostEqual(row[kind], ref[("hard", A, Z)][col], delta=1e-4)
                self.assertAlmostEqual(row[kind + "_cm"], rest[("hard", A, Z)][col], delta=1e-4)
        self.assertFalse(lca.parse_rms_check("A: 4\tZ: 2\nMF 1.8\t CORR 1.7\n[OK mf]\n[FAIL corr]")[(4, 2)]["passed"])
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
        self.assertEqual(pj["parameters"]["Moshinsky data directory"], os.path.join(ROOT, "data", "mosh"))
        self.assertTrue(pj["run"]["omp_max_threads"] >= 1)

    def test_json_provenance_per_run(self):
        with lca.Runner() as r:
            r.obmd(4, 2, "He4", "vmc", qmax=6, correlations="central,tensor")
            r.obwd(4, 2, "He4", "hardcore", qmax=6, correlations="central")
            out = os.path.join(r.workdir, "out")
            pj = lca.read_provenance_json(os.path.join(out, "obmd_He4_vmc", "He4", "vmc_ct_a45_b25", "obmd"))
            self.assertNotIn("qmax", pj["parameters"])
            self.assertEqual(pj["parameters"]["correlations"], "central(vmc),tensor")
            self.assertIn("obmd", pj["command"])
            pw = lca.read_provenance_json(os.path.join(out, "obwd_He4_hardcore", "bin", "He4", "hardcore_c_a45_b25", "obwd"))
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
            self.assertEqual((m["kind"], m["channel"], m["name"], m["tag"]), ("obmd", "np_p", "Li7", "vmc_all_a45_b25"))
            self.assertTrue(not m["hard"] and m["qmax"] is None and m["central"] and m["tensor"] and m["spinisospin"])
            self.assertEqual(tree["np_p"].provenance["output layout"], "tree")
            pj = lca.read_provenance_json(os.path.join(os.path.dirname(tree["pp"].path), "obmd"))
            self.assertEqual(pj["parameters"]["output layout"], "tree")
            w = r.obwd(4, 2, "He4", "hardcore", qmax=6, correlations="central")
            self.assertEqual(sorted(w), sorted(lca.CHANNELS))
            self.assertEqual(w["all"].meta["tag"], "hardcore_c_a45_b25")

    def test_obmd_records_integration_settings(self):
        with lca.Runner(threads=2) as r:
            a = r.obmd(4, 2, "He4", "hardcore")["all"]
            w = r.obwd(4, 2, "He4", "hardcore", qmax=3)["all"]
        self.assertIn("OneBodyDensity", a.provenance["integrals"])
        self.assertIn("composite gauss-legendre upper 9 panel 1 order 10", w.provenance["radial integral"])
        self.assertIn("composite gauss-legendre upper 12 panel 0.25 order 12", w.provenance["correlation function integrals"])

    def test_selection(self):
        """Pair states S = 0 and S = 1 add up to all of them (S is conserved), for obmd and obwd."""
        with lca.Runner(threads=2) as r:
            for run, options in ((r.obmd, {}), (r.obwd, {"qmax": 3, "kstep": 1., "rstep": 1., "rmax": 4.})):
                full = run(7, 3, "Li7", "hardcore", **options)
                parts = [run(7, 3, "Li7", "hardcore", selection={"S": S}, **options) for S in (0, 1)]
                self.assertEqual(sorted(parts[0]), sorted(lca.CHANNELS))
                self.assertEqual(parts[1]["pp"].meta["selection"], "_S1")
                self.assertEqual(parts[1]["pp"].norms, full["pp"].norms)
                for ch in lca.CHANNELS:
                    for col in ("mf", "corr", "total"):
                        total = getattr(full[ch], col)
                        np.testing.assert_allclose(sum(getattr(p[ch], col) for p in parts), total, atol=2e-3 * abs(total).max())
                    self.assertGreater(abs(parts[1][ch].corr).max(), 0.)
            with self.assertRaises(ValueError):
                r.obmd(7, 3, "Li7", selection={"S": 1}, layout="legacy")
            with self.assertRaises(ValueError):
                r.obmd(7, 3, "Li7", selection={"J": 1})


if __name__ == "__main__":
    unittest.main()
