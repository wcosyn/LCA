import os
import tempfile
import unittest

import numpy as np

import lca

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
REF = os.path.join(REPO, "test", "reference")


class TestFilenames(unittest.TestCase):
    def test_new_style(self):
        d = lca.parse_filename("dens_iso_ob5.hard1.nu0.443898.-11.111.He4.-1-1-1-1.p")
        self.assertEqual((d["kind"], d["hard"], d["nu"], d["pairs"], d["channel"], d["name"]),
                         ("dens_iso_ob5", True, 0.443898, "np", "np_p", "He4"))
        self.assertTrue(d["central"] and d["tensor"] and d["spinisospin"])

    def test_old_style_and_sorted_suffix(self):
        d = lca.parse_filename("wigner_iso_ob2.00.110.Ca48.-1-1-1-1.n_sorted")
        self.assertEqual((d["hard"], d["channel"], d["name"], d["spinisospin"]), (None, "all_n", "Ca48", False))

    def test_all_channels(self):
        got = {lca.parse_filename("dens_iso_ob5.hard0.nu0.3.%s.111.C12.-1-1-1-1%s" % (p, s))["channel"]
               for p, s in (("11", ""), ("-1-1", ""), ("-11", ".p"), ("-11", ".n"), ("00", ".p"), ("00", ".n"), ("00", ""))}
        self.assertEqual(got, set(lca.CHANNELS))

    def test_rejects_other_files(self):
        with self.assertRaises(ValueError):
            lca.parse_filename("norms.dat")


class TestReaders(unittest.TestCase):
    def test_momentum_distribution_c12(self):
        ch = lca.load_channels(os.path.join(REF, "obmd_C12"), "dens", "C12")
        self.assertEqual(set(ch), set(lca.CHANNELS))
        pp, np_p, all_p = ch["pp"], ch["np_p"], ch["all_p"]
        self.assertEqual(len(pp.k), 50)
        self.assertTrue(np.all(np.diff(pp.k) > 0))                  # sorted although the raw file is not
        self.assertAlmostEqual(pp.k[-1], 4.9)
        self.assertAlmostEqual(pp.norms["total"], 1.43494)
        self.assertAlmostEqual(pp.norms["pp"], 1.30584)
        self.assertEqual(pp.params["qmax"], 10)
        self.assertEqual(pp.params["A"], 12)
        self.assertEqual(pp.params["Z"], 6)
        # relation between the files: 00.p = 11 + (-11).p (files hold 4-5 digits)
        np.testing.assert_allclose(all_p.total, pp.total + np_p.total, atol=2e-3 * all_p.total.max())
        np.testing.assert_allclose(pp.total, pp.mf + pp.corr, atol=1e-2 * pp.total.max())
        # sum rule int corr / int mf = norm - 1 (grid cut at 4.9 fm^-1: 2%)
        self.assertAlmostEqual(pp.integrate("corr") / pp.integrate("mf"), pp.norms["pp"] - 1, delta=0.02)

    def test_wigner_he4_subsample(self):
        ch = lca.load_channels(os.path.join(REF, "obwd_He4"), "wigner", "He4")
        self.assertEqual(set(ch), set(lca.CHANNELS))
        w = ch["pp"]
        self.assertEqual(w.mf.shape, (17, 17))
        self.assertEqual(w.k[0], 0.0)
        self.assertAlmostEqual(w.mf[0, 0], 3.395)
        self.assertAlmostEqual(w.norm, 1.26574)
        # column convention: total = mf / norm + corr
        np.testing.assert_allclose(w.total, w.mf / w.norm + w.corr, atol=3e-3 * w.total.max())
        self.assertAlmostEqual(ch["all"].norm, 1.32678)
        self.assertEqual(w.momentum_distribution().shape, (17,))

    def test_norms_table(self):
        t = lca.read_norms(os.path.join(REPO, "results", "norms.dat"))
        self.assertAlmostEqual(t[(4, 2)]["total"], 1.3268, places=4)
        self.assertAlmostEqual(t[(4, 2)]["np_p"], 1.3573, places=4)
        self.assertIn((12, 6), t)

    def test_rms_table(self):
        t = lca.read_rms(os.path.join(REF, "rms4_light.txt"))
        self.assertEqual(len(t), 32)                       # 8 parameter sets x 4 nuclei
        he = t[("hard", 4, 2)]
        self.assertAlmostEqual(he["allIPM"], 1.8382)
        self.assertAlmostEqual(he["allLCA"], 1.7654)
        self.assertLess(t[("hard", 9, 4)]["pIPM"], t[("hard", 9, 4)]["nIPM"])   # 9Be: neutron radius larger
        self.assertEqual(set(he), set(lca.RMS_COLUMNS))

    def test_tree_names(self):
        d = lca.parse_filename("/x/Be9/vmc_ct_a41.5_b25_q6/obwd.np_n.dat")
        self.assertEqual((d["kind"], d["channel"], d["name"], d["tag"]), ("obwd", "np_n", "Be9", "vmc_ct_a41.5_b25_q6"))
        self.assertTrue(not d["hard"] and d["central"] and d["tensor"] and not d["spinisospin"] and d["a"] == 41.5 and d["b"] == 25. and d["qmax"] == 6)
        self.assertEqual(lca.parse_tag("hardcore_all_a45_b25_q18")["spinisospin"], True)
        self.assertEqual(lca.parse_tag("hardcore_c_a45_b25_q18")["tensor"], False)
        with self.assertRaises(ValueError): lca.parse_tag("hard_all_a45_b25_q18")
        self.assertIsNone(lca.parse_tag("hardcore_c_a45_b25")["qmax"])   # the old names (above) have it
        self.assertEqual(lca.parse_tag("hardcore_c_a45_b25_kmax8")["kmax"], 8.)
        self.assertEqual(lca.parse_tag(lca.io.make_tag("vmc", 36.4215, -0.3632, kmax=8))["b"], -0.3632)
        for quanta, field in ((None, "ws"), (14, "ws"), (None, "wsfit"), (14, "wsfit")):
            tag = lca.io.make_tag("vmc", kmax=8, meanfield=field, quanta=quanta)
            self.assertEqual(tag, "vmc_all_a45_b25_%s%s_kmax8" % (field, "_quanta14" if quanta else ""))
            self.assertEqual([lca.parse_tag(tag)[key] for key in ("meanfield", "quanta", "kmax", "b")], [field, quanta, 8., 25.])
        for tag in ("hardcore_all_a45_b25", "vmc_ct_a41.5_b25", "vmc_s_a45_b0"):
            d = lca.parse_tag(tag)
            names = [c for c in ("central", "tensor", "spinisospin") if d[c]]
            self.assertEqual(lca.io.make_tag("hard" if d["hard"] else "vmc", d["a"], d["b"], names), tag)
        with self.assertRaises(ValueError): lca.parse_filename("/x/He4/vmc_all_a45_b25_q6/obmd.xx.dat")

    def test_provenance_header(self):
        with tempfile.TemporaryDirectory() as d:
            fn = os.path.join(d, "dens_iso_ob5.hard1.nu0.4.11.111.X1.-1-1-1-1")
            with open(fn, "w") as f:
                f.write("# 2026-01-01.00:00:00\n# provenance: command = obmd 4 2 X1 all iso hardcore /out\n"
                        "# provenance: code = abc1234 clean commit deadbeef branch master\n"
                        "# qmax = 10\n# A = 4  Z = 2# central = 1    tensor = 1    spinisospin = 1\n"
                        "# norm = 1 2 3 4 5 6 7\n# k mf\n")
                for k in (0.2, 0.0, 0.1):                              # unsorted on purpose
                    f.write(" ".join(str(k * (i + 1)) for i in range(10)) + "\n")
            dist = lca.read_distribution(fn)
            self.assertEqual(dist.provenance["command"], "obmd 4 2 X1 all iso hardcore /out")
            self.assertIn("abc1234", dist.provenance["code"])
            self.assertEqual(dist.norms["np_n"], 4.0)
            self.assertEqual(dist.params["central"], 1)
            np.testing.assert_allclose(dist.k, [0.0, 0.1, 0.2])
            np.testing.assert_allclose(dist.mf, [0.0, 0.2, 0.4])      # rows were reordered with k

    def test_bad_files(self):
        with tempfile.TemporaryDirectory() as d:
            fn = os.path.join(d, "x")
            with open(fn, "w") as f:
                f.write("# header only\n1 2 3\n")
            with self.assertRaises(ValueError):
                lca.read_distribution(fn)
            with self.assertRaises(ValueError):
                lca.read_wigner(fn)


class TestKinPairsReaders(unittest.TestCase):
    KIN = """# provenance: A = 4
# provenance: Z = 2
# provenance: name = He4
# columns: channel  T_IPM  T_LCA  T_mf  T_corr   [MeV]
pp\t2.3\t3.8\t1.8\t2.0
nn\t2.3\t3.8\t1.8\t2.0
np_p\t4.6\t10.0\t3.4\t6.6
np_n\t4.6\t10.0\t3.4\t6.6
all_p\t13.8\t27.7\t10.4\t17.3
all_n\t13.8\t27.7\t10.4\t17.3
all\t13.8\t27.7\t10.4\t17.3
"""
    PAIRS = """# provenance: A = 9
# 9 4
# T1 1 \t A1 4
# T2 1 \t A2 4
 (n l S) 
 (0 0 0) \t2.19444
 (- - 1) \t3.61111
 (- 0 -) \t2.25
 (- 1 -) \t3.61111
 (- 2 -) \t0.138889
 (- - -) \t6/6
# (n l S L) 
 (0 0 0 0) \t1.05556
"""

    def _write(self, text):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        d = tmp.name
        p = os.path.join(d, "f")
        with open(p, "w") as f:
            f.write(text)
        return p

    def test_kinenergy(self):
        k = lca.read_kinenergy(self._write(self.KIN))
        self.assertEqual(set(k.rows), set(lca.KIN_CHANNELS))
        self.assertEqual(k["np_p"]["T_corr"], 6.6)
        self.assertEqual((k.meta["name"], k.meta["A"], k.meta["Z"]), ("He4", 4, 2))
        self.assertAlmostEqual(k["all"]["T_LCA"], k["all"]["T_mf"] + k["all"]["T_corr"], places=6)

    def test_kinenergy_rejects_bad_files(self):
        with self.assertRaises(ValueError):
            lca.read_kinenergy(self._write(self.KIN.replace("all_n\t13.8\t27.7\t10.4\t17.3\n", "")))   # missing channel
        with self.assertRaises(ValueError):
            lca.read_kinenergy(self._write(self.KIN.replace("pp\t2.3\t3.8\t1.8\t2.0", "pp\t2.3\t3.8")))  # short row

    def test_pairs(self):
        p = lca.read_pairs(self._write(self.PAIRS))
        self.assertEqual((p.A, p.Z, p.T1, p.T2, p.A1, p.A2), (9, 4, 1, 1, 4, 4))
        self.assertEqual((p.l_sum, p.total), (6., 6.))
        np.testing.assert_allclose(p.l_distribution, [2.25, 3.61111, 0.138889])
        self.assertEqual(p.counts["(0 0 0)"], 2.19444)
        self.assertEqual(p.counts["(0 0 0 0)"], 1.05556)
        with self.assertRaises(ValueError):
            lca.read_pairs(self._write("# nothing\n"))

    def test_measured_charge_densities(self):
        """All fits: charge, r.m.s. radius (the one of the table, the one of data/radii), and both fits of a nucleus agree."""
        r = np.arange(0, 1401) * 0.01
        moment = lambda density, power: np.sum(r ** (2 + power) * density) * 0.01
        with open(lca.data_path("radii", "charge_radii.txt")) as f:
            radii = {(int(a), int(z)): float(x) for z, a, x, _ in (line.split() for line in f if not line.startswith("#"))}
        with open(lca.data_path("densities", "charge_densities.txt")) as f:
            rows = [line.split() for line in f if not line.startswith("#")]
        self.assertEqual(len(rows), 77)
        for A, Z, kind, first, *_ in rows:
            A, Z = int(A), int(Z)
            density = lca.measured_charge_density(A, Z, r)[kind]
            rms = np.sqrt(moment(density, 2) / moment(density, 0))
            self.assertAlmostEqual(moment(density, 0) / Z, 1., delta=1e-3, msg="%d %d %s" % (A, Z, kind))
            self.assertAlmostEqual(rms, radii[A, Z], delta=0.05, msg="%d %d %s" % (A, Z, kind))
            if kind == "SOG":
                self.assertAlmostEqual(rms, float(first), delta=0.003, msg="%d %d" % (A, Z))
        for A, Z in ((12, 6), (16, 8), (40, 20), (48, 20), (208, 82)):
            fits = lca.measured_charge_density(A, Z, r)
            self.assertEqual(sorted(fits), ["FB", "SOG"])
            self.assertLess(np.max(np.abs(fits["FB"] - fits["SOG"])), 0.04 * np.max(fits["SOG"]))
        self.assertRaises(ValueError, lca.measured_charge_density, 5, 2, r)


if __name__ == "__main__":
    unittest.main()
