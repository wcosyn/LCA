import contextlib
import importlib.util
import io
import os
import sys
import tempfile
import unittest
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
spec = importlib.util.spec_from_file_location("archive", os.path.join(ROOT, "tools", "regenerate", "archive.py"))
archive = importlib.util.module_from_spec(spec)
spec.loader.exec_module(archive)


class TestArchive(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.zip = os.path.join(self.tmp.name, "out", "all.zip")
        os.mkdir(os.path.dirname(self.zip))

    def write(self, series, path, text):
        file = os.path.join(self.tmp.name, series, path)
        os.makedirs(os.path.dirname(file), exist_ok=True)
        with open(file, "w") as f:
            f.write(text)

    def run_tool(self, *args):
        with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()) as err:
            status = archive.main(list(args))
        return status, out.getvalue() + err.getvalue()

    def add(self, *series):
        return self.run_tool("add", self.zip, *[os.path.join(self.tmp.name, s) for s in series])

    def test_series(self):
        file = "C12/hardcore_all_a45_b25/obmd.all.dat"
        self.write("one", file, "# provenance: code = v1.0-3-gabc\n0 2.0 1e-17\n1 1.0 0\n")
        self.write("one", "mosh_cache/recmosh.dat", "x")
        self.write("one", "C12/hardcore_all_a45_b25/obmd.all (2).dat", "x")
        self.write("one", "logs/C12.log", "done")
        self.assertEqual(self.add("one")[0], 0)
        # the same numbers up to rounding, and a new nucleus
        self.write("two", file, "# other date\n0 2.00000000001 0\n1 1.0 0\n")
        self.write("two", "Pb208/vmc_all_a45_b25/spectral.p.dat", "0 1\n")
        self.assertIn("1 files added, 1 already there", self.add("two")[1])
        with zipfile.ZipFile(self.zip) as z:
            self.assertEqual(sorted(z.namelist()),
                             sorted(["README.txt", file, "_logs/one/logs/C12.log", "_index/one.csv",
                                     "Pb208/vmc_all_a45_b25/spectral.p.dat", "_index/two.csv"]))
            self.assertIn("v1.0-3-gabc", z.read("_index/one.csv").decode())
            self.assertIn(b"2.0 1e-17", z.read(file))      # the first one stays
        # the same series again with one more file: second index
        self.write("two", "Hg200/vmc_all_a45_b25/spectral.p.dat", "0 1\n")
        self.add("two")
        self.assertIn("_index/two_2.csv", self.run_tool("list", self.zip, "_index/*")[1])
        # other numbers: refused, archive unchanged
        with open(self.zip, "rb") as f:
            before = f.read()
        self.write("three", "O16/hardcore_all_a45_b25/obmd.all.dat", "0 1\n")
        self.write("three", file, "0 2.001 0\n1 1.0 0\n")
        status, text = self.add("three")
        self.assertEqual(status, 1)
        self.assertIn("differs", text)
        with open(self.zip, "rb") as f:
            self.assertEqual(f.read(), before)
        self.assertEqual([f for f in os.listdir(self.tmp.name) if f.endswith(".part")], [])

        text = self.run_tool("list", self.zip)[1]
        self.assertRegex(text, r"number of nuclei +obmd +spectral\n")
        self.assertRegex(text, r"vmc_all_a45_b25 +- +2\n")
        out = os.path.join(self.tmp.name, "extracted")
        self.assertEqual(self.run_tool("get", self.zip, out, "C12/*obmd*")[0], 0)
        self.assertTrue(os.path.exists(os.path.join(out, file)))
        self.assertFalse(os.path.exists(os.path.join(out, "Pb208")))
        self.assertEqual(self.run_tool("get", self.zip, out, "U238/*")[0], 1)
        self.assertEqual(self.run_tool("check", self.zip)[0], 0)


if __name__ == "__main__":
    unittest.main()
