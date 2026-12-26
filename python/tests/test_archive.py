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
        self.archive = os.path.join(self.tmp.name, "out", "reference")
        os.mkdir(os.path.dirname(self.archive))

    def write(self, series, path, text):
        file = os.path.join(self.tmp.name, series, path)
        os.makedirs(os.path.dirname(file), exist_ok=True)
        with open(file, "w") as f:
            f.write(text)

    def run_tool(self, *args):
        with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()) as err:
            status = archive.main(list(args))
        return status, out.getvalue() + err.getvalue()

    def bytes(self):
        """{file: content} of the archive."""
        out = {}
        for name in os.listdir(self.archive):
            with open(os.path.join(self.archive, name), "rb") as f:
                out[name] = f.read()
        return out

    def add(self, *series):
        return self.run_tool("add", self.archive, *[os.path.join(self.tmp.name, s) for s in series])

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
        one = self.bytes()
        self.assertIn("1 files added, 1 already there", self.add("two")[1])
        with zipfile.ZipFile(os.path.join(self.archive, "one.zip")) as z:
            self.assertEqual(sorted(z.namelist()), sorted(["README.txt", file, "_logs/one/logs/C12.log", "_index/one.csv"]))
            self.assertIn("v1.0-3-gabc", z.read("_index/one.csv").decode())
            self.assertIn(b"2.0 1e-17", z.read(file))      # the first one stays
        with zipfile.ZipFile(os.path.join(self.archive, "two.zip")) as z:
            self.assertEqual(sorted(z.namelist()), ["Pb208/vmc_all_a45_b25/spectral.p.dat", "README.txt", "_index/two.csv"])
        self.assertEqual(self.bytes()["one.zip"], one["one.zip"])   # not written again
        # the same series again: nothing new, then one more file in a second zip file
        self.add("two")
        self.assertEqual(sorted(os.listdir(self.archive)), ["SHA256SUMS", "one.zip", "two.zip"])
        self.write("two", "Hg200/vmc_all_a45_b25/spectral.p.dat", "0 1\n")
        self.add("two")
        self.assertIn("_index/two.2.csv", self.run_tool("list", self.archive, "_index/*")[1])
        self.assertEqual(sorted(os.listdir(self.archive)), ["SHA256SUMS", "one.zip", "two.2.zip", "two.zip"])
        # other numbers: refused, archive unchanged
        before = self.bytes()
        self.write("three", "O16/hardcore_all_a45_b25/obmd.all.dat", "0 1\n")
        self.write("three", file, "0 2.001 0\n1 1.0 0\n")
        status, text = self.add("three")
        self.assertEqual(status, 1)
        self.assertIn("differs", text)
        self.assertEqual(self.bytes(), before)
        self.assertEqual([f for f in os.listdir(self.tmp.name) if f.endswith(".part")], [])

        text = self.run_tool("list", self.archive)[1]
        self.assertRegex(text, r"number of nuclei +obmd +spectral\n")
        self.assertRegex(text, r"vmc_all_a45_b25 +- +2\n")
        out = os.path.join(self.tmp.name, "extracted")
        self.assertEqual(self.run_tool("get", self.archive, out, "C12/*obmd*")[0], 0)
        self.assertTrue(os.path.exists(os.path.join(out, file)))
        self.assertFalse(os.path.exists(os.path.join(out, "Pb208")))
        self.assertEqual(self.run_tool("get", self.archive, out, "U238/*")[0], 1)
        self.assertEqual(self.run_tool("check", self.archive)[0], 0)

    def test_parts(self):
        """A large series is divided, two series in one call must agree, damage is found."""
        for i in range(6):   # digits that cannot be compressed much
            self.write("big", f"C12/a/obmd.{i}.dat", "".join(f"{(k * 7919 + i * 104729) ** 5 % 10 ** 12} 1\n" for k in range(3000)))
        self.write("same", "C12/a/obmd.0.dat", "0 1\n")
        self.assertIn("differs", self.add("big", "same")[1])
        self.assertFalse(os.path.exists(self.archive))
        self.assertEqual(sorted(os.listdir(self.tmp.name)), ["big", "out", "same"])   # no unfinished files
        self.assertEqual(self.run_tool("add", self.archive, os.path.join(self.tmp.name, "big"), "--max-mb", "0.05")[0], 0)
        parts = sorted(f for f in os.listdir(self.archive) if f.endswith(".zip"))
        self.assertGreater(len(parts), 2)
        self.assertEqual(parts, [f"big.{i + 1}.zip" for i in range(len(parts))])
        self.assertTrue(all(len(data) < 60000 for data in self.bytes().values()))
        self.assertEqual(len(self.run_tool("list", self.archive, "C12/*")[1].split()), 6)
        self.assertIn(f"in {len(parts)} zip files", self.run_tool("check", self.archive)[1])
        single = os.path.join(self.archive, parts[0])
        self.assertEqual(self.run_tool("check", single)[0], 0)
        self.assertEqual(self.run_tool("add", single, os.path.join(self.tmp.name, "same"))[0], 1)
        data = self.bytes()[parts[1]]
        with open(os.path.join(self.archive, parts[1]), "wb") as f:   # a valid zip file, but not this one
            f.write(self.bytes()[parts[0]])
        self.assertIn(f"{parts[1]} is not the file", self.run_tool("check", self.archive)[1])
        with open(os.path.join(self.archive, parts[1]), "wb") as f:
            f.write(data)
        os.remove(single)
        self.assertIn("differ: big.1.zip", self.run_tool("check", self.archive)[1])


if __name__ == "__main__":
    unittest.main()
