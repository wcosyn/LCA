#!/usr/bin/env python3
"""Test of the two-body drivers tbmd_rel and tbmd_td and their selection options, 4He and 3He.

usage: test_tbmd_drivers.py <tbmd_rel> <tbmd_td> <data/mosh>

- the integral of every part agrees with its norm (1%, the k grid is finite);
- the selections S, T of the measured pair add up to the full distribution, for every k and column;
- the pair types pp, nn, np add up to all of them; the mean field integrates to the number of pairs;
- tbmd_td and tbmd_rel have the same mean-field and two-body norms and integrals (0.2%);
- options: other settings change the result and the file name, the grids have the points asked for with the same values as on the default grid,
  normalised=yes divides everything by one number, after which all parts together integrate to the number of pairs.
"""
import glob
import os
import re
import subprocess
import sys
import tempfile

rel, td, mosh = [os.path.abspath(p) for p in sys.argv[1:4]]
errors = 0


def check(ok, message):
    global errors
    if not ok:
        errors += 1
        print("FAILED:", message)


def run(exe, *args, ending=None):
    """Run a driver in an empty directory; return its output and the rows of the file it writes (check the ending of its name)."""
    with tempfile.TemporaryDirectory() as work:
        env = dict(os.environ, LCA_MOSH_DIR=mosh, LCA_CACHE_DIR=work, OMP_NUM_THREADS="4")
        out = subprocess.run([exe, *args], cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        check(out.returncode == 0, "%s %s: %s" % (exe, args, out.stdout))
        files = glob.glob(os.path.join(work, "dens_*"))
        check(len(files) == 1, "%s: one output file, found %s" % (args, files))
        if ending is not None:
            check(files[0].endswith(ending), "%s: file name %s" % (args, files[0]))
        with open(files[0]) as f:
            rows = [[float(x) for x in line.split()] for line in f if line.strip() and not line.startswith("#")]
    return out.stdout, rows


def parts(text):
    """{part: (norm, integral)} of the summary of tbmd_rel."""
    return {m[0]: (float(m[1]), float(m[2])) for m in re.findall(r"\[tbmd_rel\] (mf|2b|3b)\t+(\S+)\t+(\S+)\t", text)}


def add_up(full, selections, what, coordinates=1):
    """The rows of the selections add up to those of the full distribution (6 printed digits); the first columns are coordinates."""
    for c in range(coordinates, len(full[0])):
        size = max(abs(row[c]) for row in full)
        for i, row in enumerate(full):
            total = sum(s[i][c] for s in selections)
            if abs(total - row[c]) > 1e-3 * size + 1e-12:
                check(False, "%s: k = %g column %d: %g instead of %g" % (what, row[0], c, total, row[c]))
                return


text, full = run(rel, "4", "2", "He4")
he4 = parts(text)
check(len(he4) == 3 and len(full) == 50, "summary and rows of 4He")
for part, (norm, integral) in he4.items():
    check(abs(integral / norm - 1) < 0.01, "4He %s: norm %g integral %g" % (part, norm, integral))
runs = {(s, t): run(rel, "4", "2", "He4", "S=%d" % s, "T=%d" % t) for s in (0, 1) for t in (0, 1)}
add_up(full, [r[1] for r in runs.values()], "4He, S and T")
add_up(run(rel, "4", "2", "He4", "S=1")[1], [runs[1, 0][1], runs[1, 1][1]], "4He, S = 1")
for part in he4:
    total = sum(parts(r[0])[part][0] for r in runs.values())
    check(abs(total / he4[part][0] - 1) < 1e-4, "4He %s: norms of the S, T selections" % part)
check(abs(parts(runs[1, 0][0])["mf"][0] - 3) < 1e-6 and abs(parts(runs[0, 1][0])["mf"][0] - 3) < 1e-6, "4He: three pairs with S,T = 1,0 and 0,1")

rel3 = {p: run(rel, "3", "2", "He3", "pairs=" + p) for p in ("all", "pp", "nn", "np")}
td3 = {p: run(td, "3", "2", "He3", "pairs=" + p) for p in ("all", "pp", "nn", "np")}
for name, runs3, coordinates in (("tbmd_rel", rel3, 1), ("tbmd_td", td3, 2)):
    add_up(runs3["all"][1], [runs3[p][1] for p in ("pp", "nn", "np")], name + " 3He, pair types", coordinates)
for p, pairs in (("all", 3), ("pp", 1), ("nn", 0), ("np", 2)):
    r = parts(rel3[p][0])
    check(abs(r["mf"][0] - pairs) < 1e-6, "3He %s: number of pairs %g" % (p, r["mf"][0]))
    for part, norm_line, integral_line in (("mf", "normalisation mf", "mf integral is"), ("2b", "normalisation 2b corr", "cor integral is")):
        norm = float(re.search(norm_line + r"\s+(\S+)", td3[p][0]).group(1))
        integral = float(re.search(integral_line + r"\s+(\S+)", td3[p][0]).group(1))
        check(abs(norm - r[part][0]) < 1e-5, "3He %s %s: norms of tbmd_td and tbmd_rel" % (p, part))
        check(abs(integral - r[part][1]) < 2e-3 * max(r[part][1], 1e-6), "3He %s %s: integrals %g (tbmd_td) and %g (tbmd_rel)" % (p, part, integral, r[part][1]))

# options
text, _ = run(rel, "4", "2", "He4", "central=vmc", "correlations=central", "a=40", "b=10", ending=".100.He4.-1-1-1-1.-1-1.vmc_a40_b10")
vmc = parts(text)
check(vmc["2b"][0] < 0, "4He: the central VMC correlation alone only suppresses the wave function: %g" % vmc["2b"][0])
check(abs(vmc["2b"][1] / vmc["2b"][0] - 1) < 0.01, "4He VMC: norm and integral of the two-body part")
text, rows = run(rel, "4", "2", "He4", "--normalised=yes", ending=".-1-1.normalised")
norm = float(re.search(r"divided by the norm (\S+)", text).group(1))
n = parts(text)
check(abs(sum(v[0] for v in n.values()) - 6) < 1e-4, "4He normalised: the norms add up to 6 pairs")
check(abs(sum(v[1] for v in n.values()) - 6) < 0.02, "4He normalised: the integrals add up to 6 pairs")
check(max(abs(a * norm - b) for x, y in zip(rows, full) for a, b in zip(x[1:], y[1:])) < 2e-3 * max(y[4] for y in full), "4He normalised: every column is divided by the norm")
_, rows = run(rel, "4", "2", "He4", "kmax=6", "kstep=0.5", ending=".kmax6_kstep0.5")
check([r[0] for r in rows] == [0.5 * i for i in range(13)] and rows[:10] == full[::5], "tbmd_rel: grid of k")
_, rows3 = run(td, "3", "2", "He3", "kmax=6", "kstep=0.5", "Pmax=2", "Pstep=1", ending=".kmax6_kstep0.5_Pmax2_Pstep1")
check([r[:2] for r in rows3] == [[P, 0.5 * i] for P in (0., 1., 2.) for i in range(13)], "tbmd_td: grids of P and k")
values = {(r[0], r[1]): r[2:] for r in td3["all"][1]}
check(all(values[r[0], r[1]] == r[2:] for r in rows3 if r[1] < 4.9), "tbmd_td: same values on another grid")
text, rows3 = run(td, "3", "2", "He3", "normalised=yes", "central=vmc", "kmax=1", "Pmax=1", ending=".vmc_kmax1_Pmax1_normalised")
check(float(re.search(r"normalisation mf\s+(\S+)", text).group(1)) < 3, "tbmd_td: normalised")

_, plain = run(td, "7", "3", "Li7", "kmax=2", "kstep=0.5", "Pmax=2", "Pstep=0.5")
text, angle = run(td, "7", "3", "Li7", "kmax=2", "kstep=0.5", "Pmax=2", "Pstep=0.5", "Kmax=8", ending=".kmax2_kstep0.5_Pmax2_Pstep0.5_K2")
check("multipoles K > 2 vanish" in text, "tbmd_td: Kmax reduced to the largest multipole")
check([r[:5] for r in angle] == plain and all(len(r) == 7 for r in angle), "tbmd_td: Kmax adds the columns mf2, corr2 only")
check(all(r[5] == r[6] == 0 for r in angle if r[0] * r[1] == 0) and any(abs(r[5]) > 1e-3 * r[2] for r in angle), "tbmd_td: K = 2 vanishes at k = 0 and P = 0 and nowhere else")

print("%d errors" % errors)
sys.exit(1 if errors else 0)
