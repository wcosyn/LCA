#!/usr/bin/env python3
"""Test of the two-body drivers tbmd_rel, tbmd_td and tbmd_rel_triplets (slow reference) and their selection options, 4He and 3He.

usage: test_tbmd_drivers.py <tbmd_rel_triplets> <tbmd_rel> <tbmd_td> <data/mosh>

- the integral of every part agrees with its norm (1%, the k grid is finite);
- the selections S, T of the measured pair add up to the full distribution, for every k and column;
- the pair types pp, nn, np add up to all of them; the mean field integrates to the number of pairs;
- tbmd_td and tbmd_rel_triplets have the same mean-field, two-body and (all pairs) three-body norms and integrals (0.2%);
- measured_S=each, measured_T=each: the files of the single selections; relative=yes: those of tbmd_rel;
- the selections of the correlated pair in tbmd_td (values: test_state_selection);
- tbmd_rel: the same columns as tbmd_rel_triplets and the sum over P of tbmd_td, options and file names;
- options: other settings change the result and the file name, the grids have the points asked for with the same values as on the default grid,
  normalised=yes divides everything by one number, after which all parts together integrate to the number of pairs.
"""
import glob
import os
import re
import subprocess
import sys
import tempfile

rel, new, td, mosh = [os.path.abspath(p) for p in sys.argv[1:5]]  # rel: the slow reference
errors = 0


def check(ok, message):
    global errors
    if not ok:
        errors += 1
        print("FAILED:", message)


def run(exe, *args, ending=None):
    """Run a driver in an empty directory; return its output and the rows of the file it writes (check the ending of its name).
    tbmd_td and tbmd_rel without pairs= write three files (pp, nn, np): their sum, with the P, k of the first."""
    if exe == td and not any(a.startswith("terms=") for a in args):  # the columns per correlation function (default) have a test of their own
        args += ("terms=no",)
    if exe == td:  # the defaults are pairs=each (tested below), triplets=yes and terms=yes
        if ending is not None and "triplets=no" in args:
            ending = re.sub("(_normalised)?$", r"_notriplets\1", ending, count=1)
        if ending is not None and "terms=no" in args:
            ending = re.sub("[.]?(_normalised)?$", lambda m: ("_noterms" if len(ending) > 1 else ending) + (m.group(1) or ""), ending, count=1)
    with tempfile.TemporaryDirectory() as work:
        env = dict(os.environ, LCA_MOSH_DIR=mosh, LCA_CACHE_DIR=work, OMP_NUM_THREADS="4")
        out = subprocess.run([exe, *args], cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        check(out.returncode == 0, "%s %s: %s" % (exe, args, out.stdout))
        files = glob.glob(os.path.join(work, "dens_*"))
        count = 3 if exe in (td, new) and not any(a.startswith("pairs=") for a in args) else 1
        check(len(files) == count, "%s: %d output file(s), found %s" % (args, count, files))
        tables = []
        for name in files:
            if ending is not None:
                check(name.endswith(ending), "%s: file name %s" % (args, name))
            with open(name) as f:
                tables.append([[float(x) for x in line.split()] for line in f if line.strip() and not line.startswith("#")])
        first = 2 if exe == td else 1  # P, k or k
        rows = tables[0] if count == 1 else [list(r[0][:first]) + [sum(x) for x in zip(*(t[first:] for t in r))] for r in zip(*tables)]
    return out.stdout, rows


def found(pattern, text):
    """The number after the pattern, added over the files of a run."""
    return sum(float(x) for x in re.findall(pattern + r"\s+([-+.0-9e]+)", text))


def parts(text):
    """{part: (norm, integral)} of the summary of tbmd_rel_triplets."""
    return {m[0]: (float(m[1]), float(m[2])) for m in re.findall(r"\[tbmd_rel_triplets\] (mf|2b|3b)\t+(\S+)\t+(\S+)\t", text)}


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
td3 = {p: run(td, "3", "2", "He3", *(["pairs=" + p] if p != "all" else []), "triplets=no") for p in ("all", "pp", "nn", "np")}
for name, runs3, coordinates in (("tbmd_rel_triplets", rel3, 1), ("tbmd_td", td3, 2)):
    add_up(runs3["all"][1], [runs3[p][1] for p in ("pp", "nn", "np")], name + " 3He, pair types", coordinates)
for p, pairs in (("all", 3), ("pp", 1), ("nn", 0), ("np", 2)):
    r = parts(rel3[p][0])
    check(abs(r["mf"][0] - pairs) < 1e-6, "3He %s: number of pairs %g" % (p, r["mf"][0]))
    for part, norm_line, integral_line in (("mf", "normalisation mf", "mf integral is"), ("2b", "normalisation 2b corr", "cor integral is")):
        norm = found(norm_line, td3[p][0])
        integral = found(integral_line, td3[p][0])
        check(abs(norm - r[part][0]) < 1e-5, "3He %s %s: norms of tbmd_td and tbmd_rel_triplets" % (p, part))
        check(abs(integral - r[part][1]) < 2e-3 * max(r[part][1], 1e-6), "3He %s %s: integrals %g (tbmd_td) and %g (tbmd_rel_triplets)" % (p, part, integral, r[part][1]))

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
check([r[0] for r in rows] == [0.5 * i for i in range(13)] and rows[:10] == full[::5], "tbmd_rel_triplets: grid of k")
norms = {p: found("normalisation 3b corr", td3[p][0]) for p in td3}
check(abs(norms["all"] - parts(rel3["all"][0])["3b"][0]) < 1e-5, "3He: three-body norm of all pairs")
check(norms["nn"] == 0 and abs(norms["pp"] + norms["np"] - norms["all"]) < 1e-5, "3He: three-body norms of the measured pair types")
_, rows3 = run(td, "3", "2", "He3", "kmax=6", "kstep=0.5", "Pmax=2", "Pstep=1", "triplets=no", ending=".kmax6_kstep0.5_Pmax2_Pstep1")
check([r[:2] for r in rows3] == [[P, 0.5 * i] for P in (0., 1., 2.) for i in range(13)], "tbmd_td: grids of P and k")
values = {(r[0], r[1]): r[2:] for r in td3["all"][1]}
check(all(values[r[0], r[1]] == r[2:] for r in rows3 if r[1] < 4.9), "tbmd_td: same values on another grid")
normalised = {}
for p, pairs in (("all", 21), ("pp", 3), ("nn", 6), ("np", 12)):  # every pair type is divided by its own norm
    text, rows = run(td, "7", "3", "Li7", *(["pairs=" + p] if p != "all" else []), "normalised=yes", "central=vmc", "kstep=0.1", "Pstep=0.1", "triplets=no", ending=".vmc_kstep0.1_Pstep0.1_normalised")
    total = sum(found("normalisation " + part, text) for part in ("mf", "2b corr", "3b corr"))
    check(abs(total - pairs) < 1e-4, "7Li %s normalised: the norms add up to %d pairs, %g" % (p, pairs, total))
    integral = found("tot integral is", text)
    check(abs(integral / pairs - 1) < 0.01, "7Li %s normalised: integral %g" % (p, integral))
    normalised[p] = rows
add_up(normalised["all"], [normalised[p] for p in ("pp", "nn", "np")], "7Li normalised, pair types", 2)

# parts, multipoles and angles; columns P k mf corr 3b total, then those of the multipoles and angles
grid = ("kmax=2", "kstep=0.5", "Pmax=2", "Pstep=0.5")
_, full = run(td, "7", "3", "Li7", *grid, "triplets=no", ending=".kmax2_kstep0.5_Pmax2_Pstep0.5")
_, three = run(td, "7", "3", "Li7", "parts=3b", *grid, "triplets=no", ending="_Pstep0.5_3b")
_, two = run(td, "7", "3", "Li7", "parts=2b", *grid, ending="_Pstep0.5_2b")
check([r[:2] + [r[4]] for r in full] == three and [r[:4] for r in full] == [r[:4] for r in two], "tbmd_td: parts=2b and parts=3b are the columns of the full file")
check(all(abs(r[2] + r[3] + r[4] - r[5]) < 1e-4 * r[5] + 1e-12 for r in full), "tbmd_td: total")
_, wide = run(td, "7", "3", "Li7", *grid, "Kmax=2", "angles=90,0,45", "triplets=no", ending="_K2_angles0-45-90")
check([r[:6] for r in wide] == full and all(len(r) == 6 + 3 + 3 * 4 for r in wide), "tbmd_td: columns of Kmax=2 and three angles")
for part in (0, 1):  # mean field and two-body part: K = 0, 2 are all multipoles
    for a, legendre in enumerate((1., 0.25, -0.5)):  # P_2(cos theta)
        check(all(abs(r[9 + 4 * a + part] - 0.5 * (r[2 + part] + legendre * r[6 + part])) < 1e-4 * abs(r[2 + part]) + 1e-12 for r in wide), "tbmd_td: angle %d from the multipoles" % a)
# triplets=yes (default): columns per correlated pair + spectator after all others, for K = 0, K = 2 and the angles; they add up to the 3b columns
for p, count in (("pp", 2), ("nn", 2), ("np", 4)):
    options = ("pairs=" + p, "Kmax=2", "angles=0,45", "normalised=yes")
    _, plain = run(td, "7", "3", "Li7", *grid, *options, "triplets=no")
    text, rows = run(td, "7", "3", "Li7", *grid, *options, ending="_K2_angles0-45_normalised")
    first = len(plain[0])
    check([r[:first] for r in rows] == plain and all(len(r) == first + 4 * count for r in rows), "tbmd_td triplets %s: columns" % p)
    for quantity, column in enumerate((4, 8, 11, 15)):  # 3b, 3b2, 3b@0, 3b@45
        size = max(abs(r[column]) for r in plain)
        check(all(abs(sum(r[first + quantity * count:first + (quantity + 1) * count]) - r[column]) < 1e-5 * size for r in rows), "tbmd_td triplets %s: sum of quantity %d" % (p, quantity))
    norms = [float(x) for x in re.findall(r"correlated pair \+ spectator \S+\s+(\S+)", text)]
    total = float(re.search(r"normalisation 3b corr\s+(\S+)", text).group(1))
    check(len(norms) == count and abs(sum(norms) - total) < 1e-4 * total, "tbmd_td triplets %s: norms" % p)
# terms=yes: the correlated part per correlation function after all other columns; integrated over P it is that of tbmd_rel
coarse = ("kmax=2", "kstep=0.5", "Pmax=8", "Pstep=0.1")
for part, corr in (("all", (3, 4)), ("2b", (3,)), ("3b", (2,))):
    options = ("parts=" + part, "triplets=no") if part != "2b" else ("parts=2b",)
    _, plain = run(td, "7", "3", "Li7", *coarse, *options)
    text, rows = run(td, "7", "3", "Li7", *coarse, *options, "terms=yes")
    first = len(plain[0])
    check([r[:first] for r in rows] == plain and all(len(r) == first + 6 for r in rows), "tbmd_td terms, parts=%s: columns" % part)
    size = max(abs(sum(r[c] for c in corr)) for r in plain)
    check(all(abs(sum(r[first:]) - sum(r[c] for c in corr)) < 1e-4 * size for r in rows), "tbmd_td terms, parts=%s: sum" % part)
    _, relative = run(new, "7", "3", "Li7", "kmax=2", "kstep=0.5", *options)
    for t in range(6):
        size = max(abs(r[-6 + t]) for r in relative)
        for i, r in enumerate(relative):
            integral = sum(0.1 * x[0] ** 2 * x[first + t] for x in rows if x[1] == r[0])
            check(size > 1e-5 and abs(integral - r[-6 + t]) < 1e-3 * size, "tbmd_td terms, parts=%s, term %d, k = %g: %g and %g" % (part, t, r[0], integral, r[-6 + t]))
run(td, "7", "3", "Li7", *grid, "terms=yes", ending=".kmax2_kstep0.5_Pmax2_Pstep0.5")
# pairs=each: the same files as from three runs, from one calculation
# part of the pairs at small separation: two more columns, the others stay; the correlated pairs are close ones
_, near = run(td, "7", "3", "Li7", *grid, "separation=2.5", ending="_Pstep0.5_separation2.5")
_, plain = run(td, "7", "3", "Li7", *grid)
check(all(len(x) == len(y) + 2 for x, y in zip(near, plain)), "separation: two more columns")
check(sum(x[1]**2 * x[0]**2 * x[-2] for x in near) < 0.7 * sum(x[1]**2 * x[0]**2 * x[2] for x in near), "separation: a part of the mean field")

def data(work, *args, exe=td, options=(*grid, "Kmax=2", "angles=30")):
    env = dict(os.environ, LCA_MOSH_DIR=mosh, LCA_CACHE_DIR=os.path.join(work, "cache"), OMP_NUM_THREADS="4")
    os.makedirs(env["LCA_CACHE_DIR"], exist_ok=True)
    out = subprocess.run([exe, "7", "3", "Li7", *options, *args], cwd=work, env=env, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, universal_newlines=True)
    check(out.returncode == 0, "%s %s: %s" % (exe, args, out.stdout))
    result = {}
    for path in glob.glob(os.path.join(work, "dens_*")):
        with open(path) as f:
            result[os.path.basename(path)] = [line for line in f if not re.match(r"# (provenance|\d{4}-)", line)]
    return result


def same(x, y):
    """The same files with the same comments and numbers; sums in another order (threads) differ in the last bits, columns that cancel are noise."""
    def split(files):
        return {name: ([line for line in lines if line.startswith("#") and "integral" not in line], [[float(v) for v in line.split()] for line in lines if not line.startswith("#")]) for name, lines in files.items()}
    x, y = split(x), split(y)
    if x.keys() != y.keys() or any(x[name][0] != y[name][0] for name in x):
        return False
    size = max(abs(v) for _, rows in x.values() for r in rows for v in r)
    return all(len(r) == len(q) and all(abs(v - w) < 2e-5 * abs(v) + 1e-12 * size for v, w in zip(r, q)) for name in x for r, q in zip(x[name][1], y[name][1]))


with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
    each = data(a)
    for p in ("pp", "nn", "np"):
        single = data(b, "pairs=" + p)
    check(len(each) == 3 and same(each, single), "tbmd_td: pairs=each writes the files of the three pair types")
# measured_S=each, measured_T=each: the same files as from four (two) runs, from one calculation
for exe, options in ((td, (*grid, "Kmax=2", "angles=30")), (new, ("kmax=2", "kstep=0.5"))):
    with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b, tempfile.TemporaryDirectory() as c, tempfile.TemporaryDirectory() as d:
        each = data(a, "measured_S=each", "measured_T=each", exe=exe, options=options)
        for s in (0, 1):
            for t in (0, 1):
                single = data(b, "measured_S=%d" % s, "measured_T=%d" % t, exe=exe, options=options)
        check(len(each) == 12 and same(each, single), "%s: measured_S=each measured_T=each writes the files of the four combinations" % exe)
        each, single = data(c, "measured_S=1", "measured_T=each", exe=exe, options=options), {name: lines for name, lines in single.items() if "_mS1_" in name}
        check(len(each) == 6 and same(each, single), "%s: measured_S=1 measured_T=each writes the files of both isospins" % exe)
        # the former names mS=, mT= give the same files
        former = data(d, "mS=1", "mT=each", exe=exe, options=options)
        check(former.keys() == each.keys() and same(former, each), "%s: mS=, mT= are still read" % exe)
# relative=yes: also the files of tbmd_rel, on its own default grid or on the one that is given
for options in (("measured_S=1", "measured_T=each"), ("meanfield=ws", "quanta=8", "Pmax=2", "Pstep=0.5"), ("kmax=2", "kstep=0.5", "Pmax=2", "Pstep=0.5", "normalised=yes", "lA=0")):
    with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
        both = data(a, *options, "relative=yes", options=())
        data(b, *options, options=())
        single = data(b, *[o for o in options if not o.startswith("P")], exe=new, options=())
        check(len(both) == (12 if "measured_T=each" in options else 6) and same(both, single), "tbmd_td relative=yes writes the files of tbmd_td and tbmd_rel: %s" % (options,))

# selection of the correlated pair: names, sums, printed norms and integrals; without the three-body part S, T, n, l mean the same in tbmd_rel_triplets
grid7 = (*grid, "triplets=no")
_, all7 = run(td, "7", "3", "Li7", *grid7)
add_up(all7, [run(td, "7", "3", "Li7", *grid7, "S=%d" % s, ending=".kmax2_kstep0.5_Pmax2_Pstep0.5_S%d" % s)[1] for s in (0, 1)], "tbmd_td 7Li, S", 2)
chosen = ("nA=0", "lA=1", "lB=1", "T=1")
text, _ = run(td, "7", "3", "Li7", *chosen, "parts=2b", ending="._nA0_lA1_lB1_T1_2b".replace("._", "."))
ref, _ = run(rel, "7", "3", "Li7", *chosen, "parts=2b")
for part, norm_line, integral_line in (("mf", "normalisation mf", "mf integral is"), ("2b", "normalisation 2b corr", "cor integral is")):
    norm, integral = parts(ref)[part]
    check(norm != 0 and abs(found(norm_line, text) / norm - 1) < 1e-4, "7Li selection, %s: norm" % part)
    check(abs(found(integral_line, text) / integral - 1) < 5e-3, "7Li selection, %s: integral" % part)
chosen = ("nA=0", "nB=1", "lB=0")  # bra and ket different
text, _ = run(td, "7", "3", "Li7", *grid7, *chosen)
ref, _ = run(rel, "7", "3", "Li7", *chosen, "kstep=1")
for part, norm_line in (("2b", "normalisation 2b corr"), ("3b", "normalisation 3b corr")):
    norm = parts(ref)[part][0]
    check(abs(norm) > 1e-5 and abs(found(norm_line, text) / norm - 1) < 1e-3, "7Li bra and ket different, %s: norm %g and %g" % (part, found(norm_line, text), norm))
_, sel_norm = run(td, "7", "3", "Li7", *grid7, "pairs=pp", "S=0", "normalised=yes", ending="_S0_normalised")
_, sel_plain = run(td, "7", "3", "Li7", *grid7, "pairs=pp", "S=0")
_, all_norm = run(td, "7", "3", "Li7", *grid7, "pairs=pp", "normalised=yes")
_, all_plain = run(td, "7", "3", "Li7", *grid7, "pairs=pp")
check(abs(sel_norm[0][2] / sel_plain[0][2] - all_norm[0][2] / all_plain[0][2]) < 1e-4, "tbmd_td: a selection is divided by the norm of all states")

_, r2 = run(rel, "4", "2", "He4", "parts=2b", ending=".2b")
_, r3 = run(rel, "4", "2", "He4", "parts=3b", ending=".3b")
_, r4 = run(rel, "4", "2", "He4")
add_up(r4, [r2, r3], "tbmd_rel_triplets: parts=2b and parts=3b")
check(all(r[3] == 0 for r in r2) and all(r[1] == r[2] == 0 for r in r3), "tbmd_rel_triplets: the other parts are 0")

_, plain = run(td, "7", "3", "Li7", "kmax=2", "kstep=0.5", "Pmax=2", "Pstep=0.5", "parts=2b")
text, angle = run(td, "7", "3", "Li7", "kmax=2", "kstep=0.5", "Pmax=2", "Pstep=0.5", "Kmax=8", "parts=2b", ending=".kmax2_kstep0.5_Pmax2_Pstep0.5_2b_K2")
check("multipoles K > 2 of the mean field and the two-body part vanish" in text, "tbmd_td: Kmax reduced to the largest multipole")
check([r[:5] for r in angle] == plain and all(len(r) == 7 for r in angle), "tbmd_td: Kmax adds the columns mf2, corr2 only")
check(all(r[5] == r[6] == 0 for r in angle if r[0] * r[1] == 0) and any(abs(r[5]) > 1e-3 * r[2] for r in angle), "tbmd_td: K = 2 vanishes at k = 0 and P = 0 and nowhere else")

# tbmd_rel: columns k mf corr 3b total [3b per channel] central ... te/si
_, table = run(new, "4", "2", "He4", "triplets=no", ending=".111.He4.notriplets")  # 7Li in test_state_selection
_, reference = run(rel, "4", "2", "He4")
check(len(table) == 50 and all(len(r) == 11 for r in table), "tbmd_rel: rows and columns")
for c in range(1, 11):
    size = max(abs(r[c]) for r in reference)
    check(all(abs(x[c] - y[c]) < 6e-4 * size + 3e-6 for x, y in zip(table, reference)), "tbmd_rel: column %d against tbmd_rel_triplets" % c)
grid = ("kstep=0.7", "Pstep=0.1", "Pmax=9", "kmax=2.1")
for p, count in (("pp", 2), ("np", 4)):
    options = ("pairs=" + p, "normalised=yes", "lA=0", "S=1", "central=vmc")
    text, one = run(new, "7", "3", "Li7", *options, "kstep=0.7", "kmax=2.1", "terms=no", ending=".vmc_kmax2.1_kstep0.7_lA0_S1_noterms_normalised")
    _, two = run(td, "7", "3", "Li7", *options, *grid)
    check(all(len(r) == 5 + count for r in one), "tbmd_rel %s: columns" % p)
    for i, row in enumerate(one):
        for c in range(1, len(row)):
            total = sum(0.1 * r[0] ** 2 * r[c + 1] for r in two if abs(r[1] - row[0]) < 1e-6)
            check(abs(total - row[c]) < 1e-4 * abs(row[4]), "tbmd_rel %s: k = %g column %d: %g, sum over P %g" % (p, row[0], c, row[c], total))
_, r2 = run(new, "4", "2", "He4", "pairs=np", "parts=2b", ending=".He4.2b")
_, r3 = run(new, "4", "2", "He4", "pairs=np", "parts=3b", ending=".He4.3b")
_, r4 = run(new, "4", "2", "He4", "pairs=np")
check([r[:3] for r in r2] == [r[:3] for r in r4] and [r[1:6] for r in r3] == [[r[3]] + r[5:9] for r in r4], "tbmd_rel: parts=2b and parts=3b are the columns of the full file")
check(all(abs(a[4 + t] + b[6 + t] - c[9 + t]) < 1e-5 * r4[0][9 + t] + 1e-9 for a, b, c in zip(r2, r3, r4) for t in (0, 2)), "tbmd_rel: terms of the parts")

print("%d errors" % errors)
sys.exit(1 if errors else 0)
