"""Tests of the combined driver `lca_all` and of the batch script tools/regenerate/regenerate.py (standard library only).

Usage: test_lca_all.py <lca_all> <radius> <kinenergy> <obmd> <obwd> <regenerate.py> <data/mosh dir>
 - lca_all with steps=radius,kinenergy,obmd,obwd for 4He and 9Be (N != Z) writes the same files as the four single drivers
   (numbers equal relative 1e-9; the obmd / obwd rows are in the order of k (k, r), the same for every thread schedule), prints a `[timing]` line for the setup,
   every step and the total, and honours steps=;
 - a wrong step is rejected with exit status 2;
 - the nucleus list of the script is consistent (A and Z agree with the name, no duplicates, ascending A plan, the requested nuclei are in)
   and a dry run lists one lca_all process per nucleus, with obwd for all nuclei or those of --wigner (in the same process).
"""
import atexit
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile

lca_all, radius, kinenergy, obmd, obwd, regen, mosh = sys.argv[1:8]
tmp = tempfile.mkdtemp(prefix="lca_all_test_")
atexit.register(shutil.rmtree, tmp, ignore_errors=True)  # 40 MB, /tmp may be in memory
env = dict(os.environ, LCA_MOSH_DIR=mosh, LCA_CACHE_DIR=os.path.join(tmp, "cache"), LCA_RESULTS_DIR=os.path.join(tmp, "results"), OMP_NUM_THREADS="2")
os.makedirs(env["LCA_CACHE_DIR"]); os.makedirs(env["LCA_RESULTS_DIR"])
failures = []


def check(cond, msg):
    if not cond:
        failures.append(msg)
        print("FAIL:", msg)


def run(cmd, cwd=None):
    return subprocess.run(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)


def table(path):
    rows = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        rows.append(line.split())
    return sorted(rows)


def ordered(path):
    """True if the data rows of an obmd file are in the order of k, of an obwd file in the order of (k, r) (the writers collect the rows
    of the threads and write them sorted)"""
    keys = []
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        v = line.split()
        keys.append((float(v[0]),) if os.path.basename(path).startswith("obmd") else (float(v[0]), float(v[1])))
    return len(keys) > 1 and keys == sorted(keys) and len(set(keys)) == len(keys)


def same(a, b):
    if len(a) != len(b):
        return False
    for ra, rb in zip(a, b):
        if len(ra) != len(rb):
            return False
        for x, y in zip(ra, rb):
            try:
                fx, fy = float(x), float(y)
            except ValueError:
                if x != y:
                    return False
                continue
            if abs(fx - fy) > 1e-9 * max(abs(fx), 1e-9) and abs(fx - fy) > 1e-12:
                return False
    return True


for (A, Z, name) in [(4, 2, "He4"), (9, 4, "Be9")]:
    a_dir, s_dir = os.path.join(tmp, "all_" + name), os.path.join(tmp, "single_" + name)
    os.makedirs(a_dir); os.makedirs(s_dir)
    p = run([lca_all, str(A), str(Z), name, "hardcore", a_dir, "layout=tree", "steps=radius,kinenergy,obmd,obwd"], cwd=a_dir)
    check(p.returncode == 0, "lca_all %s exit status %d: %s" % (name, p.returncode, p.stdout[-300:]))
    phases = re.findall(r"^\[timing\] (\w+) ([0-9.eE+-]+)$", p.stdout, re.M)
    check([x[0] for x in phases] == ["setup", "radius", "kinenergy", "obmd", "obwd", "total"], "timing phases %s: %s" % (name, phases))
    check(all(float(x[1]) >= 0 for x in phases), "timing values")
    for exe, args in [(radius, ["hardcore", s_dir, "layout=tree"]), (kinenergy, ["hardcore", s_dir, "layout=tree"]),
                      (obmd, ["all", "iso", "hardcore", s_dir, "layout=tree"])]:
        q = run([exe, str(A), str(Z), name] + args, cwd=s_dir)
        check(q.returncode == 0, "%s %s" % (os.path.basename(exe), name))
    q = run([obwd, str(A), str(Z), name, "hardcore", "layout=tree"], cwd=s_dir)
    check(q.returncode == 0, "obwd %s" % name)
    singles = sorted(glob.glob(os.path.join(s_dir, name, "*", "*.dat")))
    check(len(singles) == 1 + 1 + 7 + 7, "number of single-driver files %s: %d" % (name, len(singles)))
    for f in singles:
        g = f.replace(s_dir, a_dir, 1)
        check(os.path.exists(g), "missing in lca_all output: " + os.path.relpath(g, a_dir))
        if os.path.exists(g):
            check(same(table(f), table(g)), "different numbers: " + os.path.relpath(f, s_dir))
            if os.path.basename(f).startswith(("obmd", "obwd")):
                check(ordered(f) and ordered(g), "rows not in order of k (r): " + os.path.relpath(f, s_dir))

# steps= selects what is computed
d = os.path.join(tmp, "steps"); os.makedirs(d)
p = run([lca_all, "4", "2", "He4", "hardcore", d, "layout=tree", "steps=radius"], cwd=d)
check(p.returncode == 0 and len(re.findall(r"^\[timing\]", p.stdout, re.M)) == 3, "steps=radius: setup, radius, total")
files = [os.path.basename(f) for f in glob.glob(os.path.join(d, "He4", "*", "*.dat"))]
check(files == ["radius.dat"], "steps=radius writes only radius.dat: %s" % files)
p = run([lca_all, "4", "2", "He4", "hardcore", d, "steps=radius,foo"])
check(p.returncode == 2 and "[Error]" in p.stdout, "bad step rejected with status 2")

# the batch script: plan consistency
os.environ["XDG_CONFIG_HOME"] = os.path.join(tmp, "config")   # not the settings of the user
sys.path.insert(0, os.path.dirname(regen))
import importlib.util
spec = importlib.util.spec_from_file_location("regenerate", regen)
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
ELEMENT_Z = {"He": 2, "Be": 4, "B": 5, "C": 6, "O": 8, "Ne": 10, "Al": 13, "Ar": 18, "Ca": 20, "Cr": 24, "Fe": 26, "Ni": 28, "Cu": 29,
             "Kr": 36, "Ag": 47, "Sn": 50, "Xe": 54, "Nd": 60, "W": 74, "Pt": 78, "Au": 79, "Hg": 80, "Pb": 82}
names = [n for n, _, _ in mod.NUCLEI]
check(len(names) == len(set(names)), "duplicate nuclei in the script")
for n, A, Z in mod.NUCLEI:
    m = re.fullmatch(r"([A-Z][a-z]?)(\d+)", n)
    check(m is not None and ELEMENT_Z.get(m.group(1)) == Z, "proton number of %s: %d" % (n, Z))
    check(m is not None and int(m.group(2)) == A and 0 < Z <= A and A - Z <= 126 and Z <= 126, "nucleus table entry %s %d %d" % (n, A, Z))
for n in ["He4", "Be8", "Be9", "C12", "O16", "Ne20", "Ar40", "Ca40", "Ca48", "Cr52", "Fe56", "Ni56", "Ni58", "Kr84", "Kr86", "Sn118", "Sn120",
          "Xe132", "Pt196", "Hg200", "Hg202", "Pb208", "Al27", "Au197", "Nd142", "W184"]:
    check(n in names, "nucleus missing from the script: " + n)
p = subprocess.run([sys.executable, regen, "--dry-run", "--bindir", os.path.dirname(lca_all), "--out", os.path.join(tmp, "plan")], stdout=subprocess.PIPE, universal_newlines=True)
lines = [l for l in p.stdout.splitlines() if " lca_all " in l and "steps=" in l]
check(p.returncode == 0 and len(lines) == len(names), "dry run: %d processes" % len(lines))
check(all("obwd" in l for l in lines), "obwd for all nuclei, in the same process")
check(sum(l.split()[1] == "tbmd_td" and "terms=yes" in l and "relative=yes" in l for l in p.stdout.splitlines() if len(l.split()) > 1) == len(names), "dry run: both two-body distributions for every nucleus")
def wigner_nuclei(*extra):
    p = subprocess.run([sys.executable, regen, "--dry-run", "--bindir", os.path.dirname(lca_all), "--out", os.path.join(tmp, "plan")] + list(extra), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode, {l.split()[0] for l in p.stdout.splitlines() if " lca_all " in l and "obwd" in l}
check(wigner_nuclei("--wigner", "C12,Ca40") == (0, {"C12", "Ca40"}), "--wigner list")
check(wigner_nuclei("--no-wigner") == (0, set()), "--no-wigner")
check(wigner_nuclei("--wigner", "C99")[0] != 0, "unknown nucleus in --wigner rejected")
As = [int(l.split()[2]) for l in lines]
check(As == sorted(As), "ascending A")
check(all(" hardcore " in l for l in lines), "hard core is the default")

# settings from a file: used, checked like options, overridden by the command line, directories relative to the file
def plan(*extra):
    p = subprocess.run([sys.executable, regen, "--dry-run", "--bindir", os.path.dirname(lca_all)] + list(extra), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode, p.stdout
def settings(text, file):
    os.makedirs(os.path.dirname(file), exist_ok=True)
    with open(file, "w") as f:
        f.write(text)
    return file
own = settings("[regenerate]\nout = runs\nonly = Ne22, He4\nsteps = radius\nprotect =\n    runs\n    $LCA_TEST_KEEP/old\n", os.path.join(tmp, "own", "own.ini"))
os.environ["LCA_TEST_KEEP"] = tmp
code, text = plan("--config", own)
check(code == 0 and "output " + os.path.join(tmp, "own", "runs") + "\n" in text and "Ne22   lca_all 22 10 Ne22 " in text and "2 processes" in text, "settings file: " + text)
code, text = plan("--config", own, "--only", "C12", "--out", os.path.join(tmp, "plan"))
check(code == 0 and "output " + os.path.join(tmp, "plan") + "\n" in text and "Ne22" not in text and "C12 " in text and "steps=radius" in text, "command line before the settings file: " + text)
check(plan("--config", own, "--force")[0] != 0 and plan("--config", own, "--force", "--out", os.path.join(tmp, "old"))[0] != 0
      and plan("--config", own, "--force", "--out", os.path.join(tmp, "plan"))[0] == 0, "protected directories")
check("settings from" not in plan()[1], "no settings file")
settings("[regenerate]\nwigner = none\nonly = He4\n", os.path.join(tmp, "config", "lca", "regenerate.ini"))
code, text = plan()
check(code == 0 and "settings from" in text and "obwd" not in text and "obmd" in text, "default settings file: " + text)
check("obwd" in plan("--wigner", "all")[1], "--wigner before the settings file")
os.remove(os.path.join(tmp, "config", "lca", "regenerate.ini"))
for bad in ("[regenerate]\nthread = 2\n", "[regenerate]\nthreads = two\n", "[regenerate]\nforce = yes\n", "[regenerate]\nwigner = perhaps\n", "threads = 2\n", "[other]\n"):
    code, text = plan("--config", settings(bad, os.path.join(tmp, "own", "bad.ini")))
    check(code != 0 and "Traceback" not in text, "settings file rejected: %r: %s" % (bad, text))
check(plan("--config", os.path.join(tmp, "nothing.ini"))[0] != 0, "missing settings file")
for bad in ("Xx12", "C5", "C200", "12C"):
    check(plan("--only", bad)[0] != 0, "not a nucleus: " + bad)
with open(regen) as f, open(os.path.join(os.path.dirname(regen), "regenerate.ini.example")) as g:
    script, example = f.read(), g.read()
check("Calculations" not in script and "~/Git" not in script, "no personal directories in the script")
check(plan("--config", settings(re.sub(r"(?m)^;(?!bindir|mosh)", "", example), os.path.join(tmp, "own", "example.ini")))[0] == 0, "the example is a valid settings file")

# --central vmc after a hard-core run in the same directory: nothing is taken as done, results and logs are separate; a rerun skips
batch = os.path.join(tmp, "batch")
def regenerate(*extra):
    return subprocess.run([sys.executable, regen, "--bindir", os.path.dirname(lca_all), "--out", batch, "--only", "He4", "--threads", "2", "--min-free-mb", "0"] + list(extra),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
for extra, tag, suffix in (([], "hardcore", ""), (["--central", "vmc"], "vmc", "_vmc")):
    p = regenerate(*extra)
    check(p.returncode == 0 and "ok 2" in p.stdout, "batch run %s: %s" % (tag, p.stdout[-300:]))
    d = os.path.join(batch, "He4", tag + "_all_a45_b25")
    check(all(os.path.exists(os.path.join(d, f)) for f in ("radius.dat", "kinenergy.dat", "obmd.all.dat")), "batch output of " + tag)
    check(len(glob.glob(os.path.join(d, "dens_td.*He4*"))) == 3 and len(glob.glob(os.path.join(d, "dens_rel.*He4*"))) == 3, "two-body files of " + tag)
    check(os.path.exists(os.path.join(batch, "timing%s.tsv" % suffix)) and os.path.exists(os.path.join(batch, "logs" + suffix, "He4.obmd.done")), "batch logs of " + tag)
    check("skipped 1" in regenerate(*extra).stdout, "rerun of %s skips finished steps" % tag)
os.remove(os.path.join(batch, "logs", "He4.tbmd_rel.done"))
check("ok 1" in regenerate("--steps", "tbmd_td,tbmd_rel").stdout, "--steps: only the missing step")
check("ok 1" in regenerate("--steps", "tbmd_angles").stdout and len(glob.glob(os.path.join(batch, "He4", "hardcore_all_a45_b25", "dens_td.*angles0-30-60-90"))) == 3, "optional step tbmd_angles")
check("ok 2" in regenerate("--meanfield", "ws", "--steps", "radius,tbmd_rel").stdout and len(os.listdir(os.path.join(batch, "He4", "hardcore_all_a45_b25_ws"))) > 2
      and os.path.exists(os.path.join(batch, "logs_ws", "He4.radius.done")), "Woods-Saxon mean field: own directory and logs")
# other oscillator parameters in the same directory: own results and logs, which really have these parameters; the default ones stay
other = ("--a", "48", "--b", "20.5")
default_radius = open(os.path.join(batch, "He4", "hardcore_all_a45_b25", "radius.dat")).read()
p = regenerate(*other, "--steps", "radius,tbmd_td,tbmd_rel,tbmd_angles,spectral")
d = os.path.join(batch, "He4", "hardcore_all_a48_b20.5")
check("ok 4" in p.stdout and "a = 48, b = 20.5" in p.stdout, "--a, --b: " + p.stdout[-600:])
files = sorted(f for f in glob.glob(os.path.join(d, "*")) if not f.endswith(".json"))
check(len(files) == 1 + 3 + 3 + 3 + 4, "--a, --b: files %s" % [os.path.basename(f) for f in files])
for f in files:
    if "spectral_pke" not in f:   # no comments in this format
        head = open(f).read()
        check("# provenance: a = 48\n" in head and "# provenance: b = 20.5\n" in head, "--a, --b: parameters in the header of " + os.path.basename(f))
check(open(os.path.join(batch, "He4", "hardcore_all_a45_b25", "radius.dat")).read() == default_radius and table(os.path.join(d, "radius.dat")) != table(os.path.join(batch, "He4", "hardcore_all_a45_b25", "radius.dat")), "--a, --b: the default results stay")
check(os.path.exists(os.path.join(batch, "logs_a48_b20.5", "He4.spectral.done")) and os.path.exists(os.path.join(batch, "timing_a48_b20.5.tsv")), "--a, --b: own logs")
check("skipped 1" in regenerate(*other, "--steps", "radius").stdout and "a=" not in plan("--a", "45", "--only", "He4")[1].replace("a = ", ""), "--a, --b: rerun, default values")
code, text = plan("--config", settings("[regenerate]\na = 48\nb = -0.36\nonly = He4\nmeanfield = ws\n", os.path.join(tmp, "own", "ab.ini")))
check(code == 0 and all("a=48 b=-0.36 meanfield=ws" in l for l in text.splitlines() if l.startswith("He4")), "a, b in the settings file: " + text)
for bad in (("--a", "x"), ("--a", "nan"), ("--a", "45.00001"), ("--a", "10"), ("--b", "80", "--only", "He4")):
    code, text = plan(*bad)
    check(code != 0 and "Traceback" not in text, "rejected: %s: %s" % (bad, text[-200:]))
# without the motion of the centre of mass: own directory and logs, the relative momentum distribution does not depend on it
p = regenerate("--cm", "yes", "--steps", "radius,obmd,obwd,tbmd_td,tbmd_rel,tbmd_angles,spectral")
d = os.path.join(batch, "He4", "hardcore_all_a45_b25_cm")
check("ok 4" in p.stdout and "cm = yes" in p.stdout, "--cm: " + p.stdout[-600:])
files = sorted(f for f in glob.glob(os.path.join(d, "*")) if not f.endswith(".json"))
check(len(files) == 1 + 7 + 7 + 3 + 3 + 3 + 4, "--cm: files %s" % [os.path.basename(f) for f in files])
check(all("cm=yes" in open(f).read() for f in files if "spectral_pke" not in f), "--cm: in the header of every file")
check(open(os.path.join(batch, "He4", "hardcore_all_a45_b25", "radius.dat")).read() == default_radius and table(os.path.join(d, "radius.dat")) != table(os.path.join(batch, "He4", "hardcore_all_a45_b25", "radius.dat")), "--cm: the default results stay")
check(os.path.exists(os.path.join(batch, "logs_cm", "He4.obmd.done")) and os.path.exists(os.path.join(batch, "logs_cm", "He4.obwd.done")) and os.path.exists(os.path.join(batch, "timing_cm.tsv")), "--cm: own logs")
check("skipped 1" in regenerate("--cm", "yes", "--steps", "radius,obwd").stdout, "--cm: rerun")
code, text = plan("--cm", "yes", "--steps", "obwd", "--only", "H2")
check(code != 0 and "no obwd for A = 2" in text, "--cm: deuteron: " + text)
os.remove(os.path.join(batch, "logs_cm", "He4.tbmd_rel.done"))
check("ok 1" in regenerate("--cm", "yes", "--steps", "tbmd_rel").stdout, "--cm: tbmd_rel alone")
code, text = plan("--config", settings("[regenerate]\ncm = yes\na = 48\nonly = He4\nsteps = tbmd_rel\n", os.path.join(tmp, "own", "cm.ini")))
check(code == 0 and "tbmd_rel 4 2" in text and "cm=yes" not in text, "--cm in the settings file: " + text)
check(plan("--cm", "yes", "--meanfield", "ws", "--steps", "obwd", "--only", "He4")[0] == 0, "--cm: obwd with Woods-Saxon")
for bad in (("--steps", "obwd", "--only", "H2", "--meanfield", "ws"), ("--only", "H2")):
    code, text = plan("--cm", "yes", *bad)
    check(code != 0 and "Traceback" not in text, "--cm yes rejected with %s: %s" % (bad, text[-200:]))
check(plan("--cm", "yes", "--only", "H2", "--steps", "radius,tbmd_rel")[0] == 0 and plan("--cm", "perhaps")[0] != 0, "--cm: deuteron without tbmd_td, bad value")
cache = os.path.join(tmp, "cache")
check("ok 1" in regenerate("--steps", "radius", "--only", "Li6", "--cache-dir", cache).stdout and os.path.isdir(cache) and os.path.isfile(os.path.join(batch, "Li6", "hardcore_all_a45_b25", "radius.dat")), "--cache-dir, a nucleus outside the list")
check(regenerate("--steps", "tbmd").returncode != 0, "unknown step rejected")
check(regenerate("--central", "soft").returncode == 2, "unknown central correlation rejected")

if failures:
    print("%d checks failed" % len(failures))
    sys.exit(1)
print("test_lca_all: all checks passed")
