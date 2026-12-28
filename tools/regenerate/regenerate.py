#!/usr/bin/env python3
"""Regenerate the LCA results for many nuclei in the tree layout, timing and logging every calculation.

Steps per nucleus (ascending A): `radius` (norms + rms radii), `kinenergy` (kinetic energy), `obmd` (momentum distribution) and `obwd` (Wigner
distribution; for all nuclei, the ones of --wigner C12,Ca40, or none with --no-wigner) in one `lca_all` process: the nucleus (pair data,
Moshinsky brackets) is built and the norm computed once, then the steps run on them (the single drivers would repeat that setup). Then the two-body
momentum distributions, in one process: `tbmd_td relative=yes`, the files of `tbmd_td` (n2(k, P)) and `tbmd_rel` (n2(k)), both with the columns per correlation function (terms=yes), not
divided by the norms, which are in the headers. --steps limits all this, e.g. --steps tbmd_td,tbmd_rel for the two-body distributions only. The step `tbmd_angles` is not part of the default:
n2(k, P, theta) at theta = 0, 30, 60, 90 degrees, steps of 0.1 fm^-1 (`tbmd_td angles=...`). Neither is `spectral`: the spectral function P(p, E) of protons and
neutrons with the default energies, also as tables for event generators (`spectral ... pke=yes`; --pke no leaves them out, a third of the time). All with the central correlation of
--central (hardcore, the default, or vmc = the softer one) and all correlations (tensor, spin-isospin), `layout=tree`. The oscillator energy is hbar omega = a A^(-1/3) - b A^(-2/3) MeV with --a and --b (45 and 25, the driver defaults):
    <out>/<name>/<central>_all_a<a>_b<b>/{radius.dat, kinenergy.dat, obmd.<channel>.dat, obwd.<channel>.dat, *.provenance.json, dens_td.*, dens_rel.*, spectral.*, spectral_pke.*}

Settings: every option can also be in a file, by default ~/.config/lca/regenerate.ini ($XDG_CONFIG_HOME/lca/regenerate.ini), or the one of --config.
An option on the command line goes before the one in the file. tools/regenerate/regenerate.ini.example has all of them with an explanation.

Nuclei: the list NUCLEI below, or the ones of --only, which need not be in the list (symbol and mass number, for example Ne22).

Output (default: LCA_runs/regen_tree next to the repository. Best a directory without cloud synchronisation, whose client makes stray
copies of files while they are written; archive.py collects finished series in zip files):
    <out>/timing.tsv     per nucleus one line per phase of lca_all (setup = nucleus + norm, radius, kinenergy, obmd, obwd: wall seconds) and one
                         `process` line (status, wall/user/sys seconds, peak RSS, start time); one line with all columns per two-body step
    <out>/run.log        human-readable log, flushed after every line (tail -f it)
    <out>/logs/<name>.log           stdout/stderr of lca_all; <name>.tbmd_td.log of the two-body distributions (<name>.tbmd_rel.log if only this step is left)
    <out>/logs/<name>.<step>.done   marker of a finished step: a rerun only computes the missing steps (--force to redo all; refused for the directories of --protect)
    <out>/mosh_cache     Moshinsky brackets (persist between runs, new nuclei fill it; another place with --cache-dir)
With --central vmc the logs, markers and tables are separate: timing_vmc.tsv, run_vmc.log, logs_vmc/ (the results are separate anyway). The same for the
Woods-Saxon mean field, --meanfield ws: suffix _ws, results in <central>_all_a<a>_b<b>_ws/, and for other values of a or b: suffix _a<a>_b<b>, for example
timing_vmc_a48_b20_ws.tsv. --cm yes takes the motion of the centre of mass out (`cm=yes` of the drivers): suffix _cm, results in <central>_all_a<a>_b<b>_cm/. With --meanfield ws
only the steps radius, kinenergy, obmd, tbmd_td, tbmd_rel, tbmd_angles. A > 2 in tbmd_td, and not for obwd (left out); tbmd_rel does not depend on it. So any number of settings can share one output directory.

Safety: the drivers run in their own process group; SIGINT/SIGTERM of this script stops the running driver and logs it as
`interrupted`. A watchdog kills the driver (`lowmem`) if the available memory falls below --min-free-mb (an out-of-memory kill
would take the desktop with it; only where /proc/meminfo exists, on Linux). `--dry-run` only prints the plan.

Needs the installed drivers (`make install`, bin/) or --bindir. Python 3 standard library only.
Usage: regenerate.py [--out DIR] [--threads 4] [--central hardcore|vmc] [--meanfield ho|ws] [--a 45] [--b 25] [--cm no|yes] [--pke yes|no] [--only He4,C12] [--wigner all|C12,Ca40] [--no-wigner] [--steps radius,obmd,tbmd_td,...] [--bindir DIR] [--mosh-dir DIR] [--cache-dir DIR] [--min-free-mb MB] [--protect DIR] [--config FILE] [--force] [--dry-run]
"""
import argparse
import configparser
import math
import os
import re
import signal
import subprocess
import sys
import threading
import time

ONE_BODY = ["radius", "kinenergy", "obmd", "obwd"]   # the steps of lca_all
TWO_BODY = ["tbmd_td", "tbmd_rel"]                   # tbmd_td relative=yes calculates both, for one of them the driver of this name
ANGLES = "tbmd_angles"                               # optional step: tbmd_td at fixed angles between k and P, on a coarser grid
ANGLE_OPTIONS = ["angles=0,30,60,90", "kmax=4.9", "kstep=0.1", "Pmax=4.9", "Pstep=0.1"]
SPECTRAL = "spectral"                                # optional step: the spectral function
OPTIONAL = [ANGLES, SPECTRAL]
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(os.path.dirname(REPO), "LCA_runs", "regen_tree")
PATHS = ("out", "bindir", "mosh-dir", "cache-dir", "protect")   # options that are directories
NOT_IN_FILE = ("config", "force", "dry-run", "help", "no-wigner")   # only on the command line

# (name, A, Z): the default list
NUCLEI = [
    ("He4", 4, 2), ("Be8", 8, 4), ("Be9", 9, 4), ("Be10", 10, 4), ("Be11", 11, 4), ("B10", 10, 5), ("B11", 11, 5),
    ("C12", 12, 6), ("O16", 16, 8), ("O18", 18, 8), ("Ne20", 20, 10), ("Al27", 27, 13), ("Ar40", 40, 18), ("Ca40", 40, 20),
    ("Ca48", 48, 20), ("Cr52", 52, 24), ("Fe54", 54, 26), ("Fe56", 56, 26), ("Ni56", 56, 28), ("Ni58", 58, 28),
    ("Cu63", 63, 29), ("Kr84", 84, 36), ("Kr86", 86, 36), ("Ag108", 108, 47), ("Sn118", 118, 50), ("Sn120", 120, 50),
    ("Xe124", 124, 54), ("Xe132", 132, 54), ("Nd142", 142, 60), ("W184", 184, 74), ("Pt196", 196, 78), ("Au197", 197, 79),
    ("Hg200", 200, 80), ("Hg202", 202, 80), ("Pb208", 208, 82),
]

A_B = (45., 25.)   # hbar omega = a A^(-1/3) - b A^(-2/3) MeV: the defaults of the drivers

SYMBOLS = """H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd
In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U""".split()


def nucleus(name):
    """(name, A, Z) of a nucleus such as Ne22."""
    m = re.fullmatch(r"([A-Z][a-z]?)([1-9]\d*)", name)
    if not m or m.group(1) not in SYMBOLS:
        sys.exit("unknown nucleus: %r (symbol and mass number, for example Ne22)" % name)
    A, Z = int(m.group(2)), SYMBOLS.index(m.group(1)) + 1
    if not max(2, Z) <= A <= Z + 126:   # 126: the last closed shell of the code
        sys.exit("no such nucleus: %s" % name)
    return name, A, Z


def names(text):
    return [n.strip() for n in text.split(",") if n.strip()]


def mem_available_mb():
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 1024.0
    except OSError:   # not Linux: no watchdog
        pass
    return float("inf")


class Runner:
    def __init__(self, args):
        self.a = args
        self.out = os.path.abspath(args.out)
        self.bindir = os.path.abspath(args.bindir)
        self.mosh = os.path.abspath(args.mosh_dir)
        self.cache = os.path.abspath(args.cache_dir) if args.cache_dir else os.path.join(self.out, "mosh_cache")
        standard = (args.a, args.b) == A_B
        self.ab = "_a%g_b%g" % (args.a, args.b)   # as in the directory names of the drivers (Settings::tag)
        self.parameters = [] if standard else ["a=%g" % args.a, "b=%g" % args.b]
        self.tag = ("" if args.meanfield == "ho" else "_" + args.meanfield) + ("_cm" if args.cm == "yes" else "")   # end of the directory names, as in Settings::tag
        self.suffix = ("" if args.central == "hardcore" else "_" + args.central) + ("" if standard else self.ab) + self.tag   # the names without suffix are those of the hard-core runs with oscillator functions and the default a, b
        self.logdir = os.path.join(self.out, "logs" + self.suffix)
        self.child = None
        self.stop = False
        self.timing = None
        self.runlog = None

    def log(self, msg):
        line = "%s  %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
        print(line, flush=True)
        self.runlog.write(line + "\n")
        self.runlog.flush()

    def env(self):
        e = dict(os.environ)
        e["OMP_NUM_THREADS"] = str(self.a.threads)
        e["LCA_MOSH_DIR"] = self.mosh
        e["LCA_CACHE_DIR"] = self.cache
        e["LCA_RESULTS_DIR"] = os.path.join(self.out, "scratch_results")
        return e

    def on_signal(self, signum, _frame):
        self.stop = True
        self.log("signal %d received: stopping the running calculation" % signum)
        if self.child is not None:
            try:
                os.killpg(self.child.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass

    def steps_for(self, name):
        wigner = self.a.wigner == "all" or name in names(self.a.wigner)
        return [st for st in ONE_BODY + TWO_BODY + OPTIONAL if st in names(self.a.steps) and (st != "obwd" or (wigner and self.a.cm == "no"))]

    def no_wigner_note(self):
        return "--cm yes: no Wigner distributions (obwd), they are not defined without the motion of the centre of mass" if self.a.cm == "yes" and "obwd" in names(self.a.steps) and self.a.wigner != "none" else ""

    def commands(self, name, A, Z, steps):
        """The processes for these steps: (steps, arguments, working directory)."""
        one = [st for st in steps if st in ONE_BODY]
        field = self.parameters + ([] if self.a.meanfield == "ho" else ["meanfield=" + self.a.meanfield])
        cm = ["cm=yes"] if self.a.cm == "yes" else []
        jobs = [(one, ["lca_all", str(A), str(Z), name, self.a.central, self.out, "layout=tree", "steps=" + ",".join(one)] + field + cm, self.out)] if one else []
        rundir = os.path.join(self.out, name, self.a.central + "_all" + self.ab + self.tag)   # the two-body drivers write into the working directory
        both = [st for st in steps if st in TWO_BODY]
        if len(both) == 2:   # one calculation for both
            jobs.append((both, ["tbmd_td", str(A), str(Z), name, "central=" + self.a.central, "terms=yes", "relative=yes"] + field + cm, rundir))
        for st in steps:
            if st in TWO_BODY and len(both) == 1:
                jobs.append(([st], [st, str(A), str(Z), name, "central=" + self.a.central, "terms=yes"] + field + (cm if st != "tbmd_rel" else []), rundir))   # tbmd_rel: the relative momentum does not depend on cm
            elif st == ANGLES:
                jobs.append(([st], ["tbmd_td", str(A), str(Z), name, "central=" + self.a.central] + ANGLE_OPTIONS + field + cm, rundir))
            elif st == SPECTRAL:
                jobs.append(([st], ["spectral", str(A), str(Z), name, self.a.central, self.out, "pke=" + self.a.pke] + field + cm, self.out))
        return jobs

    def run_nucleus(self, name, A, Z):
        """The processes for the steps of the nucleus that are not done yet; returns their status."""
        todo = [st for st in self.steps_for(name) if self.a.force or not os.path.exists(os.path.join(self.logdir, "%s.%s.done" % (name, st)))]
        if not todo:
            self.log("skip %-6s (done)" % name)
            return ["skipped"]
        result = []
        for steps, argv, cwd in self.commands(name, A, Z, todo):
            if self.stop:
                break
            result.append(self.run_job(name, A, Z, steps, [os.path.join(self.bindir, argv[0])] + argv[1:], cwd))
            if result[-1] == "lowmem":
                self.log("available memory below %d MB: the calculation was killed; continuing with the next one" % self.a.min_free_mb)
        return result

    def run_job(self, name, A, Z, todo, argv, cwd):
        """One process; todo: its steps."""
        two_body = todo[0] not in ONE_BODY
        logfile = os.path.join(self.logdir, "%s%s.log" % (name, "." + todo[0] if two_body else ""))
        os.makedirs(cwd, exist_ok=True)
        self.log("start %-6s %-9s  %s" % (name, ",".join(todo), " ".join(argv[1:])))
        t0 = time.time()
        started = time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(t0))
        lowmem = threading.Event()
        seen = {}   # phase -> seconds, from the [timing] lines of the driver

        def scan(pos, f):
            f.seek(pos)
            while True:
                line = f.readline()
                if not line or not line.endswith("\n"):
                    break
                pos = f.tell()
                if line.startswith("[timing] "):
                    parts = line.split()
                    if len(parts) == 3 and parts[1] not in seen:
                        seen[parts[1]] = float(parts[2])
                        self.log("      %-6s %-9s done in %s" % (name, parts[1], fmt(float(parts[2]))))
                        if parts[1] in todo:
                            open(os.path.join(self.logdir, "%s.%s.done" % (name, parts[1])), "w").write(started + "\n")
            return pos

        with open(logfile, "w") as lf:
            lf.write("# %s\n" % " ".join(argv))
            lf.flush()
            self.child = subprocess.Popen(argv, cwd=cwd, env=self.env(), stdout=lf, stderr=subprocess.STDOUT, start_new_session=True)
            done = threading.Event()

            def watchdog():
                pos = 0
                with open(logfile) as rf:
                    while not done.wait(1.0):
                        pos = scan(pos, rf)
                        if mem_available_mb() < self.a.min_free_mb:
                            lowmem.set()
                            try:
                                os.killpg(self.child.pid, signal.SIGKILL)
                            except ProcessLookupError:
                                pass
                            return
                    scan(pos, rf)
            wd = threading.Thread(target=watchdog)
            wd.start()
            _, rc_status, ru = os.wait4(self.child.pid, 0)
            done.set()
            wd.join()
            self.child.returncode = 0  # reaped by wait4
            rc = os.waitstatus_to_exitcode(rc_status)
            self.child = None
        wall = time.time() - t0
        status = "ok"
        if lowmem.is_set():
            status = "lowmem"
        elif self.stop:
            status = "interrupted"
        elif rc != 0:
            status = "failed(%d)" % rc
        elif not two_body and any(st not in seen for st in todo):
            status = "incomplete"
        maxrss = ru.ru_maxrss / (1024.0**2 if sys.platform == "darwin" else 1024.0)   # macOS: bytes, Linux: kB
        if two_body and status == "ok":
            for st in todo:
                with open(os.path.join(self.logdir, "%s.%s.done" % (name, st)), "w") as f:
                    f.write(started + "\n")
        for phase in ["setup"] + todo:
            if phase in seen:
                self.timing.write("%s\t%d\t%d\t%s\tok\t%.1f\t\t\t\t%s\n" % (name, A, Z, phase, seen[phase], started))
        self.timing.write("%s\t%d\t%d\t%s\t%s\t%.1f\t%.1f\t%.1f\t%.0f\t%s\n" % (name, A, Z, "+".join(todo) if two_body else "process", status, wall, ru.ru_utime, ru.ru_stime, maxrss, started))
        self.timing.flush()
        self.log("end   %-6s %-9s %-11s wall %s  (user %.0f s, sys %.0f s, peak RSS %.0f MB)" % (name, ",".join(todo), status, fmt(wall), ru.ru_utime, ru.ru_stime, maxrss))
        return status

    def plan(self):
        nuclei = [nucleus(n) for n in dict.fromkeys(names(self.a.only))] or NUCLEI
        known = {n for n, _, _ in nuclei + NUCLEI}
        if self.a.wigner not in ("all", "none") and not set(names(self.a.wigner)) <= known:
            sys.exit("unknown nucleus in --wigner: %s" % ", ".join(sorted(set(names(self.a.wigner)) - known)))
        if not set(names(self.a.steps)) <= set(ONE_BODY + TWO_BODY + OPTIONAL):
            sys.exit("unknown step in --steps; known: %s" % ", ".join(ONE_BODY + TWO_BODY + OPTIONAL))
        if self.a.cm == "yes":
            if self.a.meanfield != "ho" and not set(names(self.a.steps)) <= {"radius", "kinenergy", "obmd", "tbmd_td", "tbmd_rel", ANGLES}:
                sys.exit("--cm yes with --meanfield ws is only there for the steps radius, kinenergy, obmd, tbmd_td, tbmd_rel, " + ANGLES)
            if names(self.a.steps) == ["obwd"]:
                sys.exit("the step obwd is only there for --cm no")
            if {"tbmd_td", ANGLES} & set(names(self.a.steps)) and any(A < 3 for _, A, _ in nuclei):
                sys.exit("--cm yes: no tbmd_td for A = 2, the pair is the whole nucleus")
        for v in (self.a.a, self.a.b):   # the names have 6 digits: two settings must not share a directory
            if not math.isfinite(v) or float("%g" % v) != v:
                sys.exit("--a, --b: a number with at most 6 digits, not %r" % v)
        for n, A, _ in nuclei:
            if self.a.a * A ** (1 / 3) <= self.a.b:
                sys.exit("--a %g --b %g: hbar omega is not positive for %s" % (self.a.a, self.a.b, n))
        return sorted(nuclei, key=lambda t: (t[1], t[2]))

    def main(self):
        steps = self.plan()
        if self.a.dry_run:
            jobs = [(n, argv) for n, A, Z in steps for _, argv, _ in self.commands(n, A, Z, self.steps_for(n))]
            for n, argv in jobs:
                print("%-6s %s" % (n, " ".join(argv)))
            print("%d processes, output %s" % (len(jobs), self.out))
            if self.no_wigner_note():
                print(self.no_wigner_note())
            return 0
        for d in (self.out, self.logdir, self.cache, os.path.join(self.out, "scratch_results")):
            os.makedirs(d, exist_ok=True)
        timing = os.path.join(self.out, "timing%s.tsv" % self.suffix)
        new = not os.path.exists(timing)
        self.timing = open(timing, "a")
        if new:
            self.timing.write("nucleus\tA\tZ\tstep\tstatus\twall_s\tuser_s\tsys_s\tmax_rss_MB\tstarted\n")
        self.runlog = open(os.path.join(self.out, "run%s.log" % self.suffix), "a")
        signal.signal(signal.SIGINT, self.on_signal)
        signal.signal(signal.SIGTERM, self.on_signal)
        ver = subprocess.run([os.path.join(self.bindir, "lca_all"), "--version"], capture_output=True, text=True).stdout.strip()
        self.log("=== regenerate: %d nuclei, steps %s, %d threads, %s central correlation, mean field %s, a = %g, b = %g, cm = %s, output %s" % (len(steps), self.a.steps, self.a.threads, self.a.central, self.a.meanfield, self.a.a, self.a.b, self.a.cm, self.out))
        if self.no_wigner_note():
            self.log(self.no_wigner_note())
        self.log("code: %s  (drivers in %s)" % (ver, self.bindir))
        t0 = time.time()
        counts = {}
        for n, A, Z in steps:
            if self.stop:
                break
            for st in self.run_nucleus(n, A, Z):
                counts[st] = counts.get(st, 0) + 1
        self.log("=== finished after %s: %s" % (fmt(time.time() - t0), ", ".join("%s %d" % kv for kv in sorted(counts.items())) or "nothing to do"))
        return 0


def fmt(sec):
    sec = int(round(sec))
    d, r = divmod(sec, 86400)
    h, r = divmod(r, 3600)
    m, s = divmod(r, 60)
    return ("%dd " % d if d else "") + "%02d:%02d:%02d" % (h, m, s)


def default_config():
    return os.path.join(os.environ.get("XDG_CONFIG_HOME") or os.path.expanduser("~/.config"), "lca", "regenerate.ini")


def config_arguments(path, known):
    """The settings of a file (section [regenerate]) as arguments, to be put in front of those of the command line. In directories ~ and
    $VARIABLES are replaced; a relative one starts at the directory of the file."""
    config = configparser.ConfigParser(interpolation=None)
    try:
        with open(path) as f:
            config.read_file(f)
        items = list(config["regenerate"].items())
    except (OSError, UnicodeDecodeError, configparser.Error) as e:
        sys.exit("cannot read the settings in %s: %s" % (path, e))
    except KeyError:
        sys.exit("%s: the section [regenerate] is missing" % path)
    out = []
    for key, value in items:
        key = key.replace("_", "-")
        if key not in known or key in NOT_IN_FILE:
            sys.exit("%s: unknown setting %r; known: %s" % (path, key, ", ".join(sorted(set(known) - set(NOT_IN_FILE)))))
        for v in value.splitlines() if key == "protect" else [value]:   # protect: one directory per line
            if key in PATHS and v.strip():
                v = os.path.join(os.path.dirname(os.path.abspath(path)), os.path.expanduser(os.path.expandvars(v.strip())))
            if v.strip():
                out.append("--%s=%s" % (key, v))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("--config", help="file with settings (default: %s, if it exists)" % default_config().replace("%", "%%"))
    ap.add_argument("--out", default=OUT, help="output directory (created; default %(default)s)")
    ap.add_argument("--threads", type=int, default=4, help="OMP_NUM_THREADS of every driver (default 4)")
    ap.add_argument("--central", choices=("hardcore", "vmc"), default="hardcore", help="central correlation function (default %(default)s; vmc is the softer one)")
    ap.add_argument("--meanfield", choices=("ho", "ws"), default="ho", help="oscillator or Woods-Saxon functions (default %(default)s)")
    ap.add_argument("--a", type=float, default=A_B[0], help="hbar omega = a A^(-1/3) - b A^(-2/3) MeV (default %(default)g)")
    ap.add_argument("--b", type=float, default=A_B[1], help="see --a (default %(default)g)")
    ap.add_argument("--cm", choices=("no", "yes"), default="no", help="yes: without the motion of the centre of mass (default %(default)s; no obwd; with --meanfield ws no obdens, charge, spectral)")
    ap.add_argument("--pke", choices=("no", "yes"), default="yes", help="step spectral: also the tables for event generators, three times the time (default %(default)s)")
    ap.add_argument("--no-wigner", action="store_true", help="the same as --wigner none")
    ap.add_argument("--wigner", default="all", help="nuclei with a Wigner distribution: all (default), none or a comma-separated list")
    ap.add_argument("--steps", default=",".join(ONE_BODY + TWO_BODY), help="comma-separated steps (default %(default)s; also tbmd_angles, spectral)")
    ap.add_argument("--only", default="", help="comma-separated nuclei, also ones that are not in the default list, e.g. He4,Ne22 (default: the list in the script)")
    ap.add_argument("--bindir", default=os.path.join(REPO, "bin"), help="directory of the drivers (default %(default)s)")
    ap.add_argument("--mosh-dir", default=os.path.join(REPO, "data", "mosh"), help="directory of the Moshinsky brackets of the repository, only read (default %(default)s)")
    ap.add_argument("--cache-dir", help="directory for new Moshinsky brackets (default: mosh_cache in the output directory)")
    ap.add_argument("--protect", action="append", default=[], metavar="DIR", help="directory with results to keep: --force refuses it (repeat for more)")
    ap.add_argument("--min-free-mb", type=int, default=1500, help="kill a calculation if MemAvailable falls below this (default %(default)s)")
    ap.add_argument("--force", action="store_true", help="redo calculations that are marked done")
    ap.add_argument("--dry-run", action="store_true", help="print the plan and exit")
    config = ap.parse_known_args()[0].config
    if not config and os.path.exists(default_config()):
        config = default_config()
    known = [s[2:] for a in ap._actions for s in a.option_strings if s.startswith("--")]
    args = ap.parse_args((config_arguments(config, known) if config else []) + sys.argv[1:])
    if args.no_wigner:
        args.wigner = "none"
    if config:
        print("settings from %s" % config, flush=True)
    if args.force and os.path.realpath(args.out) in [os.path.realpath(d) for d in args.protect]:
        sys.exit("%s is protected (--protect): use --force only with another --out" % args.out)
    if not os.path.isdir(args.mosh_dir):
        sys.exit("no directory %s with Moshinsky brackets: give --mosh-dir" % args.mosh_dir)
    if not os.path.isfile(os.path.join(args.bindir, "lca_all")):
        sys.exit("no drivers in %s: run `make install` or give --bindir" % args.bindir)
    sys.exit(Runner(args).main())


if __name__ == "__main__":
    main()
