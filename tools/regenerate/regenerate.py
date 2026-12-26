#!/usr/bin/env python3
"""Regenerate the LCA results for many nuclei in the tree layout, timing and logging every calculation.

Steps per nucleus (ascending A): `radius` (norms + rms radii), `kinenergy` (kinetic energy), `obmd` (momentum distribution) and `obwd` (Wigner
distribution; for all nuclei, the ones of --wigner C12,Ca40, or none with --no-wigner) in one `lca_all` process: the nucleus (pair data,
Moshinsky brackets) is built and the norm computed once, then the steps run on them (the single drivers would repeat that setup). Then the two-body
momentum distributions, in one process: `tbmd_td relative=yes`, the files of `tbmd_td` (n2(k, P)) and `tbmd_rel` (n2(k)), both with the columns per correlation function (terms=yes), not
divided by the norms, which are in the headers. --steps limits all this, e.g. --steps tbmd_td,tbmd_rel for the two-body distributions only. The step `tbmd_angles` is not part of the default:
n2(k, P, theta) at theta = 0, 30, 60, 90 degrees, steps of 0.1 fm^-1 (`tbmd_td angles=...`). Neither is `spectral`: the spectral function P(p, E) of protons and
neutrons with the default energies, also as tables for event generators (`spectral ... pke=yes`; not with --meanfield ws). All with the central correlation of
--central (hardcore, the default, or vmc = the softer one) and all correlations (tensor, spin-isospin), a = 45, b = 25 (the driver defaults), `layout=tree`:
    <out>/<name>/<central>_all_a45_b25/{radius.dat, kinenergy.dat, obmd.<channel>.dat, obwd.<channel>.dat, *.provenance.json, dens_td.*, dens_rel.*, spectral.*, spectral_pke.*}

Output (never inside the repository, never in ~/Calculations/Momdistr/results; the default --out holds the reference results, so give another directory
for a new series, best one without cloud synchronisation, whose client makes stray copies of files while they are written):
    <out>/timing.tsv     per nucleus one line per phase of lca_all (setup = nucleus + norm, radius, kinenergy, obmd, obwd: wall seconds) and one
                         `process` line (status, wall/user/sys seconds, peak RSS, start time); one line with all columns per two-body step
    <out>/run.log        human-readable log, flushed after every line (tail -f it)
    <out>/logs/<name>.log           stdout/stderr of lca_all; <name>.tbmd_td.log of the two-body distributions (<name>.tbmd_rel.log if only this step is left)
    <out>/logs/<name>.<step>.done   marker of a finished step: a rerun only computes the missing steps (--force to redo all; refused for the default --out, the reference results)
    <out>/mosh_cache     Moshinsky brackets (persist between runs, new nuclei fill it)
With --central vmc the logs, markers and tables are separate: timing_vmc.tsv, run_vmc.log, logs_vmc/ (the results are separate anyway). The same for the
Woods-Saxon mean field, --meanfield ws: suffix _ws, results in <central>_all_a45_b25_ws/.

Safety: the drivers run in their own process group; SIGINT/SIGTERM of this script stops the running driver and logs it as
`interrupted`. A watchdog kills the driver (`lowmem`) if the available memory falls below --min-free-mb (an out-of-memory kill
would take the desktop with it). `--dry-run` only prints the plan.

Needs the installed drivers (`make install`, bin/) or --bindir. Python 3 standard library only.
Usage: regenerate.py [--out DIR] [--threads 4] [--central hardcore|vmc] [--meanfield ho|ws] [--only He4,C12] [--wigner all|C12,Ca40] [--no-wigner] [--steps radius,obmd,tbmd_td,...] [--bindir DIR] [--force] [--dry-run]
"""
import argparse
import os
import resource
import signal
import subprocess
import sys
import threading
import time

ONE_BODY = ["radius", "kinenergy", "obmd", "obwd"]   # the steps of lca_all
TWO_BODY = ["tbmd_td", "tbmd_rel"]                   # tbmd_td relative=yes calculates both, for one of them the driver of this name
ANGLES = "tbmd_angles"                               # optional step: tbmd_td at fixed angles between k and P, on a coarser grid
ANGLE_OPTIONS = ["angles=0,30,60,90", "kmax=4.9", "kstep=0.1", "Pmax=4.9", "Pstep=0.1"]
SPECTRAL = "spectral"                                # optional step: the spectral function, oscillator functions only
OPTIONAL = [ANGLES, SPECTRAL]
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
REFERENCE = os.path.expanduser("~/Calculations/Momdistr/regen_tree_2026-12-23")   # the reference results
PROTECTED = [REFERENCE] + [os.path.expanduser("~/Calculations/Momdistr/" + d) for d in ("regen_tree_ws_2026-12-24", "regen_tree_extra_2026-12-24", "regen_tree_q18", "regen_tree", "results")] + [os.path.expanduser("~/Git/LCA_runs/" + d + "_2026-12-25") for d in ("scan_hbaromega", "angles", "selection_s00", "ws_spin_isospin")] + [os.path.expanduser("~/Git/LCA_runs/" + d + "_2026-12-26") for d in ("selection_l0", "selection_l0_ws", "ws_heavy", "spectral")]   # --force refuses these (Woods-Saxon and further quantities, older results)

# (name, A, Z): nuclei with results in ~/Calculations/Momdistr/results plus the list requested for the new run
NUCLEI = [
    ("He4", 4, 2), ("Be8", 8, 4), ("Be9", 9, 4), ("Be10", 10, 4), ("Be11", 11, 4), ("B10", 10, 5), ("B11", 11, 5),
    ("C12", 12, 6), ("O16", 16, 8), ("O18", 18, 8), ("Ne20", 20, 10), ("Al27", 27, 13), ("Ar40", 40, 18), ("Ca40", 40, 20),
    ("Ca48", 48, 20), ("Cr52", 52, 24), ("Fe54", 54, 26), ("Fe56", 56, 26), ("Ni56", 56, 28), ("Ni58", 58, 28),
    ("Cu63", 63, 29), ("Kr84", 84, 36), ("Kr86", 86, 36), ("Ag108", 108, 47), ("Sn118", 118, 50), ("Sn120", 120, 50),
    ("Xe124", 124, 54), ("Xe132", 132, 54), ("Nd142", 142, 60), ("W184", 184, 74), ("Pt196", 196, 78), ("Au197", 197, 79),
    ("Hg200", 200, 80), ("Hg202", 202, 80), ("Pb208", 208, 82),
]


def mem_available_mb():
    with open("/proc/meminfo") as f:
        for line in f:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1024.0
    return float("inf")


class Runner:
    def __init__(self, args):
        self.a = args
        self.out = os.path.abspath(args.out)
        self.bindir = os.path.abspath(args.bindir)
        self.suffix = ("" if args.central == "hardcore" else "_" + args.central) + ("" if args.meanfield == "ho" else "_" + args.meanfield)   # the names without suffix are those of the hard-core runs with oscillator functions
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
        e["LCA_MOSH_DIR"] = os.path.join(REPO, "data", "mosh")
        e["LCA_CACHE_DIR"] = os.path.join(self.out, "mosh_cache")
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
        wigner = not self.a.no_wigner and (self.a.wigner == "all" or name in self.a.wigner.split(","))
        return [st for st in ONE_BODY + TWO_BODY + OPTIONAL if st in self.a.steps.split(",") and (st != "obwd" or wigner)]

    def commands(self, name, A, Z, steps):
        """The processes for these steps: (steps, arguments, working directory)."""
        one = [st for st in steps if st in ONE_BODY]
        field = [] if self.a.meanfield == "ho" else ["meanfield=" + self.a.meanfield]
        jobs = [(one, ["lca_all", str(A), str(Z), name, self.a.central, self.out, "layout=tree", "steps=" + ",".join(one)] + field, self.out)] if one else []
        rundir = os.path.join(self.out, name, self.a.central + "_all_a45_b25" + ("_" + self.a.meanfield if field else ""))   # the two-body drivers write into the working directory
        both = [st for st in steps if st in TWO_BODY]
        if len(both) == 2:   # one calculation for both
            jobs.append((both, ["tbmd_td", str(A), str(Z), name, "central=" + self.a.central, "terms=yes", "relative=yes"] + field, rundir))
        for st in steps:
            if st in TWO_BODY and len(both) == 1:
                jobs.append(([st], [st, str(A), str(Z), name, "central=" + self.a.central, "terms=yes"] + field, rundir))
            elif st == ANGLES:
                jobs.append(([st], ["tbmd_td", str(A), str(Z), name, "central=" + self.a.central] + ANGLE_OPTIONS + field, rundir))
            elif st == SPECTRAL:
                jobs.append(([st], ["spectral", str(A), str(Z), name, self.a.central, self.out, "pke=yes"], self.out))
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
        maxrss = ru.ru_maxrss / 1024.0  # Linux: kB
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
        sel = None if not self.a.only else set(self.a.only.split(","))
        known = {n for n, _, _ in NUCLEI}
        if sel and not sel <= known:
            sys.exit("unknown nucleus: %s" % ", ".join(sorted(sel - known)))
        if self.a.wigner != "all" and not set(self.a.wigner.split(",")) <= known:
            sys.exit("unknown nucleus in --wigner: %s" % ", ".join(sorted(set(self.a.wigner.split(",")) - known)))
        if not set(self.a.steps.split(",")) <= set(ONE_BODY + TWO_BODY + OPTIONAL):
            sys.exit("unknown step in --steps; known: %s" % ", ".join(ONE_BODY + TWO_BODY + OPTIONAL))
        if self.a.meanfield != "ho" and SPECTRAL in self.a.steps.split(","):
            sys.exit("the step spectral is only there for --meanfield ho")
        nuclei = [(n, A, Z) for n, A, Z in sorted(NUCLEI, key=lambda t: (t[1], t[2])) if sel is None or n in sel]
        return nuclei

    def main(self):
        steps = self.plan()
        if self.a.dry_run:
            jobs = [(n, argv) for n, A, Z in steps for _, argv, _ in self.commands(n, A, Z, self.steps_for(n))]
            for n, argv in jobs:
                print("%-6s %s" % (n, " ".join(argv)))
            print("%d processes, output %s" % (len(jobs), self.out))
            return 0
        for d in (self.out, self.logdir, os.path.join(self.out, "mosh_cache"), os.path.join(self.out, "scratch_results")):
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
        self.log("=== regenerate: %d nuclei, steps %s, %d threads, %s central correlation, mean field %s, output %s" % (len(steps), self.a.steps, self.a.threads, self.a.central, self.a.meanfield, self.out))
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


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("--out", default=REFERENCE, help="output directory (created; default %(default)s)")
    ap.add_argument("--threads", type=int, default=4, help="OMP_NUM_THREADS of every driver (default 4)")
    ap.add_argument("--central", choices=("hardcore", "vmc"), default="hardcore", help="central correlation function (default %(default)s; vmc is the softer one)")
    ap.add_argument("--meanfield", choices=("ho", "ws"), default="ho", help="oscillator or Woods-Saxon functions (default %(default)s)")
    ap.add_argument("--no-wigner", action="store_true", help="skip the Wigner distributions")
    ap.add_argument("--wigner", default="all", help="nuclei with a Wigner distribution: all (default) or a comma-separated list")
    ap.add_argument("--steps", default=",".join(ONE_BODY + TWO_BODY), help="comma-separated steps (default %(default)s; also tbmd_angles, spectral)")
    ap.add_argument("--only", default="", help="comma-separated nuclei (names as in the list, e.g. He4,Ca40)")
    ap.add_argument("--bindir", default=os.path.join(REPO, "bin"), help="directory of the drivers (default %(default)s)")
    ap.add_argument("--min-free-mb", type=int, default=1500, help="kill a calculation if MemAvailable falls below this (default %(default)s)")
    ap.add_argument("--force", action="store_true", help="redo calculations that are marked done")
    ap.add_argument("--dry-run", action="store_true", help="print the plan and exit")
    args = ap.parse_args()
    if args.force and os.path.realpath(args.out) in [os.path.realpath(d) for d in PROTECTED]:
        sys.exit("%s holds reference or archived results: use --force only with another --out" % args.out)
    if not os.path.isfile(os.path.join(args.bindir, "lca_all")):
        sys.exit("no drivers in %s: run `make install` or give --bindir" % args.bindir)
    sys.exit(Runner(args).main())


if __name__ == "__main__":
    main()
