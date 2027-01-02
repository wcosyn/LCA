#!/usr/bin/env python3
"""The results of all series of runs in zip files, to look up values without a new calculation.

    archive.py list ARCHIVE [PATTERN ...]          overview, or the files that match
    archive.py get ARCHIVE OUTDIR PATTERN ...      extract the files that match (same folders)
    archive.py add ARCHIVE SERIES ...              add folders with results (creates the archive)
    archive.py check ARCHIVE                       read every file and compare the checksums

ARCHIVE is a folder with one zip file per series, <series>.zip; a series above --max-mb (250) is divided into
<series>.1.zip, <series>.2.zip, ... list, get and check also take a single zip file.

Inside, every result has the path that the drivers give it: <nucleus>/<settings>/<file>, for example
C12/hardcore_all_a45_b25/obmd.all_p.dat. Next to the nuclei: _index/ (files, code version),
_logs/, _scripts/ and README.txt. All zip files can be unpacked into the same folder: no path occurs twice. A pattern is
compared with the whole path, * also matches "/"; "C12/*obmd*" are all momentum distributions of 12C.

add leaves out what is there already. Files with the same path must contain the same numbers (to 1e-9 of
the largest value of a column), otherwise nothing is added. It only makes new zip files and never changes one that
exists, so that a program that synchronises the folder has little to copy. They are written in the parent folder of
the first series (or --work DIR) and moved into the archive when they are complete. SHA256SUMS has their checksums.
"""
import argparse
import collections
import csv
import fnmatch
import hashlib
import io
import os
import re
import shutil
import sys
import zipfile

NUCLEUS = re.compile(r"[A-Z][a-z]?\d+$")
SKIP = re.compile(r"mosh_cache|scratch|__pycache__")   # caches of a run
STRAY = re.compile(r" \(\d+\)|\.part$|\.tmp")          # copies made by a synchronisation program, unfinished files

SUMS = "SHA256SUMS"
MAX_MB = 250

README = """Results of the LCA code (https://github.com/wcosyn/LCA)

One of several zip files, one or more per series of runs, with the same folders and no file twice.

<nucleus>/<settings>/<file>, for example C12/hardcore_all_a45_b25/obmd.all_p.dat

settings: central correlation function (hardcore, vmc), correlations (all), a and b of hbar omega,
          _ws = Woods-Saxon mean field, _wsfit = Woods-Saxon potential fitted with correlations, _cm = without the motion of the centre of mass
files:    obmd      momentum distribution n(p)            obdens    density rho(r), charge density
          obmd_shells   n(p) by shell and pair of shells  obwd      Wigner distribution w(p, r)
          radius    norms and radii                       kinenergy kinetic energy
          dens_rel  pairs, n2(k)                          dens_td   pairs, n2(k, P), with angles: n2(k, P, theta)
          spectral  spectral function P(p, E)             spectral_pke  the same as a table for event generators
names:    nA lA nB lB S T   selected pairs before the correlation operator (A: bra, B: ket)
          mS mT             spin and isospin of the measured pair (options measured_S= measured_T=)
          pp nn np_p np_n all_p all_n all   isospin channel (two-body files: 11 = pp, -1-1 = nn, -11 = np)
Every file starts with the command, the parameters and the version of the code. The README of the code
describes the columns; python/lca/io.py reads the files.

_index/<name of the zip file>.csv  its files and the version of the code
_logs/<series>/      logs and times of the runs
_scripts/            scripts that started them

tools/regenerate/archive.py in the repository lists, extracts and adds files.
"""


class ArchiveError(Exception):
    pass


def files_of(series):
    """(path in the archive, file) of all results and logs of a series."""
    name = os.path.basename(os.path.abspath(series))
    out = []
    for folder, dirs, files in os.walk(series):
        dirs[:] = sorted(d for d in dirs if not SKIP.search(d))
        rel = os.path.relpath(folder, series)
        top = rel.split(os.sep)[0]
        for f in sorted(files):
            if STRAY.search(f):
                continue
            path = f if rel == "." else rel.replace(os.sep, "/") + "/" + f
            if not NUCLEUS.match(top):
                path = f"_scripts/{path}" if name == "run_scripts" else f"_logs/{name}/{path}"
            out.append((path, os.path.join(folder, f)))
    return name, out


def rows(text):
    return [line.split() for line in text.decode().splitlines() if line.strip() and not line.startswith("#")]


def same_numbers(a, b, tolerance=1e-9):
    """Equal data rows: text equal, numbers to `tolerance` of the largest value of the column."""
    if a == b:
        return True
    a, b = rows(a), rows(b)
    if a == b:
        return True
    if len(a) != len(b) or any(len(x) != len(y) for x, y in zip(a, b)):
        return False
    largest = collections.defaultdict(float)
    different = []
    for x, y in zip(a, b):
        for j, (u, v) in enumerate(zip(x, y)):
            try:
                fu, fv = float(u), float(v)
            except ValueError:
                if u != v:
                    return False
                continue
            largest[j] = max(largest[j], abs(fu))
            if fu != fv:
                different.append((j, abs(fu - fv)))
    return all(d <= max(tolerance * largest[j], 1e-15) for j, d in different)   # 1e-15: columns that vanish


def version(data):
    """Code version in the header of a result."""
    m = re.search(rb'(?:provenance: code|"describe")\W+([\w.\-]+)', data[:4000])
    return m.group(1).decode() if m else ""


def zips(archive):
    """The zip files of an archive: those in the folder, or the file itself."""
    if os.path.isdir(archive):
        return [os.path.join(archive, f) for f in sorted(os.listdir(archive)) if f.endswith(".zip") and not STRAY.search(f)]
    if not os.path.exists(archive):
        raise ArchiveError(f"no archive {archive}")
    return [archive]


def contents(archive):
    """{path: zip file} of all files except the README.txt, which every zip file has."""
    where = {}
    for file in zips(archive):
        with zipfile.ZipFile(file) as z:
            for name in z.namelist():
                if name == "README.txt":
                    continue
                if name in where:
                    raise ArchiveError(f"{name} occurs twice: {where[name]}, {file}")
                where[name] = file
    return where


def sha256(file):
    digest = hashlib.sha256()
    with open(file, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_sums(archive):
    """{name of the zip file: checksum}, the format of `sha256sum`."""
    file = os.path.join(archive, SUMS)
    if not os.path.exists(file):
        return {}
    with open(file) as f:
        return {name.strip().lstrip("*"): digest for digest, name in (line.split(None, 1) for line in f if line.strip())}


def write_sums(archive, sums):
    with open(os.path.join(archive, SUMS), "w") as f:
        f.writelines(f"{sums[name]}  {name}\n" for name in sorted(sums))


class Writer:
    """Writes the files of one series into numbered parts of at most `limit` bytes (a file is not divided)."""

    def __init__(self, work, limit, label):
        self.work, self.limit, self.label, self.parts, self.z = work, limit, label, [], None

    def write(self, file, path):
        if self.z and self.z.fp.tell() + os.path.getsize(file) // 3 > self.limit:   # results are compressed to about a third
            self.close()
        if not self.z:
            part = os.path.join(self.work, f"lca_archive_{os.getpid()}_{self.label}_{len(self.parts)}.part")
            self.parts.append((part, []))
            self.z = zipfile.ZipFile(part, "w", zipfile.ZIP_DEFLATED, compresslevel=6)
            self.z.writestr("README.txt", README)
        self.z.write(file, path)
        with open(file, "rb") as f:
            self.parts[-1][1].append((path, os.path.getsize(file), version(f.read(4000))))

    def close(self):
        if self.z:
            self.z.close()
            self.z = None


def write_index(part, name, table):
    text = io.StringIO()
    csv.writer(text).writerows([("file", "bytes", "code")] + table)
    with zipfile.ZipFile(part, "a", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        z.writestr(f"_index/{name}.csv", text.getvalue())


def new_names(name, number, taken):
    """Names for `number` zip files of a series: `name`, or numbered if there are several or the name exists."""
    if number == 1 and name not in taken and f"{name}.1" not in taken:
        return [name]
    first = 1 + max([0] + [int(m.group(1) or 1) for m in (re.fullmatch(re.escape(name) + r"(?:\.(\d+))?", t) for t in taken) if m])
    return [f"{name}.{first + i}" for i in range(number)]


def add(archive, series, work=None, max_mb=MAX_MB):
    if os.path.isfile(archive):
        raise ArchiveError(f"{archive} is a file: results are added to a folder with one zip file per series")
    for s in series:
        if not os.path.isdir(s):
            raise ArchiveError(f"no folder {s}")
    work = work or os.path.dirname(os.path.abspath(series[0]))
    need = sum(os.path.getsize(f) for s in series for _, f in files_of(s)[1]) // 2
    if shutil.disk_usage(work).free < 1.1 * need:
        raise ArchiveError(f"not enough space in {work}: {need / 1e9:.1f} GB needed")
    where = contents(archive) if os.path.isdir(archive) else {}
    taken = {os.path.basename(f)[:-4] for f in zips(archive)} if os.path.isdir(archive) else set()
    done, written, writer = [], {}, None   # (part, name) of the finished parts, {path: file} of this call
    try:
        for s in series:
            name, files = files_of(s)
            repeated, writer = 0, Writer(work, max_mb * 1e6, len(taken))
            for path, file in files:
                if path in where or path in written:
                    if not path.startswith("_") and not path.endswith(".json"):
                        with open(file, "rb") as f:
                            data = f.read()
                        if path in written:
                            with open(written[path], "rb") as f:
                                old = f.read()
                        else:
                            with zipfile.ZipFile(where[path]) as z:
                                old = z.read(path)
                        if not same_numbers(old, data):
                            raise ArchiveError(f"{path} of {name} differs from the one in the archive")
                    repeated += 1
                    continue
                writer.write(file, path)
                written[path] = file
            writer.close()
            for (part, table), new in zip(writer.parts, new_names(name, len(writer.parts), taken)):
                write_index(part, new, table)
                test(part)
                taken.add(new)
                done.append((part, new))
            print(f"{name}: {sum(len(t) for _, t in writer.parts)} files added, {repeated} already there", flush=True)
        os.makedirs(archive, exist_ok=True)
        sums = read_sums(archive)
        for part, new in done:
            sums[f"{new}.zip"] = sha256(part)
            shutil.move(part, os.path.join(archive, f"{new}.zip"))
            write_sums(archive, sums)
    finally:
        if writer:
            writer.close()
            for part, _ in writer.parts + [(p, None) for p, _ in done]:
                if os.path.exists(part):
                    os.remove(part)


def test(file):
    """Number of files in a zip file, after reading all of them."""
    with zipfile.ZipFile(file) as z:
        bad = z.testzip()
        if bad:
            raise ArchiveError(f"{bad} in {file} is damaged")
        names = z.namelist()
    if len(names) != len(set(names)):
        raise ArchiveError(f"a path occurs twice in {file}")
    return len(names)


def check(archive):
    files = zips(archive)
    if os.path.isdir(archive):
        sums, there = read_sums(archive), {os.path.basename(f): f for f in files}
        if set(sums) != set(there):
            raise ArchiveError(f"{SUMS} and the zip files differ: {', '.join(sorted(set(sums) ^ set(there)))}")
        for name, file in there.items():
            if sha256(file) != sums[name]:
                raise ArchiveError(f"{name} is not the file of {SUMS}")
    contents(archive)
    print(f"{sum(test(f) for f in files)} files in {len(files)} zip files, all checksums correct")


def matching(archive, patterns):
    return {n: f for n, f in contents(archive).items() if any(fnmatch.fnmatchcase(n, p) for p in patterns)}


def show(archive, patterns):
    if patterns:
        print("\n".join(sorted(matching(archive, patterns))))
        return
    nuclei, size = collections.defaultdict(set), collections.Counter()
    for file in zips(archive):
        print(f"{os.path.getsize(file) / 1e6:6.0f} MB  {os.path.basename(file)}")
        with zipfile.ZipFile(file) as z:
            for i in z.infolist():
                part = i.filename.split("/")
                if len(part) == 3 and NUCLEUS.match(part[0]):
                    quantity = re.match(r"dens_(rel|td)|obmd_shells|spectral_pke|[a-z]+", part[2]).group(0)
                    nuclei[part[1], quantity].add(part[0])
                    size[quantity] += i.compress_size
    quantities = sorted(size)
    width = max([len(s) for s, _ in nuclei] + [8]) + 2
    print("\nnumber of nuclei".ljust(width + 1) + "".join(f"{q:>{len(q) + 2}}" for q in quantities))
    for s in sorted({s for s, _ in nuclei}):
        print(s.ljust(width) + "".join(f"{len(nuclei.get((s, q), ())) or '-':>{len(q) + 2}}" for q in quantities))
    print("MB".ljust(width) + "".join(f"{size[q] / 1e6:>{len(q) + 2}.0f}" for q in quantities))


def get(archive, out, patterns):
    names = matching(archive, patterns)
    if not names:
        raise ArchiveError("no file matches")
    for file in sorted(set(names.values())):
        with zipfile.ZipFile(file) as z:
            z.extractall(out, [n for n in names if names[n] == file])
    print(f"{len(names)} files in {out}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    for name in ("list", "get", "add", "check"):
        q = sub.add_parser(name)
        q.add_argument("archive")
        if name == "get":
            q.add_argument("outdir")
        if name in ("list", "get"):
            q.add_argument("pattern", nargs="*" if name == "list" else "+")
        if name == "add":
            q.add_argument("series", nargs="+")
            q.add_argument("--work", help="folder where the zip files are written first")
            q.add_argument("--max-mb", type=float, default=MAX_MB, help="largest size of a zip file (default %(default)s)")
    a = p.parse_args(argv)
    try:
        if a.command == "list":
            show(a.archive, a.pattern)
        elif a.command == "get":
            get(a.archive, a.outdir, a.pattern)
        elif a.command == "add":
            add(a.archive, a.series, a.work, a.max_mb)
        else:
            check(a.archive)
    except (ArchiveError, OSError, zipfile.BadZipFile) as e:
        print(f"[Error] {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
