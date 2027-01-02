# LCA: Low-order Correlation Operator Approximation

C++17 code that computes nuclear short-range-correlation observables of closed- and open-shell nuclei in the
**Low-order Correlation Operator Approximation**: a harmonic-oscillator (HO) mean field dressed with central, tensor and
spin-isospin correlation operators, expanded to low order. Per isospin channel (pp, nn, np; protons, neutrons, all) it gives

- one-body **momentum distributions** n(k) (`obmd`), **densities** rho(r) (`obdens`) and **Wigner distributions** W(k, r) (`obwd`),
- the **spectral function** P(p, E) of protons and neutrons (`spectral`),
- **norms** (`normob_iso`), **rms radii** (`rms_iso`, `rms_calc`), pair counting (`pairs`), kinetic energy,
- two-body **momentum distributions** of the relative and pair momentum, n2(k), n2(k, P) and with the angle between them (`tbmd_rel`, `tbmd_td`), per type of the measured pair and with the three-body part split by triplet (ppp, ppn, ...).

The code was written by Maarten Vanhalst (PhD thesis, Ghent University) and extended by Camille Colle, Wim Cosyn and others, see `AUTHORS.md`; to cite it use `CITATION.cff` (DOI for all versions: [10.5281/zenodo.25755123](https://doi.org/10.5281/zenodo.25755123), v2.0: [10.5281/zenodo.25755124](https://doi.org/10.5281/zenodo.25755124)). License: GNU General Public License, version 3 or later (section 9). The `_iso_`
classes are the current version: all isospin combinations come out of a single pass. Background and derivations:
`manual/lca_manual.pdf` (theory, checks, and where everything is in the code). The earlier manuals `manual/manual.pdf` and `manual/manual_reorg.pdf` are kept as archives. Plans: `ROADMAP.md`.

## 1. Build

**Only using the code** (Linux): one command compiles it and installs the Python package, the drivers and the data; the repository is not needed for it. It takes a few minutes and needs a C++ compiler, GSL and Python 3.8 or later with its headers (Debian/Ubuntu: `sudo apt install g++ libgsl-dev git python3-dev python3-venv`):

```
python3 -m venv lca-env
lca-env/bin/pip install git+https://github.com/wcosyn/LCA          # a certain version: .../LCA@<tag or commit>, not older than December 2026
lca-env/bin/lca obmd 4 2 He4 all iso hardcore .                    # any driver of section 2; `lca` alone: their names
lca-env/bin/python -c 'import lca; print(lca.Nucleus(12, 6, "C12").radius())'    # section 4
```

From a copy of the repository: `pip install .`. The code is compiled for x86 processors with AVX2 (since about 2013), so that it also runs on the other computers of a cluster. For this computer only: `pip install . -C cmake.define.NMD_NATIVE=ON` (two-body distributions 1.4 times faster); for older processors: `pip install . -C cmake.define.NMD_ARCH=` (Wigner distributions 4 to 5 times slower, two-body distributions 2 times slower than with `NMD_NATIVE=ON`). Images for Docker and Apptainer are in section 5.

**Working on the code**, or the tests, notebooks and batch scripts: build it in the repository. Requirements: a C++17 compiler (GCC >= 9) with OpenMP, CMake >= 3.6, GSL (`libgsl-dev`; one in another directory is found through `gsl-config` in the `PATH`, `GSL_HOME` or `-DGSL_ROOT_DIR=<prefix>`). Optional: Doxygen.

```
mkdir -p build results && cd build
cmake ..            # -DCMAKE_BUILD_TYPE=Release|Debug|Profile  -DNMD_NATIVE=OFF (portable binaries)  -DSTATIC_BUILD=yes  -DNMD_SANITIZE=address,undefined (sanitizer build, see CLAUDE.md)  -DNMD_PYTHON=ON (Python module, section 4)
make -j
make install        # copies the executables to bin/ and libnmd.so to lib/ (the executables find it via rpath)
ctest               # test suite, see section 5 (needs `make install` first)
```

`make doc` builds the Doxygen documentation. New source files must be added to `src/CMakeLists.txt` by hand.
By default the code is compiled with `-march=native`; use `-DNMD_NATIVE=OFF` for binaries that must run on other machines, best with `-DNMD_ARCH=x86-64-v3` (AVX2) because code for any x86 processor is up to 5 times slower.

## 2. Running

The drivers (`main/`) are small single-purpose programs. By default they expect `../data/mosh` (and `../results` for
`pairs` / `normob_iso`) to resolve, i.e. run from `bin/` or `build/`; new Moshinsky brackets are cached in
`$XDG_CACHE_HOME/lca/mosh` (else `~/.cache/lca/mosh`); the shipped ones are only read. The locations can be set with environment variables, so a driver can be run from anywhere without touching the tracked data:

| variable | meaning | default |
|---|---|---|
| `LCA_MOSH_DIR` | shipped Moshinsky brackets (`recmosh*.dat`), read only if a separate cache is set | `../data/mosh` |
| `LCA_CACHE_DIR` | brackets are read here first and new ones written here (created if missing; missing or invalid files fall back to `LCA_MOSH_DIR`) | `$XDG_CACHE_HOME/lca/mosh`, else `~/.cache/lca/mosh` |
| `LCA_RESULTS_DIR` | output directory of `pairs` and `normob_iso` (must exist) | `../results` |

Example: `LCA_MOSH_DIR=$HOME/LCA/data/mosh LCA_CACHE_DIR=/scratch/mosh obmd 4 2 He4 all iso hardcore out`. The resolved
locations are recorded in the provenance header. Every driver checks its arguments and prints a usage line on error (exit status 2).

**Console output:** the library is quiet by default except for short result summaries. `-v` / `--verbose` (anywhere on the command line) also prints the internal progress messages, `-q` / `--quiet` suppresses all library messages; `LCA_VERBOSE=0|1|2` sets the default (a flag wins). Errors and warnings (stderr) and the drivers' own result tables are not affected. In library code use `lca::logger::info()` (summaries) and `lca::logger::debug()` (progress / internal state) from `include/log.h` instead of `std::cout`.

The optional `key=value` parameters can also be written `--key=value` (`--a=40 --layout=legacy`). In `obmd`, `obwd`, `kinenergy`, `radius` and `lca_all` the central correlation may be given as `central=hardcore|vmc` (or `--central=vmc`) anywhere on the line instead of the positional argument, which must then be left out: `kinenergy 4 2 He4 out central=vmc`.

| driver | usage | output |
|---|---|---|
| `obmd` | `obmd A Z name all iso hardcore\|vmc outputdir [a=45] [b=25] [meanfield=ho\|ws\|wsfit] [quanta=] [qmax=18] [correlations=all\|none\|central,tensor,spinisospin] [layout=tree\|legacy] [kmax=4.9] [kstep=0.1] [nA=] [lA=] [nB=] [lB=] [S=0\|1] [T=0\|1] [shells=no\|yes\|pairs] [cm=no\|yes]` | 7 files `<outputdir>/<name>/<tag>/obmd.<channel>.dat`, one per isospin channel (the arguments `all iso` are fixed; the former pair-based modes are only in the git tag `legacy-final`) |
| `obdens` | `obdens A Z name hardcore\|vmc outputdir [a=45] [b=25] [meanfield=ho\|ws\|wsfit] [quanta=] [correlations=...] [rmax=15] [rstep=0.1] [nA=] [lA=] [nB=] [lB=] [S=0\|1] [T=0\|1] [cm=no\|yes] [charge=no\|yes]` | density rho(r): 7 files `<outputdir>/<name>/<tag>/obdens.<channel>.dat`, columns as `obmd` with r [fm] instead of k. The integral of r^2 rho(r) dr is the number of nucleons (divide by 4 pi for nucleons per fm^3); r is the distance from the centre of the oscillator potential, as for the radii (with `cm=yes`: from the centre of mass of the nucleus). `charge=yes`: also `obdens.charge.dat`, the charge density, with the rms charge radius in the header |
| `obwd` | `obwd A Z name hardcore\|vmc [a=45] [b=25] [meanfield=ho\|ws\|wsfit] [quanta=] [qmax=18] [correlations=...] [layout=tree\|legacy] [kmax=4.9] [kstep=0.1] [rmax=] [rstep=] [cm=no\|yes] [nA=] [lA=] [nB=] [lB=] [S=0\|1] [T=0\|1]` | 7 files `./<name>/<tag>/obwd.<channel>.dat` |
| `normob_iso` | `normob_iso <number of nuclei 1-19> hardcore\|vmc` | `../results/norms.dat` (hardcore) or `norms_VMC.dat` |
| `kinenergy` | `kinenergy A Z name hardcore\|vmc outputdir [a=45] [b=25] [meanfield=ho\|ws\|wsfit] [quanta=] [correlations=...] [layout=tree\|legacy] [cm=no\|yes]` | kinetic energy per nucleon (MeV), IPM and LCA, per isospin channel: `<outputdir>/<name>/<tag>/kinenergy.dat` (legacy: `<outputdir>/kinenergy_iso.<name>.<tag>.dat`) with the `# provenance:` header, plus `kinenergy.provenance.json`; rows pp, nn, np_p, np_n (contributions to the per-nucleon total), all_p / all_n / all (per proton / neutron / nucleon); columns T_IPM, T_LCA, T_mf, T_corr. Every channel is divided by its own norm (LCA3, as for the radii); the integral over the momentum is analytic (no k grid, `qmax` unused) |
| `radius` | `radius A Z name hardcore\|vmc outputdir [a=45] [b=25] [meanfield=ho\|ws\|wsfit] [quanta=] [correlations=...] [layout=tree\|legacy] [cm=no\|yes]` | norms and rms radii of one nucleus (any A, Z; `rms_calc` and `normob_iso` have fixed nucleus lists): `<outputdir>/<name>/<tag>/radius.dat` (legacy: `<outputdir>/radius.<name>.<tag>.dat`) with the `# provenance:` header; rows `norm_all/p/n` (mean field, correlated, total), `norm_pp/nn/np_p/np_n` (pair channels, weights included) and `rms_all/p/n` (r_IPM, r_LCA3 in fm; LCA3 = every channel divided by its own norm, the definition) |
| `lca_all` | `lca_all A Z name hardcore\|vmc outputdir [a=45] [b=25] [meanfield=ho\|ws\|wsfit] [quanta=] [qmax=18] [correlations=...] [layout=...] [kmax=4.9] [kstep=0.1] [rmax=] [rstep=] [cm=no\|yes] [steps=radius,kinenergy,obmd,obdens,charge,obwd]` | several quantities of one nucleus in one run: the nucleus (pairs, Moshinsky brackets) is built and the norm computed once, then every step writes the files of the driver of the same name (default steps radius, kinenergy, obmd; same numbers as the single drivers). Prints `[timing] <phase> <seconds>` after the setup and after each step, plus the total |
| `spectral` | `spectral A Z name hardcore\|vmc outputdir [a=45] [b=25] [correlations=...] [kmax=4.9] [kstep=0.1] [Emax=600] [Estep=1] [energies=file] [pke=no\|yes] [meanfield=ho\|ws\|wsfit] [cm=no\|yes]` | spectral function P(p, E) [fm^3/MeV] of protons and neutrons, A >= 3: `<outputdir>/<name>/<tag>/spectral.p.dat` and `spectral.n.dat`, see "Spectral function" below |
| `tbmd_rel` | `tbmd_rel A Z name [pairs=each\|pp\|nn\|np] [central=hardcore\|vmc] [a=45] [b=25] [meanfield=ho\|ws\|wsfit] [quanta=] [correlations=...] [normalised=no\|yes] [kmax=4.9] [kstep=0.1] [parts=all\|2b\|3b] [triplets=yes\|no] [terms=yes\|no] [nA=] [lA=] [nB=] [lB=] [S=0\|1] [T=0\|1] [measured_S=0\|1\|each] [measured_T=0\|1\|each]` | relative two-nucleon momentum distribution n2(k) per type of the measured pair, `dens_rel.*` in the cwd: columns `k mf corr 3b total`, then `3b[...]` (`triplets`) and the correlated part per correlation function, `central tensor spiniso ce/te ce/si te/si` (`terms`). It is `tbmd_td` integrated over P and the angle |
| `tbmd_rel_triplets` | `tbmd_rel_triplets A Z name [pairs=all\|pp\|nn\|np] [nA=] ... [T=0\|1] [qmax=10] [normalised=no\|yes] ...` | the former `tbmd_rel` with three-nucleon states, slow (12C 9 s, 16O 29 s), kept as reference. Differences: `S`, `T` select the *measured* pair, also in the three-body part; there `pairs=` selects the triplets (`pp`: ppp, `np`: ppn and pnn); one file `dens_rel.00.*` for all pairs with one norm |
| `tbmd_td` | `tbmd_td A Z name [pairs=each\|pp\|nn\|np] [central=hardcore\|vmc] [a=45] [b=25] [meanfield=ho\|ws\|wsfit] [quanta=] [correlations=...] [normalised=no\|yes] [kmax=4.95] [kstep=0.05] [Pmax=4.95] [Pstep=0.05] [Kmax=0] [odd=no\|yes] [angles=0,30,90] [separation=] [parts=all\|2b\|3b] [triplets=yes\|no] [terms=yes\|no] [nA=] [lA=] [nB=] [lB=] [S=0\|1] [T=0\|1] [measured_S=0\|1\|each] [measured_T=0\|1\|each] [cm=no\|yes] [relative=no\|yes]` | the same as a function of the relative momentum k and the pair momentum P, and of the angle between them, `dens_td.*` in the cwd; columns `P k mf corr 3b total` and the others as in `tbmd_rel`. `relative=yes` also writes the `dens_rel.*` files of `tbmd_rel` from the same calculation, with hardly any extra time (`kmax=`, `kstep=` then hold for both) |
| `normtb` | `normtb [A Z [central=hardcore\|vmc] [a=45] [b=25] [correlations=...]]` | norms of the two-body operator (mean field, two-body, three-body) and the one-body norm, on stdout; default 12C |
| `rms_iso` | `rms_iso <number of nuclei 1-11> [cm=no\|yes]` | check against stored radii (with the motion of the centre of mass), printed; `cm=yes`: also the radii without it |
| `pairs` | `pairs A Z` | pair counting per shell, printed; tables `Pairs.*` and `PairsPerShell.*` in the results directory (`LCA_RESULTS_DIR`) |

(`hardcore`/`vmc` may also be written `hard`/`soft` or `1`/`0`. The legacy positional `a b` pair still works.
`b` may be negative; hbar omega = a A^(-1/3) - b A^(-2/3) must be positive for the nucleus, otherwise the program stops with an error.
`fitcode [set=all|MFfit|MFfitcorr|hardfit|hardfitcorr|softfit|softfitcorr] [nuclei=eleven] [cm=no|yes] [nz=no|yes|both] [weights=measured|equal] [Amin=3] [Amax=] [radii=file] [list=no|yes]` fits the oscillator parameters a, b to charge radii (results in section 8).
`nuclei=eleven` (default, a few seconds for all sets) has the 11 nuclei and the weights of the published fits; one or more of `all`, `light` (A <= 40), `heavy` (A > 40), `elements` (most abundant isotope of every element), e.g. `nuclei=all,light`, take the
measured radii from `data/radii/charge_radii.txt` (Angeli and Marinova 2013, 908 nuclei, 846 of them with 3 or more nucleons and at most 126 neutrons) with equal weights; all sets of all nuclei take 6 minutes. `radii=` reads another table (`Z A radius error`, or the file `charge_radii.csv` of the IAEA).
`cm=yes` gives parameters for calculations with `cm=yes`. `nz=yes` adds a term c (N-Z)/A to hbar omega; the other programs do not have this term: use a and b that give the same hbar omega for the nucleus.

Also: `rms_calc N` (rms table `rms4.txt` + provenance in the cwd, N = 1-11 nuclei, under a second for the light ones); the table has the mean-field and the **LCA3** radii (the definition: each isospin channel normalised with its own norm; columns all/p/n and the n-p difference s). `variants=all` also writes the LCA1 (proton and neutron normalised separately) and LCA2 (one global norm) columns, 16 columns in total; they differ by up to 4e-3 fm for the all-nucleon radius, and the p/n LCA2 columns are off by up to 0.06 fm for 48Ca (see the manual). `cm=yes` removes the motion of the centre of mass and writes `rms4_cm.txt`; the fitted `a`, `b` in the table are those of fits with this motion included.)

Status of the two-body distributions (`tbmd_rel`, `tbmd_td`): the integrals agree with the norms (up to the end of the grid). The shape agrees with independent calculations: mean field and two-body part for the closed LS shells 4He, 16O (`test_tbmd_shape`), the three-body part at given k, P and angle for pp and np pairs of 4He and 12C (`test_tbmd_threebody`) and all parts for closed shells up to 48Ca, also with N != Z (`test_tbmd_closed_shells`); `tbmd_rel` agrees with `tbmd_rel_triplets` to the printed digits, also with selections and per correlation function (7Li, `test_state_selection`). With 4 threads both distributions together (`tbmd_td relative=yes`) take about 1 s for 48Ca and 12 s for 208Pb (1 GB); `parts=2b` takes 1 s for 208Pb.

Options of the two-body drivers: settings that are not the default are appended to the file name (`dens_rel.11.111.He4.vmc_a40_b10`; the correlation switches are the digits `111`: central, tensor, spin-isospin).
`parts=2b` leaves out the three-body part (the measured pair shares one nucleon with the correlated pair), which takes most of the time; `parts=3b` gives this part only. The last six columns `central tensor spiniso ce/te ce/si te/si` are the correlated part per correlation function and the interference of two of them; they contain the parts that are in the file and add up to `corr + 3b`. Both drivers write them (`terms=no` leaves them out; before #161 `tbmd_td` had them only with `terms=yes`, and its file names then ended with `_terms`), `tbmd_td` for n2(k, P), not for the multipoles and angles.
By default the distributions are not divided by the norm. With `normalised=yes` mean field + two-body + three-body part integrate to the number of pairs; the norm always includes all parts, also with `parts=2b`.
`tbmd_td` and `tbmd_rel` write one file per type of the **measured** pair: `dens_td.11.*` (pp), `dens_td.-1-1.*` (nn) and `dens_td.-11.*` (np). The default `pairs=each` writes the three from one calculation (as fast as one of them). There is no file for all pairs: the types have different norms, so normalise first and then add (`lca.add_pairs`, below).
pp, nn and np pairs are each divided by their own norm (printed; 7Li: 1.717, 1.622, 1.641).
Limits: `kmax` <= 10 for `tbmd_rel`, 20 for `kmax` and `Pmax` of `tbmd_td`, which has at most 250000 points (P, k).

**Angle between k and P** (`tbmd_td`, theta between k = (k1 - k2)/2 and P = k1 + k2): `Kmax=2, 4, ...` adds the columns `mf2 corr2 mf4 corr4 ...`, the multipoles n2^(K)(k, P) of the mean field and of the two-body part, with
n2(k, P, theta) = 1/2 sum_K n2^(K)(k, P) P_K(cos theta) pairs per k^2 dk P^2 dP dcos(theta); K = 0 is n2(k, P), the columns `mf`, `corr` and `total` that are always there. Odd K vanish (except for np pairs with `odd=yes`, below), and so do all K above a largest one (0 for 4He, 2 for 12C and 16O, 6 for 48Ca, 12 for 208Pb):
for the mean field and the two-body part. For the three-body part (`3b2`, `3b4`, ...) the multipoles do not end: at large k it is a narrow peak at theta = 0 and 180 degrees (one fast nucleon and one slow one). Use `angles=0,30,90` for it: it adds `mf@30 corr@30 3b@30 total@30`, n2(k, P, theta) at every angle (degrees), exact for all parts.
`odd=yes` (with `Kmax=` or `angles=`) takes k = (k_n - k_p)/2, neutron minus proton, for the np pairs, instead of the average over both orders: the np file then also has the odd multipoles (`mf1 corr1 3b1`, `mf3` ...), and theta and 180 - theta differ (`angles=0,180`). Because k_n^2 - k_p^2 = 2 k P cos(theta), the neutron is the faster nucleon for theta < 90 degrees. The files of pp and nn do not change (their odd K vanish), nor does n2(k, P); for N = Z the odd K are zero. In neutron-rich nuclei the neutron is on average the faster one below k = 1.1 fm^-1 and the proton above it (manual, section "IPM and two-body part").

**Pairs at small separation.** `separation=2.5` (fm) adds the columns `mf_close` and `corr_close`: the part of `mf` and `corr` that comes from pairs with |r1 - r2| < 2.5 fm, as in the variational Monte Carlo tables of the Argonne group. It is the Wigner distribution of the relative motion, integrated over these separations,
so it can be negative or larger than the total, and it oscillates in k with the period pi/2.5 fm. The other pairs are `mf - mf_close`. The three-body part is not divided, and it is hardly there above 2 fm^-1 for small P. Any mean field, selection, `measured_S= measured_T=` and `cm=yes`; the extra time is 0.3 s for 208Pb (oscillator functions). In Python `n.tbmd_td(separation=2.5)`. Manual, section "Pairs at small separation"; comparison with VMC in `notebooks/two_body.ipynb`.

The one-body distribution of `obmd` follows from n2(k, P, theta), not from n2(k, P): manual, section "Connection to the one-body distribution" (`test_pair_marginal`).

**ppp, ppn, pnn, nnn** (`tbmd_td`, `tbmd_rel`; `triplets=no` leaves it out): splits the three-body part by correlated pair + spectator, the measured pair is the spectator (after the `+`) and one nucleon of the correlated pair, so `3b[np+p]` is the p of the np pair with the spectator p for `pairs=pp`, and the n with the spectator p for `pairs=np`. The file header says it for every column. The extra columns come after all others and add up to `3b`, also for the multipoles and angles (`3b2[pp+p]`, `3b@30[pp+p]`):

| `pairs=` | columns (triplet) |
|---|---|
| `pp` | `3b[pp+p]` (ppp), `3b[np+p]` (ppn) |
| `nn` | `3b[nn+n]` (nnn), `3b[np+n]` (pnn) |
| `np` | `3b[pp+n]`, `3b[np+p]` (ppn), `3b[nn+p]`, `3b[np+n]` (pnn) |

**Selection of pair states in `obmd` and `obwd`:** the same options `nA= lA= nB= lB= S= T=`. The seven files then end with the selection (`obmd.pp_lA0_lB0_S1.dat`), a header line
repeats it, and the norms are those of all states, so parts add up: S = 0 and S = 1 in every channel, T = 0 and T = 1 only in np_p + np_n (each of the two has an interference of T = 0 and 1 with opposite sign). With
`layout=legacy` only n and l. Python: `selection={"lA": 0, "lB": 0, "S": 1}` in `Nucleus.obmd` / `obwd`, `Runner.obmd` / `obwd` and `load_channels`.

**`obmd` by pair of shells:** `shells=yes` splits the momentum distribution by the shells of the two nucleons before the correlation operator acts (all pairs in one calculation; extra time with 3 threads: 0.3 s for 48Ca,
2 s for 108Ag, 15 s for 208Pb). A heavy nucleus has hundreds of pairs of shells (12C 10, 48Ca 91, 208Pb 741) and none of them dominates: half of the strength at k > 2 fm^-1 comes from 3, 18 and 127 pairs. So there are three levels:
- `obmd_shells.dat`: a table with one row per pair of shells: `type` (pp, nn, np), the shells (`n0f7/2`: neutrons, n counts from 0), number of pairs, mean-field and correlated part of the norm (all rows together: A), the integral `high` of k^2 n(k)
  over k > 2 fm^-1 with its share and the running sum in %, and the terms of `high` per correlation function. The largest `high` comes first.
- `obmd_shells.all_p.dat`, `obmd_shells.all_n.dat`: n(k) by the shell of the proton (neutron), two columns `mf[p0p3/2] corr[p0p3/2]` per shell (at most 22 shells), which add up to `obmd.all_p.dat` / `obmd.all_n.dat`. After the
  correlation operator the two nucleons of a pp or nn pair cannot be told apart: half of their correlated part goes to each of the two shells. In np pairs the proton belongs to the proton shell.
- only with `shells=pairs`: `obmd_shells.<pp|nn|np_p|np_n>.dat`, the same two columns for every pair of shells (`n0f7/2-p0d5/2`; 208Pb: up to 352 pairs in a file, 1.3 MB together), which add up to `obmd.<channel>.dat`.

Selections and momentum grids work as in `obmd`; not with `layout=legacy`. Python: `Nucleus.obmd_shells()`, `lca.read_shell_table`, `lca.read_shell_columns`.

**Selection of the correlated pair** (`tbmd_td`, `tbmd_rel`): `nA= lA=` (bra), `nB= lB=` (ket), `S=`, `T=` keep only these states in all parts, e.g. `lA=0 lB=0 S=1 T=0`. n and l are those of the mean-field state, *before* the correlation operator acts (the tensor operator adds l + 2 and l - 2); S and T are not changed by it. In the mean field and the two-body part the correlated pair is the measured one. In the three-body part it is not: the measured pair is the spectator and one nucleon of the correlated pair, its own S and T are selected with `measured_S=`, `measured_T=` (below).

- The selections add up to the full distribution, with one exception: in the three-body part `T=0` and `T=1` leave out the interference of T = 0 and 1 of the correlated np pairs. It is up to 10% (7Li, 18O) and integrates to zero. For bra and ket different (`lA=0 lB=1`) the two orders are averaged.
- The integrals in the header are those of the selection, the norms those of all states, so normalised selections add up too.

**S and T of the measured pair** (`tbmd_td`, `tbmd_rel`): `measured_S=0|1`, `measured_T=0|1` keep only measured pairs with this total spin and isospin, e.g. `measured_S=1 measured_T=0` for deuteron-like np pairs; the file names end with `_mS1_mT0` (m = measured; `mS=` and `mT=` are the former names of these options and are still read). In the mean field and the two-body part this is the same as `S=`, `T=`. In the three-body part it is not: 4He has no pairs with S,T = 1,1 in the mean field, and the tensor correlation with a third nucleon makes them, up to 60-70% of the pp pairs at 1.5 fm^-1.

- The four parts add up to the full distribution, for every pair type and column. Can be combined with a selection of the correlated pair (`S=1 measured_S=0`), not with `odd=yes` if `measured_T` is given.
- np file with `measured_T`: the columns `3b[pp+n]` and `3b[np+p]` interfere (also `3b[nn+p]` and `3b[np+n]`), half of the interference is in each. Their sum, the ppn (pnn) triplet, is unique.
- `each` instead of 0 or 1 calculates both values, in files of their own with the same names: `measured_S=each measured_T=each` writes the four combinations and takes hardly longer than one of them, because they share all expensive sums. `tbmd_td` with 4 threads: 48Ca 2 s, 108Ag 7 s, 208Pb 1 min (1.9 GB) for the four together, with the columns per correlation function.
- Python: `n.tbmd_rel(measured={"S": 1, "T": 0})`, `Runner().tbmd_rel(4, 2, "He4", measured_S=1, measured_T=0)`; `n.tbmd_rel(measured={"S": "each", "T": "each"})[1, 0]["np"]` for the four combinations together. Derivation and numbers of pairs: manual, "Spin and isospin".

**Normalisation of `tbmd_td` and `tbmd_rel`.** The files are not normalised (unless `normalised=yes`: one norm per measured pair type, applied when writing). The pp, nn and np files have everything in the header to do it afterwards, without a new calculation:

```
# integral mf = 15 (number of pp pairs)          12C, exact integrals, not from the grid
# integral corr = 0.417050621
# integral 3b[pp+p] = 3.33640497
# integral 3b[np+p] = 8.87774147
# pair norm = 1.8420798
# triplet ppp: fraction = 0.4, norm = 1.58387087, columns = 3b[pp+p]
# triplet ppn: fraction = 0.6, norm = 2.01421909, columns = 3b[np+p]
```

- *One norm per measured pair:* divide every column by `pair norm`. The ratio of ppn to ppp stays as calculated.
- *One norm per triplet,* like the channels of `obmd`: multiply `mf` and `corr` by the sum over the triplets of fraction/norm, divide every `3b[...]` by the norm of its triplet; `3b` is their sum and `total` = `mf` + `corr` + `3b`. `fraction` is the share of the possible third nucleons.

Both hold for the multipoles and angles too, and give the number of pairs as total integral. For all pairs normalise the three files and add them. The two differ at second order in the correlations, which the LCA does not fix (manual, "Triplets and norms"). In Python:

```python
d = {p: lca.read_pair_distribution(f) for p, f in files.items()}     # p = "pp", "nn", "np"; or d = lca.Runner().tbmd_td(12, 6, "C12")
pp = d["pp"].normalise("triplet")                                    # or "pair"; pp["total"][iP, ik], pp["3b[np+p]"], pp.P, pp.k
total = lca.add_pairs(x.normalise("triplet") for x in d.values())         # all pairs
r = lca.Runner().tbmd_rel(12, 6, "C12")                                   # n2(k): the same with r["pp"]["total"][ik]
```

With `correlations=central`, `central,tensor` or `all` this shows where the tensor correlation (mostly np pairs) dominates. 12C, ppn share of the three-body part of the pp pairs: 0.68 at k = 0.5, 0.87 at 1.5 and 0.73 at 3 fm^-1 (hard core; VMC 0.88 at 3 fm^-1).

Derivation, size of the effect and checks: manual, sections "IPM and two-body part" and "Three-body part".

Parameters: `hardcore` = standard hard-core central correlation, `vmc` = VMC fit; the HO parameter is
hbar*omega = a A^(-1/3) - b A^(-2/3) MeV, i.e. nu = 938 hbar*omega / 197.327^2 fm^-2 (wave functions ~ exp(-nu r^2 / 2));
`qmax` has no effect any more: `obmd` (since #148) and `obwd` (since #149) have no sum over multipoles that is cut off (manual section "Momentum distribution"). It is still accepted, so that existing scripts keep working, but it is no longer part of the directory name (before #152 the names ended with `_q18`; the Python readers accept both). In older results it was the largest multipole q (Eq. D.37 of the thesis, which is incomplete, see the manual).

**Mean field.** `meanfield=ho` (default) fills the shells of a harmonic oscillator, `meanfield=ws` those of a Woods-Saxon potential (parameters of arXiv:0709.3525, with spin-orbit and Coulomb part; the shells and their
occupation are the same). Options of `obmd`, `obdens`, `obwd`, `kinenergy`, `radius`, `lca_all`, `tbmd_rel` and `tbmd_td`; not with `layout=legacy`, or `shells=` together with a selection of pair states. The Woods-Saxon functions are expanded in
oscillator functions, up to `quanta=` oscillator quanta (default: those of the last shell + 10); `a`, `b` then hardly matter. The energies of the shells are printed and in the header, `_ws` is added to the directory name. A shell
that is not bound gives an error. Compared with the oscillator (A >= 12): radii change by up to 2.3% (neutron skin of 48Ca 0.22 -> 0.29 fm, 208Pb 0.32 -> 0.22 fm), n(k) by up to 7% at 0.5-1 fm^-1, up to 29% around
1.5 to 1.8 fm^-1 and 1-10% above 2.5 fm^-1, the kinetic energy by 1-6%; more for 4He and the neutron-rich Be isotopes (table in section 8). It takes longer: `obmd` 2 s for 48Ca, 7 s for 108Ag, 27 s and 0.7 GB for 208Pb, `obdens` about the same (4 threads); `obwd` 4 s for 16O, 18 s and 0.6 GB for 48Ca, 2.7 minutes and 3.7 GB for 208Pb (4 threads). The mean-field values (`mf` of `obmd` and `obdens`, IPM norm, radii and kinetic energy) are exact; small terms are left out of the correlated part (relative error 1e-4 for 48Ca) and of the Wigner (without `cm=yes`) and two-body mean field: the mean-field part of `obwd`, integrated over r, is too small by 8% at 2 fm^-1 and 53% at 3 fm^-1 for 48Ca, the total by less than 1e-4. In the three-body part of `tbmd_td` / `tbmd_rel` and in the split by shells pair states of high energy are left out: relative error about 1e-3 up to A = 60, up to 1e-2 for heavier nuclei. Times with 4 threads: `tbmd_td` with all S, T of the measured pair 8 s for 16O, `obmd shells=pairs` 9 s for 48Ca, `tbmd_td relative=yes` 14 s and 1.3 GB for 48Ca, 22 s and 1.1 GB for 108Ag, 5 minutes and 2.9 GB for 208Pb. Manual, section "Woods-Saxon mean field".

`meanfield=wsfit` (#249) is a Woods-Saxon potential fitted with the correlations included, because the potential of `ws`, fitted to spectra without them, gives charge radii that are 3 to 8% (hard core) or 1 to 6% (VMC) too small (A >= 12). Use it with `cm=yes`: the calculated nuclei of the fit have no motion of the centre of mass.
The data are charge radii, measured charge densities and separation energies of 12C, 16O, 40Ca, 48Ca, 58Ni, 88Sr, 124Sn, 208Pb; `hardcore` and `vmc` have their own parameters, and `_wsfit` is added to the directory name (all results below with `cm=yes`):

| | V(A) [MeV] | kappa | R [fm] | a [fm] | radii of the 8 nuclei | displaced charge |
|---|---|---|---|---|---|---|
| `ws` | 52.06 | 0.639 | 1.26 A^(1/3) | 0.662 | hardcore -3.7 to -7.5%, vmc -1.5 to -5.8% | 5.3-9.6%, 2.1-7.2% |
| `wsfit`, hardcore | 50.79 - 13.97 A^(-1/3) | 0.678 | 1.223 A^(1/3) + 0.481 | 0.657 | -1.4 to +2.3% | 0.8-2.3% |
| `wsfit`, vmc | 50.02 - 9.55 A^(-1/3) | 0.678 | 1.241 A^(1/3) + 0.339 | 0.614 | -1.6 to +2.2% | 1.0-2.3% |

Compared with `ws` (hardcore) n(p) decreases by 6% (208Pb) to 16% (12C) at 3 to 4 fm^-1 and the kinetic energy by 2 to 4.5 MeV per nucleon. Not for 4He (charge radius 9% too large; use `ho` with the default a, b: +2% hardcore, +5% vmc); the last proton shell of 208Pb is at -7.1 MeV (hardcore; measured -8.0). Files written with `wsfit` before #253 (code version in the header) have the first fit, without the part of the depth that depends on A: V = 47.44 (hardcore), 47.75 MeV (vmc), last proton shell of 208Pb at -4.5 MeV, n(p) within 2% (208Pb at 1.5 fm^-1: 5%). The energies of `spectral` are those of `ws` for every mean field. Results for 22 nuclei: section 8.
The fit: `tools/fit/fit_woods_saxon.py hardcore` (needs the Python module; `--check` only prints the comparison). In Python also own parameters: `lca.Nucleus(40, 20, meanfield="ws", potential={"V": 50., "radius": 1.25, "offset": 0.1})`. Manual, sections "Potential fitted with correlations" and "Fit of the potential with correlations".

**Motion of the centre of mass.** The mean field has a fixed centre, so the nucleus as a whole moves in it. `cm=yes` removes this motion from the results of `radius`, `kinenergy`, `obmd`, `obdens`, `obwd`, `tbmd_td` and `spectral` (default `no`; `_cm` is added to the directory name). For the oscillator this is exact, also with correlations and for open shells:
<r^2> decreases by 3/(2 A nu), the kinetic energy of the whole nucleus by 3/4 hbar omega (standard `a`, `b`: rms radius 4He -0.25, 12C -0.07, 208Pb -0.004 fm; kinetic energy per nucleon 4He -3.5, 12C -0.9 MeV). The norms and `tbmd_rel` do not depend on it. In `tbmd_td` the pair momentum P is then the one in a nucleus at rest
(A >= 3, all options, 10% more time): <P^2> of s-wave nucleons decreases by the factor 1-2/A, and there are more pairs with P = 0 (4He 2.8 times, 12C 1.3 times).
In `spectral` strength also moves from the deep shells to the higher ones (0s protons of 12C 1.97 -> 1.65, 16O 1.95 -> 1.60, 40Ca 2.05 -> 1.91), and the mean removal energy decreases by 0.1 to 1.7 MeV (section 8); up to 30% more time. `obmd` and `obdens` with a selection
of pair states have the same factor as without one. With `shells=` (A >= 3) every pair of shells is the state of the pair without the motion of the nucleus that is closest to these two shells, and strength moves to the higher shells:
in 16O the pairs 0s-0s, 0s-0p and 0p-0p have 12%, 40% and 48% of the nucleons with k > 2 fm^-1 with this motion, 8%, 32% and 60% without it.
`obwd` (A >= 3) is then the distribution of k = p - P/A and r - R; its integrals over r and k are `obmd` and `obdens` with `cm=yes`. The effect is largest at k = r = 0: total 4He 2.4, 12C 1.8, 40Ca 1.2, 208Pb 1.09 times the value with the motion.
`rms_calc cm=yes` writes the radii without the motion to `rms4_cm.txt`, `rms_iso cm=yes` prints them as well.
With `meanfield=ws` it is there for `radius`, `kinenergy`, `obdens` (with the charge density), `obmd`, `obwd`, `tbmd_td` and `spectral` (`lca_all` with these steps). Radii and kinetic energy are those of r - R and T - P^2/2AM, with the second moments of R and P in the mean field (IPM: 4He protons 1.85 -> 1.60 fm, 14.0 -> 10.5 MeV; 12C 2.44 -> 2.36 fm, 16.6 -> 15.7 MeV).
The projection of the mean field on P = 0, another definition of the nucleus at rest, gives 1.65 fm and 9.8 MeV, 2.38 fm and 15.5 MeV.
`obmd` and `obdens` are exact for the mean field (momentum p - P/A, distance r - R, averaged over P as the radii) and approximate for the remainder of the correlated part (about 1%: of n(p) up to 5 fm^-1, of the maximum of the density for A = 4 with the hard core, less for heavier nuclei).
Selections of pair states and the pairs of shells (`shells=`) are approximations: the same correction for every part, with numbers of pairs from the oscillator with the same radius. The parts add up to `obmd` and `obdens` (pairs of shells to 1e-3 of the maximum, as with the motion), and for 16O the shares above are the same within 0.4%.
A part that is small can be slightly negative (48Ca: 1s-0s pairs at small k, 7e-4 of n(k); 208Pb up to 5e-3). 4 threads: selection for 48Ca 8 s, `shells=yes` 16O 2 s, 48Ca 16 s, 208Pb 3 minutes and 2.4 GB (selection 50 s).
`obwd` is exact for the mean field too and approximate for the correlated part (at most 0.7% of the maximum of w(k, r) for an oscillator with a reference nu that is 7% off); a selection of pair states is approximate for both. 4 threads: 48Ca 14 s (11 s without `cm=yes`), 208Pb 4 minutes.
Numbers of nucleons, radii and kinetic energy are those of `radius` and `kinenergy`. All of these need A >= 3. The projection on P = 0 gives for 12C the same n(p) within 4% up to 1.5 fm^-1; for 4He it is 14% larger at p = 0 and 23% smaller at 1.5 fm^-1 (without correlations).
`tbmd_td` is an approximation: the correction is the one of the oscillator with the same mean square radius (manual, section "Woods-Saxon mean field"). Without correlations it agrees with the projection on P = 0 within 3% for 12C and 6% for 4He (np pairs at rest).
`spectral` is an approximation for the division over shells and energies: numbers of nucleons in the shells and corrections of the correlated parts from that oscillator, and the integral over E is `obmd` (manual, section "Motion of the center of mass" of the spectral function: 12C without correlations within 3% of the exact shells at 0.5 to 1.5 fm^-1). It takes twice as long as without `cm=yes` (4 threads: 12C 7 s, 48Ca 40 s; 208Pb 7 minutes for 8 momenta, 1.0 GB).
In `tbmd_td` selections of the correlated pair (`nA=` ... `T=`) and of the measured pair (`measured_S= measured_T=`) are corrected with the ratio for all pairs, so they add up as without `cm=yes`; the error of the correction for a selection is 0.1 to 3% of all pairs at P = 0 (oscillator with a reference nu that is 7% off, 7Li and 12C; the motion itself changes them by 4 to 35%). Section 8 has fitted `a`, `b` for calculations with and without it. Manual, sections "Center-of-mass motion", "Pairs in a nucleus at rest", "Motion of the center of mass" (spectral function) and "Charge density".

**Charge density.** `obdens charge=yes` folds the densities of protons and neutrons with the charge distributions of the nucleons (form factors of Kelly, Phys. Rev. C 70, 068202, and the Darwin-Foldy term; no spin-orbit term, no meson-exchange currents). Use it with `cm=yes` to compare with electron scattering.

**Spectral function.** `spectral` writes P(p, E): the momentum distribution of `obmd` divided over the removal energy E (separation energy plus excitation energy of the A-1 system, without its recoil), so int p^2 dp dE P = Z or N and the integral over E is
the `total` column of `all_p` / `all_n`. Columns: `p`, `E` (centre of the bin), `total`, `1h` (one hole: the second nucleon of the correlated pair stays in its shell, mean field included), `2h` (two holes and a nucleon in the continuum, with its kinetic energy), then `1h` by shell of the hole and `2h` by species of the second nucleon.
Rows sorted in p, then E. The header gives the energies that were used and the part of n(p) above `Emax` (at most 12% for 12C, at p = 4.9 fm^-1). 4 threads: 12C 0.4 s, 40Ar 6 s, 2.6 MB per file.

The energies of the holes are by default the eigenvalues of the Woods-Saxon potential, shifted so that the least bound shell is at the measured separation energy (AME2020, a table of 39 nuclei is in the code), with a Breit-Wigner form whose width grows with the excitation energy and whose tail goes smoothly to zero between excitation energies of 60 and 100 MeV. The deep shells are probably too weakly bound in this way,
so put in measured values where you have them. `data/energies/` has files with values from the literature for 12C, 16O, 40Ar and 40Ca (sources in the files), e.g. `energies=data/energies/C12.txt`. The format of `energies=file`, one change per line:

```
# [MeV]; width = full width at half maximum
0s1/2 p mean=38 width=12 shape=gauss     # shape=auto (default, no width), bw (Breit-Wigner) or gauss; width=0 is a line
0s1/2 n mean=41                          # what is not given keeps its default
separation p 15.957                      # one nucleon: p, n
threshold np 27.411                      # two nucleons: pp, nn, np (needed for nuclei that are not in the table)
```

**Tables for event generators:** `pke=yes` also writes `spectral_pke.p.dat` and `spectral_pke.n.dat` in the format of the `pke*` tables that GENIE (`SpectralFunc`) and NuWro read: a line with the numbers of bins of E and p, the lower limits, the upper limits, then for every p its value and pairs `E P`. Units MeV and MeV^-4, E and p are centres of
the bins (10 MeV/c in p, `Estep` in E, up to `kmax` and `Emax`), 4 pi int p^2 dp dE P = Z or N minus what is outside of the grid. The format has no comments: the energies and settings are in `spectral.p.dat` and `spectral.provenance.json` of the same run. The tables were checked against the format and the reader code of GENIE, not run in a generator.

The directory name does not contain the energies: use another `outputdir` for another file. `meanfield=ws` uses Woods-Saxon functions (2 to 5 times the time for light nuclei, about the same as `ho` for A > 100; for most nuclei the two-hole part is 1 to 7% larger and the mean removal energy up to 1.1 MeV higher, see section 8; the energies of the holes are the same as with `ho`), `cm=yes` removes the motion of the centre of mass (see above; with `meanfield=ws` an approximation for the division over shells and energies). Theory, checks and limits: manual, section "Spectral function".

**Grids of the one-body distributions.** `kmax`, `kstep` (fm^-1) set the momentum grid of `obmd` and `obwd`, `rmax`, `rstep` (fm) the radius grid of `obwd`; all grids start at 0. Defaults: k from 0 to 4.9 in steps of 0.1;
50 radii in steps of 2.5 A^(1/3)/50. Limits: `kmax` <= 20, `rmax` <= 20 (the integration rules were checked up to there), 2001 points per grid, 250000 points (k, r). A grid that is not the
default is added to the directory name (`_kmax15_kstep0.05`), and more digits of k and r are printed if the step needs them. The time grows with the number of points. Example: for 4He the
kinetic energy per proton from n(k) is 26.2 MeV with the default grid and 27.758 MeV with `kmax=15`; `kinenergy`, which has no grid, gives 27.759 MeV.

`obdens` has its own radius grid, 0 to 15 fm in steps of 0.1 fm by default (`rmax`, `rstep`, same limits).

**Grids of the two-body distributions.** `tbmd_td`: `kmax`, `kstep` for the relative and `Pmax`, `Pstep` for the pair momentum (limit 20 fm^-1, 250000 points (P, k)), `angles=` and `Kmax=` for the angle.
`tbmd_rel`: `kmax` (at most 10), `kstep`. Values that are not the default are added to the file names. All grids of the drivers have equal steps and start at 0; the classes of the library
(`lca::PairDensity`, `lca::SpectatorGrid`, `lca::RelativeDensity`) take any list of points.

Example (4 threads: `obmd` 0.03 s for 12C and 0.2 s for 48Ca, `obwd` 0.1 s for 12C and 0.4 s for 48Ca):

```
mkdir -p /tmp/lca/bin /tmp/lca/out && ln -s $PWD/data /tmp/lca/data && cd /tmp/lca/bin
OMP_NUM_THREADS=8 $OLDPWD/bin/obmd 4 2 He4 all iso hardcore /tmp/lca/out
```

Cost: `obmd` takes seconds for every nucleus (208Pb: 2-3 s with 4 threads), `obwd` 1 s for 108Ag and 5 s (0.2 GB) for 208Pb. Norms, radii and kinetic energies are cheap. Two-body distributions and a table for all nuclei: section 8.

### Output files

One directory per run, named by the settings (`layout=tree`, the default since #124):

```
<outputdir>/<name>/<tag>/obmd.<channel>.dat       (obwd: ./<name>/<tag>/obwd.<channel>.dat)
<outputdir>/<name>/<tag>/obmd.provenance.json      (obdens: the same with obdens)
```

with `<tag>` = `<hardcore|vmc>_<all|letters of c,t,s>_a<a>_b<b>` (plus the grid if it is not the default, e.g. `_kmax15`), e.g. `He4/vmc_all_a45_b25` (results from before #152: `..._b25_q18`), and `<channel>` = `pp`, `nn`, `np_p`, `np_n`, `all_p`, `all_n`, `all` (`all_p` = proton distribution of all pairs: legacy `00.p`; `np_p` = legacy `-11.p`). A run restricted to a pair of shells gets `.shell<nA>_<lA>_<nB>_<lB>` before `.dat`. Python: `lca.find_run(outdir, name)` gives the directory, `lca.load_channels(dir)` reads it, `lca.parse_filename` returns name, tag and settings. (`include/output_layout.h`.)

**Legacy layout** (`layout=legacy`, for scripts that expect the old names; same file content): `dens_iso_ob5.hard<0|1>.nu<nu>.<pairs>.<ctv>.<name>.-1-1-1-1[.p|.n]` and `wigner_iso_ob2.hard...` with `<pairs>` =
`11` (pp), `-1-1` (nn), `-11` (np), `00` (all pairs), suffix `.p`/`.n` = proton/neutron momentum distribution of that pair
type, `<ctv>` = central/tensor/spin-isospin flags (`111` = all on). These are the names of all older results. Drawbacks: `a`, `b`, `qmax` and the grids are not in the name (runs differing only in those overwrite each other) and that the channel is a digit code.

Each file starts with `#` comment lines: timestamp, **provenance** (full command line, resolved parameters, git
commit / branch / clean-or-dirty of the compiled code, build, host, threads), the correlation operators, and the norms
`# norm(s) = pp nn np_p np_n p n total`. The data rows are written in the order of `k` (for `obwd` of `k`, then `r`); the threads
compute them in any order, the writer collects them first, so no sorting step is needed afterwards (files from before this change have the rows in
thread-completion order). Then columns:

- `obmd`: `k [fm^-1]`, mean field, correlated part, total, then the central / tensor / spin-isospin pieces and their cross terms.
  `mf` and `total` are divided by the channel norm.
- `obwd`: `k`, `r [fm]`, then the same columns. Here `mf` is the **un-normalised** mean field and
  `total = mf/norm + corr` with the channel norm from the header; int d^3r W(k, r) = n(k) (x 4 pi).

`normob_iso` and `rms_calc` write tables without comment lines and put the provenance in `<table>.provenance` and, machine-readable, `<table>.provenance.json` (Python: `lca.read_provenance_json`). The provenance also covers the radial-integral settings (`include/integration_params.h`), and for a build from a dirty tree the SHA1 of the uncommitted diff and the changed files. `pairs` tables (`Pairs.*`) and `rms_iso` (stdout) carry the header too. `obmd` (iso mode) and `obwd` also write one `obmd.provenance.json` (`obwd.provenance.json`) in the run directory (legacy layout: `obmd.<name>.<tag>.provenance.json` in the output directory; `<tag>` is e.g. `hardcore_all_a45_b25`, correlations `all` or the letters c/t/s, so runs with different settings do not overwrite each other) per run, next to the files that carry the `# provenance:` header. Every driver prints its code version with `--version`.
Relations that hold for the pair-type files: `00.p = 11 + (-11).p`, `00.n = (-1-1) + (-11).n`, `00 = 00.p + 00.n`.

### Batch runs: `tools/regenerate/regenerate.py`

```
python3 tools/regenerate/regenerate.py --out ~/lca_results --only He4,C12,Ne22 --dry-run     # the plan; without --dry-run it starts
```

It calculates the results of a list of nuclei (by default 35 from 4He to 208Pb; `--only` takes any nucleus, symbol and mass number) with all correlations, in the tree layout. Needs `make install` and Python 3.9 or later, no packages.

**Directories and other settings.** All options are in `--help`; they can also be written in a file, so that they need not be repeated: copy `tools/regenerate/regenerate.ini.example` to `~/.config/lca/regenerate.ini` (or use `--config FILE`) and change what is different on your computer. An option on the command line goes before the file.

| option | meaning | default |
|---|---|---|
| `--out` | directory of the results | `LCA_runs/regen_tree` next to the repository |
| `--protect` | directories with results to keep, `--force` refuses them | none |
| `--bindir`, `--mosh-dir` | drivers, Moshinsky brackets | `bin/`, `data/mosh/` of the repository |
| `--cache-dir` | new Moshinsky brackets | `mosh_cache` in the output directory |
| `--threads`, `--min-free-mb` | threads per calculation; a calculation is stopped if less memory is available (Linux only) | 4, 1500 |
| `--only`, `--steps` | nuclei; `radius,kinenergy,obmd,obwd,tbmd_td,tbmd_rel`, also `tbmd_angles,spectral` | 35 nuclei, the first six steps |
| `--central`, `--meanfield` | `hardcore` or `vmc`; `ho`, `ws` or `wsfit` | `hardcore`, `ho` |
| `--a`, `--b` | hbar omega = a A^(-1/3) - b A^(-2/3) MeV | 45, 25 |
| `--cm` | `yes`: without the motion of the c.m. (`cm=yes` of the drivers; `obwd` needs A >= 3; `tbmd_rel` does not depend on it) | `no` |
| `--pke` | step `spectral`: also the tables for event generators (`spectral pke=yes`), three times the time | `yes` |
| `--wigner` | nuclei with a Wigner distribution: `all`, `none` or a list | `all` |
| `--force`, `--dry-run` | calculate finished steps again; only show the plan (not in the file) | |

**What runs.** Every nucleus, in ascending A, is one `lca_all` process for the one-body results (`steps=radius,kinenergy,obmd,obwd`), followed by one `tbmd_td relative=yes` for both two-body distributions, `tbmd_td` and `tbmd_rel` (one row `tbmd_td+tbmd_rel` in `timing.tsv`; `terms=yes`: with the columns per correlation function; not divided by the norms, which are in the headers). The optional step `tbmd_angles` is n2(k, P, theta) at theta = 0, 30, 60 and 90 degrees between k and P, up to 4.9 fm^-1 in steps of 0.1; `spectral` is the spectral function.

**Logs.** The script writes `timing.tsv` (wall time of the setup and of every step, user/system time and peak memory of every process), `run.log` (`tail -f` it) and a log per run; `--central vmc`, `--meanfield ws`, `--cm yes` and other values of `--a`, `--b` have their own (`timing_vmc.tsv`, `run_vmc.log`, `logs_vmc/`; `timing_a48_b20_cm.tsv`) in the same directory. It can be stopped with SIGINT/SIGTERM and started again: finished steps are skipped. Do not write into a directory that is synchronised with a cloud service: the sync client makes stray copies (`obmd.pp (2).dat`) of files while they are written. `tools/regenerate/archive.py` collects finished series in zip files, one per series (section 8).

## 3. Layout

```
include/ src/   library libnmd (flat, ~50 classes; see CLAUDE.md "Architecture" for the data flow)
main/           drivers
test/           ctest suite + test/reference/ data
data/mosh/      shipped Moshinsky brackets (read only; new ones go to the cache dir)
manual/         LaTeX manual (`lca_manual.tex` + `chapters/`; `checks/`: scripts that verify its formulas; `manual.tex` and `manual_reorg.tex` + `parts/`: earlier versions)
notebooks/      four Jupyter notebooks with the physics results (published as web pages)
data/energies/, data/radii/, data/densities/   hole energies and widths from the literature, measured charge radii and charge densities
python/         `lca/`: Python package (calculations in Python, runner for the drivers, readers); `src/core.cpp`: its compiled part
tools/profile/  self-sampling profiler
tools/regenerate/  batch script for many nuclei, archive of finished series
tools/fit/      fit of the Woods-Saxon potential
docs/           `LITERATURE.md`: papers behind the code, mapped to manual and code; `NOTATION.md`: names in manual, code and papers
pyproject.toml  `pip install .`: package with library, drivers and data
Dockerfile, lca.def   images for Docker and Apptainer
cmake/          build helpers (git version at build time, find modules)
```

Data flow in one paragraph: shells are filled for given A and Z (`shell.h`, `nucleus_iso.h`); all nucleon pairs are built and
re-expanded in relative and centre-of-mass HO coordinates using Moshinsky brackets (`recmosh.h`); link strengths between
pair coefficients are computed once and shared (`isolinkstrength`, `IsoMatrixElement`, which carries pp, nn, np_p, np_n);
operators (`norm_iso_ob`, `rms_iso_ob`, `density_iso_ob3`, `wigner_iso_ob3`) sum matrix elements of the mean-field and
correlated parts; correlation functions are in `correlation_functions.h`.

## 4. Python

The package `python/lca` has two ways to get results, both as numpy arrays in the same classes:

- `lca.Nucleus` calculates in the Python process, without files. It needs the compiled module.
- `lca.Runner` runs the drivers in a sandbox and reads their output files with the provenance header (numpy only).

### Calculating in Python

`pip install` (section 1) builds the module. In the repository it is built with the option `NMD_PYTHON`; it needs the Python headers and pybind11 (Debian/Ubuntu: `python3-dev pybind11-dev`, or `pip install pybind11`):

```
cd build && cmake -DNMD_PYTHON=ON .. && make -j && make install     # another Python: -DPython3_EXECUTABLE=/path/to/python3
```

```python
import sys; sys.path.insert(0, "python")          # in the repository; not needed after pip install
import lca

c12 = lca.Nucleus(12, 6, "C12", threads=4)          # the pair data are kept: further calculations with this nucleus are faster
c12.radius()                                        # {"all", "p", "n"} -> {"IPM": 2.458, "LCA3": 2.342} (fm)
c12.kinenergy()["all"]["T_LCA"]                     # 31.5 (MeV per nucleon)
c12.norms()["total"]["total"]                       # 1.4349
mom = c12.obmd()                                    # {channel: Distribution}, on the default k grid
long = c12.obmd(kmax=10, kstep=0.05)                # other grids: kmax, kstep; for obwd also rmax, rstep
rho = c12.obdens(central="vmc")["all_p"]            # density rho(r): rho.r, rho.total, rho.tensor, rho.rms()
P = c12.spectral(energies=lca.data_path("energies", "C12.txt"))["p"]  # spectral function: P.p, P.E, P["total"], P["2h"], P.momentum(), P.mean_energy()
c12.shell_pair_numbers(n=0, l=0)                     # pair counting: numbers of pairs of every two shells with these relative quantum numbers; pair_states(): all states
c12.hole_energies()                                 # energies of the holes, a dict that can be changed and given to spectral(energies=...)
lca.Nucleus(12, 6, cm=True).charge()                # charge density without the motion of the centre of mass; .meta["charge_radius"]
lca.measured_charge_density(12, 6, r)                # {"SOG", "FB"}: fits to elastic electron scattering for 67 nuclei (data/densities/), same normalisation
lca.Nucleus(4, 2, cm=True).tbmd_td(P=[0.])["np"]    # np pairs with total momentum 0 in a nucleus at rest
spin1 = c12.obmd(selection={"S": 1})                # only these pair states (nA, lA, nB, lB, S, T), also in obwd
wig = c12.obwd(central="vmc")                       # {channel: Wigner}

shells = c12.obmd_shells()                          # n(k) by pair of shells, all terms; cut=2.0 (fm^-1) for the integrals "high"
shells.table()[0]                                   # largest contribution to the high momenta: np n0p3/2 p0p3/2, 28.5%
shells.pair("np", "0p3/2", "0s1/2")["tensor"]       # n(k) of one pair of shells (np: neutron shell first)
shells.shells["p0p3/2"]["total"]                    # n(k) of the protons of one shell

rel = c12.tbmd_rel()                                # {"pp", "nn", "np": PairDistribution}: n2(k), k = |k1 - k2|/2
pp = rel["pp"].normalise("pair")                    # divided by the exact norm of the pp pairs ("triplet": one norm for ppp, one for ppn)
pp["total"], pp["mf"], pp["3b[np+p]"], pp["tensor"] # arrays [k], the columns of the driver
td = c12.tbmd_td(k=[0.5, 1, 2, 4], P=[0, 0.5], angles=(0, 90))   # n2(k, P) and n2(k, P, theta); any ascending points, arrays [P, k]
td["np"]["total@90"]
c12.tbmd_rel(measured={"S": 1, "T": 1})["pp"]       # only measured pairs with this total spin and isospin
ca48 = lca.Nucleus(48, 20).tbmd_td(Kmax=1, odd=True)["np"]        # k = (k_n - k_p)/2: ca48["mf1"] / (3 * ca48["mf"]) is the mean cos(theta)
lca.add_pairs(d.normalise() for d in rel.values())  # all pairs
lca.correlation_functions(r, central="vmc")          # arrays "central" (= -g_c), "tensor", "spinisospin" at the distances r = |r1 - r2| [fm]

for a in (40, 45, 50):                              # every method takes the settings of the drivers
    print(a, c12.radius(a=a, b=25, central="vmc", correlations=["central", "tensor"])["all"]["LCA3"])
```

`lca.Nucleus(48, 20, meanfield="ws")` uses the Woods-Saxon mean field in all methods (`shell_energies()` gives the energies).

The numbers are those of the drivers `radius`, `kinenergy`, `obmd` (`obmd_shells`: `shells=pairs`), `obdens`, `obwd`, `tbmd_rel` and `tbmd_td`, with full precision instead of the printed digits. Wrong values raise
`ValueError`. In `norms()`, as in the file headers, `p` and `n` are parts of the norm per nucleon (p + n = total); the table `norms.dat` has them multiplied by A/Z and A/N.
One calculation runs at a time (it uses `threads` OpenMP threads), other Python threads can continue. With `multiprocessing` use the start method `spawn` or `forkserver`.
Large nuclei need as much memory as the drivers (section 8).

### Notebooks

To read them with their output: https://wcosyn.github.io/LCA/ (made from the notebooks on `master`). To run them: they need the compiled module (above) and numpy, matplotlib and ipykernel. The simplest way that works everywhere is a virtual environment in the repository (ignored by git), made with the Python the module was built for:

```
python3 -m venv .venv                                        # Debian/Ubuntu: package python3-venv
.venv/bin/pip install -r notebooks/requirements.txt
```

VS Code: open the notebook, "Select Kernel" > "Python Environments" > `.venv`. For Jupyter in the browser: `.venv/bin/pip install jupyterlab`, then `.venv/bin/jupyter lab notebooks/`. After a `git pull` build and
install again: a module older than the Python files gives errors like `'Settings' object has no attribute ...`; `import lca` that finds no module means that it was built for another Python version.

`notebooks/one_body.ipynb`: one-body momentum distributions of the nuclei of the CaFe analysis (high-momentum protons, pair counting, entropy), the contributions of the correlation functions and of the pair types, and a comparison
with variational Monte Carlo. Also which relative states make the tail, Woods-Saxon functions, the motion of the centre of mass, the deuteron against AV18, CD-Bonn and Paris (`notebooks/deuteron.table`), densities and charge radii. It calculates everything with `lca.Nucleus` (two to three minutes); GitHub shows it with its figures. The tables of the other calculation are in `notebooks/vmc_tables/`, with the papers to cite.

`notebooks/wigner.ipynb`: Wigner distributions of 12C, 40Ca and 48Ca: where the high-momentum nucleons are, kinetic energy as a function of r, radius as a function of k, neutron skin. The figures and Table 2 of
arXiv:2106.01249 with the present code, and the same with Woods-Saxon functions (about a minute, no input files).

`notebooks/two_body.ipynb`: two-body momentum distributions n2(k), n2(k, P) and the angle: the parts and correlation functions, np against pp pairs, ppp against ppn triplets, the two- and three-body parts of pairs at rest and of all pairs, pairs closer than 2.5 fm, the correlation functions against the deuteron, 6Li, selections, the relation with the one-body
distribution at large momentum, a comparison with variational Monte Carlo, and Woods-Saxon functions (about a minute).

`notebooks/spectral.ipynb`: spectral functions P(p, E): one hole and two holes, the energy of the high-momentum nucleons, neutrons (40Ar, 48Ca), heavy nuclei (108Ag, 208Pb), the energies of the shells as input, hard core against VMC function, Woods-Saxon against oscillator functions, without the motion of the centre of mass, and a comparison with the tables of
the event generator GENIE, and with the correlated part of the convolution model of arXiv:2612.14266 (about 5 minutes, 3 of them for the heavy nuclei). The GENIE tables are downloaded once into `notebooks/genie_tables/`; they are not part of this repository, cite their papers.

### Running the drivers

Use it in the repository after `make install`, or with the installed package:

```python
import sys; sys.path.insert(0, "python")          # in the repository; not needed after pip install
import lca

with lca.Runner(threads=8) as r:                    # sandbox in a temp dir, reads data/mosh of the repo, new brackets go to the sandbox cache
    mom = r.obmd(4, 2, "He4", "hardcore")           # {"pp", "nn", "np_p", "np_n", "all_p", "all_n", "all"} -> Distribution
    wig = r.obwd(4, 2, "He4", "hardcore")           # same keys -> Wigner (arrays of shape (nk, nr))
    norms = r.normob_iso(4, "hardcore")             # {(A, Z): {"pp": ..., "total": ...}}
    kin = r.kinenergy(4, 2, "He4", "hardcore")      # KinEnergy: kin["all"]["T_LCA"] in MeV per nucleon, rows pp nn np_p np_n all_p all_n all
    pairs = r.pairs(9, 4)                           # {(T1, T2): Pairs} with .total, .l_distribution, .counts

d = mom["all"]
d.k, d.mf, d.corr, d.total                          # sorted by k; mf, total divided by the channel norm
d.integrate("total")                                # int 4 pi k^2 n(k) dk on the grid
d.norms, d.provenance["code"], d.provenance["command"]
wig["pp"].momentum_distribution()                   # int d^3r W(k, r)
```

Existing output (also the reference files in `test/reference/`) is read with `lca.read_distribution(path)`,
`lca.read_wigner(path)`, `lca.read_norms(path)`, `lca.read_rms(path)` (`Runner.rms_calc(n)` runs `rms_calc`, `Runner.rms_iso(n)` the check `rms_iso`, both with `cm=True` if wanted), `lca.read_kinenergy(path)` (`Runner.kinenergy`), `lca.read_pairs(path)` (`Runner.pairs`; the `PairsPerShell.*` tables are not parsed), `lca.load_channels(directory, "dens"|"wigner", name)`; `lca.parse_filename`
decodes the channel, correlation flags and (new-style names) hard/nu from a file name. The drivers and data are those of the repository
in `LCA_ROOT` if this variable is set, else those of the installed package or of the repository with this file. Driver errors (bad arguments) raise `lca.run.DriverError` with the `[Error]` line.
`python3 -m unittest discover -s python/tests` runs the tests (also part of `ctest` as `python_wrapper`). The tests of the compiled module are skipped if it is not built.

## 5. Docker, Apptainer, CI

`Dockerfile` builds the code in an Ubuntu image (for x86 processors with AVX2; `--build-arg ARCH=` for any) and optionally runs the tests:

```
docker build -t lca .                          # --build-arg RUN_TESTS=0 to skip ctest, --build-arg GIT_DESCRIBE=$(git describe --always --dirty --match 'v[0-9]*')
docker run --rm -v lca-mosh:/opt/lca/data/mosh -v "$PWD/out:/out" lca obmd 4 2 He4 all iso hardcore /out
```

The working directory in the image is `/opt/lca/bin` (so `../data/mosh` resolves); the volume keeps the Moshinsky cache between runs (`LCA_CACHE_DIR` is set to it in the image).
The header of every output file has a line `container` with the version of the code and the digest of the base image. To record the digest of the image itself: `-e LCA_CONTAINER=<name@digest>`.

`lca.def` is the recipe for Apptainer (Singularity), for clusters where Docker is not allowed. Only this file is needed:

```
apptainer build lca.sif lca.def                                    # --build-arg REF=<branch, tag or commit>, default master
apptainer run lca.sif obmd 4 2 He4 all iso hardcore .              # any driver; output on the host
apptainer exec lca.sif python3 script.py                           # Python with the package lca
```

Finished Docker image of a release: `docker pull ghcr.io/wcosyn/lca:v2.0`, then `ghcr.io/wcosyn/lca:v2.0` in place of `lca` in the commands above (Apptainer: `apptainer pull docker://ghcr.io/wcosyn/lca:v2.0`). `.github/workflows/image.yml` publishes it when it is started by hand on GitHub.

`.github/workflows/ci.yml` builds, installs and runs `ctest` on every push and pull request, checks that the tests leave tracked
files unchanged, builds the Docker and the Apptainer image, and runs the Python tests with the package installed by `pip`. The image contains the Python package with the compiled module (`docker run --rm -it lca python3`, then `import lca`).

## 6. Tests

`ctest` in `build/` runs unit tests (3j symbols, Moshinsky brackets, shells, pair counting, link strengths, argument parsing,
provenance, the Python readers) and regression tests against reference results: norms (`results/norms.dat`, `norms_VMC.dat`), rms radii, the
kinetic energy operator, the Woods-Saxon side branch (radial states, HO expansion, `WSNucleus*` for 4He, and against the oscillator nucleus for 9Li to 18O), and momentum/Wigner distributions of 4He and 12C against stored results from earlier versions of the
code (reproduced to the printed digits). The two-body distributions are compared with independent calculations (Cartesian orbitals, closed forms) and with the norms. The Woods-Saxon mean field is tested with oscillator functions of another size, which must give the ordinary results. The full suite (256 tests) takes about a minute (`ctest -j4`); tests that are sensitive
to thread safety run with `OMP_NUM_THREADS=8`. `ctest -L cli` runs only the argument-checking tests; Details and
status: `CLAUDE.md` ("Testing status") and `ROADMAP.md`.

See also `docs/LITERATURE.md` for the papers behind the code and where each is implemented.

## 7. Conventions

K&R style with 4 spaces (`.clang-format`, `.clang-tidy` in the root; use `git clang-format` on touched code); Doxygen comments in the headers; units fm and fm^-1.
Work happens on branches and pull requests, see `CLAUDE.md` ("Workflow").

## 8. Known issues in older results

Results written before these fixes are slightly off. The code version of an output file is in its `# provenance: code = ...` line
(`git describe`; files from before the provenance header have none and count as affected); a file is fine if its commit contains the fix
(`git merge-base --is-ancestor <fix> <commit>`).
The table has the names of the time: `density_rel`, `density_td` and `norm_tb` are now `lca::TripletRelativeDensity`, `lca::PairSumDensity` and `lca::TwoBodyNorm`.

| fix (PR, commit) | affects | size |
|---|---|---|
| #66, `f2d9919`: `wigner_iso_ob3` passed the radial functions of the interference terms (central-tensor, central-spin-isospin, spin-isospin-tensor) in the wrong order | `obwd` output (`wigner_iso_ob2.*`), all nuclei | for N != Z the np.p / np.n split of the central-spin-isospin column was interchanged (that column is about 1% of the np channels at k = 0, so the np.p and np.n files change by up to 1%); the other cross columns and N = Z change by about 1e-3 of the column |
| #67, `b207337`: `rms_iso_ob::get_me_corr_left` lacked a factor 2 in the np cross term of the central correlation | `rms_calc`, `rms_iso` (and the rms moment of the Wigner check) for N != Z | proton and neutron radii by up to 3e-3 fm (48Ca; 9Be 1e-3 fm); the all-nucleon radii not at the printed digits; N = Z unchanged |
| #21-#23 | `density_iso_ob3` (`obmd`): the linear correlation terms were assembled with the arguments in the wrong order (np_p / np_n split) | `obmd` / `dens_iso_ob5*` files of N != Z nuclei: the np.p, np.n and the all-nucleon proton / neutron files (not pp, nn, np, all) | the correlated column changes by 3-20% of its maximum (total column 1-6%, up to 4% for 48Ca, 11Be); N = Z unchanged (compared on the 2026-12 regeneration, see below) |
| #106 | `rms_iso_ob` and the legacy `rms_ob` subtracted the tensor/spin-isospin interference of the correlated part instead of adding it | every rms radius (`radius`, `rms_calc`, `rms_iso`, `rms`, `fitcode`) of nuclei with partially filled LS shells, including the `radius.dat` files of the first regeneration (2026-12-21) | at most 1.6e-4 fm in the default parameter sets checked (9Be, 11B, 12C, 27Al, 48Ca, 56Fe), zero for 4He, 16O, 40Ca; norms, kinetic energy, `obmd` and `obwd` were right |
| #107 | `rms_iso_ob::get_me`: wrong Laguerre coefficients (`lB` for `lA`) in the R.r term between T = 0 and T = 1 np pairs of the mean field | proton and neutron radii (`radius`, `rms_calc`, `rms_iso`, `fitcode`), mean field and LCA, of N != Z nuclei, including the `radius.dat` files of the first regeneration (2026-12-21); all-nucleon radii and N = Z are unchanged | mean field: 18O p -0.0011, n +0.0009 fm; 48Ca p -0.0047, n +0.0031 fm; 56Fe p +0.0035, n -0.0029 fm (old minus exact); largest in the 35 nuclei: 124Xe p 0.011 fm; 48Ca neutron skin 0.008 fm too large (LCA 0.005 fm) |
| #112 | `norm_tb`: the two orderings of the tensor/spin-isospin interference had opposite signs and cancelled | correlated two- and three-body norms printed by `normtb` and `tbmd_rel` for nuclei beyond 4He; the distributions written by `tbmd_rel` were right | two-body part: 6Li, 7Li, 9Be, 18O at most 9e-6 absolute (2e-4 relative); the three-body part has the same relative error; zero for d and 4He |
| #122 | `fitcode`: charge radius of 108Ag entered as 4.6538 instead of 4.5638 fm (digits interchanged), N/Z in the neutron correction truncated to an integer; also refitted with the radii of #106, #107 | the fitted oscillator parameters and the `*fit*` rows of `rms_calc` | hbar omega +0.1 to +0.5%, proton radii up to -0.009 fm, see below. The default a = 45, b = 25 is not affected |
| #109 | the pair setup dropped coefficients below 0.007 (and links below 1e-5) | norms, radii, kinetic energy and `obmd` of heavy nuclei | norm: < 1e-4 up to 56Fe, 1.4e-4 for 108Ag, 8e-4 for 208Pb (1.7402 -> 1.7409); 208Pb radius +0.0004 fm; `obmd` 1e-3 of the column maximum |
| #110 | `obwd` uses the pair setup of #109 | `obwd` of heavier nuclei | 12C: none at the printed digits; 40Ca 6e-5, 48Ca 5e-4 of the maximum of W. Columns of interference terms that vanish for closed LS shells held noise of 1e-9 of the maximum, now 1e-19 |
| #137 | `density_rel`, three-body part: wrong sign in the brackets of the three-nucleon states (not antisymmetric in the third nucleon), interchanged angular momenta in two 3j symbols, correlation functions in the wrong order in the linear tensor and tensor/spin-isospin terms | `tbmd_rel` output (`dens_rel.*`) of every nucleus beyond 4He: columns with the three-body part, total | three-body part at k = 0: 12C 537 -> 404, 16O 1243 -> 918 fm^3; a few % above 1.5 fm^-1. Integrals and norms (`normtb`), the mean-field and two-body columns, `tbmd_td` and all one-body results are unchanged |
| #138 | `tbmd_rel`, `tbmd_td`: wave functions in momentum space and the radial integrals of the three-body part were interpolated linearly (steps of 0.05 and 0.1 fm^-1); now exact | every `dens_rel.*` and `dens_td.*` file | up to 2e-3 of the maximum for the sum and 5e-3 for single columns of `dens_rel.*`, 4e-3 for `dens_td.*` |
| #146 | `density_rel`, `norm_tb`: a selection with different bra and ket (`nA lA` not equal to `nB lB`) also took the terms with both states in A or both in B, in the part of the three-body term linear in the correlations | `tbmd_rel` with such a selection: three-body part and its norm, and the printed mean-field norm if only one of bra and ket is given (it was 0); everything else unchanged | the selected term is much smaller than what was added (7Li, `nA=0 nB=1 lB=0`: 0.19 instead of 50 at the maximum) |
| #147 | `tbmd_rel` without three-nucleon states: one file per type of the measured pair instead of one for all pairs or triplet types, other file names; `S`, `T` select the correlated pair in the three-body part; no `qmax` | the sum of the three files is the old one to its printed digits | - |
| #37-#50 (fixed quadrature rules) | radial P and Hankel integrals of `obmd` / `obwd` (adaptive qag replaced by fixed Gauss-Legendre rules) | every `obmd` / `obwd` file | up to 4e-3 of the column maximum (the old qag error), typically 1e-4 |
| #126 | `obmd` / `obwd`: the relative-momentum integral chi was interpolated linearly in the c.m. momentum (steps of 0.1 fm^-1); now it is computed at the integration points | every `obmd` / `obwd` file, including the former reference `regen_tree` | up to 0.5% (4He, small columns), 1% (12C, 48Ca), 2.8% (208Pb) of the maximum of a column, mean field included (4He 0.1%, 40Ca 0.8%, 208Pb 2.7%); norms, radii and kinetic energies unchanged |
| #129 | default `qmax` 10 -> 18: the multipole sum was cut too early | `obmd` and `obwd` of heavy nuclei, including the former reference `regen_tree` | largest change of the total neutron `obmd`, as a fraction of its maximum: 48Ca 1e-4, 108Ag 0.3%, 208Pb 2.5% (protons 1%); mean field at 3 fm^-1 (tiny there) 2% for 16O, 5% for 40Ca. `obwd`: 108Ag 4e-4, 208Pb 0.5%. Radii, norms and kinetic energies do not depend on it |
| #65 | `rms_calc` output format | default table has only the mean-field and LCA3 columns; the 16-column table is `variants=all` (the old default) |
| #148 | `obmd`: new calculation without the sum over multipoles | mean field of `obmd` for heavy nuclei | 208Pb 3e-4 of the maximum (error of `qmax` = 18), 108Ag 6e-7; the correlated columns of 4He, 12C, 48Ca, 108Ag and 208Pb are the same in all printed digits. The reference results need no rerun |
| #149 | `obwd`: new calculation without the sum over multipoles | mean field of `obwd` for heavy nuclei | fraction of the maximum: 208Pb 5e-6 (error of `qmax` = 18), 48Ca and 108Ag 2e-7; correlated columns below 1e-7. Light nuclei: last printed digit. The reference results need no rerun |
| #157 | `density_rel` with a selection of S or T of the measured pair left out terms of the three-body part (interference of states of the correlated pair with opposite parity) | `tbmd_rel_triplets` with `S=` or `T=` (and `tbmd_rel` before #147), not 4He | three-body part of 7Li and 12C (np triplets): 2-12% at k = 0.7 fm^-1, 0.5-6% at 2.5 fm^-1; integrals and norms unchanged. Reference results not affected |
| #213 | nuclei with one proton or one neutron: the placeholder 1 for the norm of the missing pp or nn channel was also added to the radii and kinetic energies | `radius`, `kinenergy`, `charge` radii and `lca.Nucleus.radius/kinenergy` of d, 3H and 3He only (not in the reference results) | mean field, a = 45, b = 25: radius of d 2.26 -> 1.77 fm, of 3H and 3He 2.06 -> 1.80 fm; kinetic energy per nucleon 35.7 -> 15.0 and 21.3 -> 14.4 MeV |

**Fitted oscillator parameters**, hbar omega = a A^(-1/3) - b A^(-2/3) MeV, from `fitcode`. Every table says whether the motion of the centre of mass (c.m.) was removed from the calculated radii: use a, b of a fit with "c.m. removed: yes" together with `cm=yes`, the others without it.

(1) Published method, `fitcode`, **c.m. removed: no** (charge radii of 11 nuclei from 4He to 208Pb; `corr`: with the corrections for the size of the nucleons, r_ch^2 = r_p^2 + 0.769 - 0.116 N/Z + 0.033 fm^2). The `corr` sets before #122 are those of Table 1 of PLB 820, 136526 (2021):

| set | c.m. removed | radius | a | b | before #122 |
|---|---|---|---|---|---|
| `MFfit` | no | mean field | 41.5 +- 0.8 | 15.9 +- 3.3 | 41.3, 15.7 |
| `MFfitcorr` | no | mean field | 40.0 +- 1.0 | 2.7 +- 4.4 | 40.0, 2.8 |
| `hardfit` | no | LCA, hard core | 37.9 +- 0.8 | 15.1 +- 3.2 | 37.8, 14.9 |
| `hardfitcorr` | no | LCA, hard core | 36.7 +- 1.0 | 4.0 +- 4.3 | 36.7, 4.1 |
| `softfit` | no | LCA, VMC | 37.8 +- 0.8 | 12.0 +- 3.3 | 37.7, 11.9 |
| `softfitcorr` | no | LCA, VMC | 36.4 +- 1.0 | -0.4 +- 4.6 | 36.5, 0.0 |

The errors are scaled with sqrt(chi^2/dof) (chi^2/dof ~ 500-800: two parameters do not describe the radii within the experimental errors; largest deviations 9Be -0.25 fm, 4He +0.15 fm). a and b are strongly correlated. The published errors of `softfitcorr` (0.4 and 1.0) were too small: the numerical derivative with respect to b failed at b ~ 0.

(2) `fitcode cm=yes nuclei=all,elements,light,heavy nz=both` and `fitcode cm=yes` (#213), **c.m. removed: yes**. Radii with the corrections for the size of the nucleons; deviation = root mean square of calculated - measured radius. All nuclei have the same weight, except in the row `eleven` (measured errors as weights, as in (1)):

| nuclei | number | c.m. removed | hard core: a | b | deviation [fm] | VMC: a | b | deviation [fm] | mean field: a | b | deviation [fm] |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `all` | 846 | yes | 39.1 +- 0.2 | 18.8 +- 0.7 | 0.060 | 38.9 +- 0.2 | 14.8 +- 0.8 | 0.059 | 42.7 +- 0.2 | 19.1 +- 0.8 | 0.059 |
| `elements` | 80 | yes | 39.2 +- 0.5 | 18.5 +- 2.1 | 0.071 | 38.9 +- 0.5 | 14.4 +- 2.2 | 0.070 | 42.8 +- 0.5 | 18.7 +- 2.4 | 0.070 |
| `light` | 75 | yes | 44.9 +- 1.0 | 36.4 +- 2.7 | 0.090 | 45.7 +- 1.1 | 35.8 +- 3.1 | 0.090 | 50.5 +- 1.2 | 42.3 +- 3.1 | 0.088 |
| `heavy` | 771 | yes | 37.0 +- 0.2 | 7.6 +- 1.0 | 0.049 | 36.8 +- 0.2 | 3.9 +- 1.0 | 0.048 | 40.1 +- 0.2 | 5.2 +- 1.1 | 0.046 |
| `eleven` | 11 | yes | 38.5 +- 0.7 | 13.6 +- 2.9 | 0.088 | 38.2 +- 0.7 | 9.3 +- 3.0 | 0.086 | 42.0 +- 0.8 | 12.9 +- 3.2 | 0.089 |

Use the values of `all`: the most abundant isotopes alone give the same ones, so the long chains of isotopes have no influence. With them the deviation is 0.11 fm for A <= 40 (largest for halo and cluster nuclei: Li, Be, He isotopes) and 0.05 fm for A > 40.
The fit to light nuclei is determined by these exceptional nuclei; the 15 most abundant isotopes with A = 12 to 40 alone give a = 39.0 +- 2.6, b = 18.5 +- 7.8 (hard core), as all nuclei.
The term c (N-Z)/A improves the deviation for all nuclei from 0.060 to 0.059 fm, and c is not a stable number: -0.8 +- 0.1 (`all`), -2.7 +- 0.5 (`elements`), +1.4 +- 0.7 (`light`), -0.2 +- 0.1 MeV (`heavy`; hard core). For the most abundant isotopes N-Z follows from A, so that c is correlated with a and b.

(3) hbar omega [MeV] of these fits (sets with the corrections for the size of the nucleons):

| c.m. removed | - | no | yes | yes | no | yes | yes | yes |
|---|---|---|---|---|---|---|---|---|
| **fit** | default 45, 25 | hard core, `eleven` | hard core, `eleven` | hard core, `all` | VMC, `eleven` | VMC, `eleven` | VMC, `all` | hard core, value that gives the measured radius |
| 4He | 18.4 | 21.5 | 18.9 | 17.2 | 23.1 | 20.4 | 18.6 | 19.7 |
| 9Be | 15.9 | 16.7 | 15.4 | 14.5 | 17.6 | 16.2 | 15.3 | 12.2 |
| 12C | 14.9 | 15.3 | 14.2 | 13.5 | 16.0 | 14.9 | 14.2 | 14.2 |
| 16O | 13.9 | 13.9 | 13.1 | 12.6 | 14.5 | 13.7 | 13.1 | 12.2 |
| 27Al | 12.2 | 11.8 | 11.3 | 11.0 | 12.2 | 11.7 | 11.3 | 11.5 |
| 40Ca | 11.0 | 10.4 | 10.1 | 9.8 | 10.7 | 10.4 | 10.1 | 9.7 |
| 48Ca | 10.5 | 9.8 | 9.6 | 9.3 | 10.0 | 9.8 | 9.6 | 9.7 |
| 56Fe | 10.1 | 9.3 | 9.1 | 8.9 | 9.5 | 9.4 | 9.2 | 9.3 |
| 109Ag | 8.3 | 7.5 | 7.5 | 7.4 | 7.6 | 7.6 | 7.5 | 7.5 |
| 197Au | 7.0 | 6.2 | 6.2 | 6.2 | 6.3 | 6.3 | 6.2 | 6.2 |
| 208Pb | 6.9 | 6.1 | 6.1 | 6.1 | 6.2 | 6.2 | 6.1 | 6.1 |

Not affected: the pp, nn, np and all-nucleon `obmd` channels (up to the quadrature difference above), the norms, the kinetic energy, and any nucleus with N = Z
for the rms radii. Wigner and rms results of N != Z nuclei (e.g. 9Be, 27Al, 48Ca, 56Fe) should be re-run with the current code.

### Reference results (35 nuclei, hard-core and VMC central correlation, a = 45, b = 25)

`tools/regenerate/regenerate.py` computed norms, radii, kinetic energy, `obmd`, `obwd` and the two-body distributions `tbmd_td` (n2(k, P)) and `tbmd_rel` (n2(k)), both with the columns per correlation function, of 35 nuclei (4He to 208Pb)
with all correlations, for both central correlation functions, on 2026-12-23 with commit `0ae67ed` (#152). For 4He, 12C, 40Ca, 48Ca and 208Pb there is also n2(k, P, theta) at 0, 30, 60 and 90 degrees (step `tbmd_angles`; k and P up to 4.9 fm^-1 in steps of 0.1).
All 70 runs finished. The output is in the archive described next (series `regen_tree_2026-12-23`).

**The archive of all results:** the folder `lca_reference` with one zip file per series (1.9 GB, 38010 results; a series above 250 MB is divided, `<series>.1.zip` ...; not part of the repository. The paths `~/Calculations/...` and `~/Git/LCA_runs/...` in this section are those on the computer of the maintainer, where the archive is in `~/Calculations/Momdistr/`) has the results of this and all later series below (Woods-Saxon, density, split by shells, S and T, angles, selections, scan of hbar omega, spectral functions),
in one tree `<nucleus>/<settings>/<file>` (no path occurs twice, so that all zip files can be unpacked into the same folder), with a `README.txt`, the files and code version (`_index/`), logs and run scripts. Nearly everything can be calculated again quickly; the archive is there to look up or plot values without doing so.
The folders of the series (`regen_tree_2026-12-23`, `regen_tree_ws_2026-12-24`, `regen_tree_extra_2026-12-24` and those of `~/Git/LCA_runs/`) were deleted on 2026-12-26, after a comparison of every file with the archive; their names are used below for the series, and `_index/<series>.csv` in each zip file lists its files. The checksums are in `SHA256SUMS`. Until #217 the archive was a single file, `lca_reference.zip`.
`tools/regenerate/archive.py` works on it (any zip program opens it too):

```
archive.py list lca_reference                                   # overview: zip files, quantities, settings, number of nuclei
archive.py list lca_reference "Ca48/*ws/obmd.*"                 # files that match
archive.py get  lca_reference out "C12/hardcore_all_a45_b25/*"  # extract; python/lca/io.py reads the files
archive.py add  lca_reference <directory of a series>           # add results as a new zip file; what is there already is left out
archive.py check lca_reference                                  # read everything, compare the checksums
```

`add` never changes a zip file that exists, so a synchronisation program only has to copy the new one. It stops without a change if a file that is there already has other numbers (tolerance 1e-9 of the column maximum): results of a changed code need a new archive.

**The files in `lca_reference` are the reference results.** Older sets are not in it (their numbers differ) and are kept as folders (`--protect` of `regenerate.py`): `~/Calculations/Momdistr/regen_tree_q18` (the former reference, 2026-12-22, commit `2b430cb`, one-body quantities only),
`~/Calculations/Momdistr/regen_tree` (commit `abb9179`, before #126 and with `qmax` = 10) and the files in `~/Calculations/Momdistr/results`. Do not use the last two for comparisons or plots without checking the table above.

Checks of the new files, all 35 nuclei and both central correlations:

- one-body quantities against `regen_tree_q18`: radii and kinetic energies identical; largest difference, as a fraction of the maximum of the file, 4e-4 for `obmd` (one unit of the last printed digit, 208Pb) and 5e-6 for `obwd`. The tests of accuracy below, made with `regen_tree_q18`, hold for the new files too, up to these differences;
- the mean-field integrals of `tbmd_td` and `tbmd_rel` are the numbers of pp, nn and np pairs, and the integrals of all parts divided by the number of pairs give the pair norm to 4e-9;
- n2(k, P) integrated over P (trapezoidal rule on the grid of the file) gives n2(k) to 2e-4 of the maximum.

Accuracy of `obmd`: largest deviation from an independent calculation (`test_obmd_shape`, manual, section "Closed expressions for filled shells"), as a fraction of the maximum of the column, for 4He and 16O:

| compared | columns | before #126 | since #126 |
|---|---|---|---|
| calculated values | mean field | 4.5e-3 | 6e-7 (1e-11 since #129) |
| calculated values | correlated | 3.4e-3 (small VMC central column: 8.5e-3) | 3e-8 |
| files | mean field | 3.8e-3 | 2e-4 |
| files | correlated | 3.4e-3 (small VMC central column: 6.1e-3) | 4e-4 |

Both are compared with the same formulas. *Calculated values* are the pp and np distributions in memory, at full precision and before the division by the norm: this tests the calculation. *Files* are the
all-nucleon output files, divided by the norms and rounded to 4 digits: this is the accuracy of what you use, now set by the rounding. Before #126 the error came from a linear interpolation in the c.m. momentum.

Checks of the one-body files (`regen_tree_q18`), all 35 nuclei and both central correlations:

- the shape of the mean-field `obmd` (p, n) equals the closed-form oscillator result to 4e-4 of the maximum (208Pb neutrons: 2e-4, was 1.7e-2 with `qmax` = 10);
- the r integral of the Wigner distribution (all nucleons) reproduces the `obmd` file to 5e-4 of the maximum in shape and 0.4% in size (r grid up to 2.5 A^(1/3) fm);
- the radii and kinetic energies are identical to those of `regen_tree`; the mean-field radii (p, n, all) equal the closed-form values to 5e-10 fm.

Largest change from `regen_tree` to `regen_tree_q18`, as a fraction of the maximum of the total (interpolation, #126, and `qmax`, #129, together):

| nuclei | `obmd` mean field | `obmd` correlated | `obmd` total | `obwd` mean field | `obwd` correlated | `obwd` total |
|---|---|---|---|---|---|---|
| A <= 63 | 8e-3 | 7e-4 | 8e-3 | 2e-2 | 3e-3 | 1e-2 |
| A = 84-142 | 1e-2 | 1e-3 | 2e-2 | 2e-2 | 6e-3 | 1e-2 |
| A >= 184 | 4e-2 | 4e-3 | 4e-2 | 3e-2 | 7e-3 | 3e-2 |

The central-tensor and tensor-spin-isospin columns of `obmd` must vanish at k = 0; for A >= 184 the files of `regen_tree` have a spurious value there (208Pb: -1.5e-3 and -2.8e-3), in `regen_tree_q18` it is 1e-16 and in the present reference at most 2e-14 (rounding).

Wall times in seconds of the VMC runs (with the code of that time; `obwd` is 4 to 6 times faster since #168 and again 2 to 3 times since #173, the two-body distributions together 2 to 3 times since #171) with 4 threads at low priority, and the peak memory of the process:

| nucleus | setup, norms, radii, kin. energy | `obmd` | `obwd` | `tbmd_td` | `tbmd_rel` | total | peak MB |
|---|---|---|---|---|---|---|---|
| 4He | 0.0 | 0.0 | 0.1 | 0.2 | 0.0 | 0.3 | 23 |
| 12C | 0.0 | 0.0 | 0.4 | 0.3 | 0.1 | 0.8 | 23 |
| 16O | 0.0 | 0.0 | 0.3 | 0.3 | 0.1 | 0.8 | 23 |
| 27Al | 0.0 | 0.0 | 1.1 | 0.6 | 0.2 | 1.9 | 42 |
| 40Ca | 0.0 | 0.0 | 1.2 | 0.6 | 0.3 | 2.1 | 44 |
| 48Ca | 0.0 | 0.1 | 3.1 | 1.2 | 0.8 | 5.3 | 97 |
| 56Fe | 0.1 | 0.1 | 4.4 | 1.9 | 1.2 | 7.8 | 100 |
| 84Kr | 0.4 | 0.3 | 11.5 | 4.4 | 3.2 | 19.9 | 244 |
| 108Ag | 0.7 | 0.4 | 10.1 | 5.7 | 4.7 | 21.6 | 257 |
| 124Xe | 0.7 | 0.4 | 12.6 | 7.2 | 7.2 | 28.2 | 264 |
| 132Xe | 1.5 | 0.9 | 25.8 | 16.0 | 20.6 | 64.8 | 361 |
| 184W | 2.3 | 1.2 | 28.1 | 43.0 | 49.6 | 124.2 | 414 |
| 196Pt | 3.1 | 1.8 | 65.6 | 158.7 | 202.0 | 431.3 | 585 |
| 208Pb | 3.1 | 1.8 | 63.8 | 157.0 | 198.6 | 424.4 | 582 |
| all 35 | 27 | 16 | 501 | 927 | 1143 | 2615 | 592 |

197Au, 200Hg and 202Hg take as long as 208Pb. A complete set of 35 nuclei took 44 min (VMC) and 48 min (hard core; other jobs ran on the machine for part of it), 79% of it the two-body distributions; the one-body part took 9 min (1 h 22 min in `regen_tree_q18`, before #148 and #149).
The step `tbmd_angles` takes a second at most up to 48Ca and 44 s for 208Pb (0.4 GB).

### Woods-Saxon mean field and further quantities (2026-12-24)

Two more series in `lca_reference`, with the same nuclei, correlations, `a` and `b` as the reference results:

- `regen_tree_ws_2026-12-24` (471 MB unpacked): the quantities of the reference results with `meanfield=ws`, all 35 nuclei, hard-core and VMC (directories `<name>/<central>_all_a45_b25_ws`);
- `regen_tree_extra_2026-12-24` (2.0 GB unpacked): `obdens`, `obmd shells=pairs` and `tbmd_td mS=each mT=each terms=yes relative=yes`, with both mean fields; with Woods-Saxon also n2(k, P, theta) at 0, 30, 60 and 90 degrees (oscillator: only the five nuclei in the reference results).
  Not there: all Woods-Saxon files of 197Au, 200Hg and 202Hg, and S, T of the measured pair for 196Pt with Woods-Saxon (stopped by the watchdog at 7.5 GB, before #179); these are in the series of 2026-12-25 and 2026-12-26 below.

Commit `adfffac` (#176), except the hard-core Woods-Saxon results of 4He to 84Kr and the one-body ones of 86Kr (commit `196fdd4`, #169). Checks, all files that exist:

- `obmd` written by both series, and by the reference results for the oscillator: the total columns are identical, also between the versions of the code;
- integral of r^2 rho(r) = A to 8e-5, rms radius from rho(r) = the one in `radius.dat` to 7e-5 fm (all, p, n);
- two-body: integrals of the parts divided by the number of pairs = pair norm to 4e-9; n2(k, P) integrated over P = n2(k) to 2e-4 of the maximum; the four S, T of the measured pair add up to the total n2(k) to 8e-6 of the maximum.

Oscillator / Woods-Saxon (LCA values; skin = r_n - r_p; tail = part of int k^2 n(k) dk between 2 and 4.9 fm^-1). Radii, skin and tail for the hard core:

| nucleus | r [fm] | r_p [fm] | skin [fm] | T/A hard core [MeV] | T/A VMC [MeV] | tail |
|---|---|---|---|---|---|---|
| 4He | 1.766 / 1.759 | 1.766 / 1.763 | 0.000 / -0.007 | 27.76 / 29.09 | 23.20 / 24.03 | 0.0560 / 0.0611 |
| 9Be | 2.214 / 2.271 | 2.181 / 2.127 | +0.059 / +0.253 | 30.46 / 30.15 | 26.33 / 25.88 | 0.0582 / 0.0591 |
| 11Be | 2.304 / 2.433 | 2.223 / 2.103 | +0.127 / +0.500 | 30.64 / 29.21 | 26.44 / 25.08 | 0.0582 / 0.0567 |
| 12C | 2.342 / 2.289 | 2.342 / 2.303 | 0.000 / -0.028 | 31.51 / 33.39 | 27.18 / 28.75 | 0.0629 / 0.0677 |
| 16O | 2.457 / 2.402 | 2.457 / 2.419 | 0.000 / -0.034 | 32.06 / 33.80 | 27.53 / 29.03 | 0.0657 / 0.0696 |
| 40Ca | 3.173 / 3.110 | 3.173 / 3.143 | 0.000 / -0.068 | 33.92 / 35.48 | 29.35 / 30.78 | 0.0699 / 0.0729 |
| 48Ca | 3.397 / 3.353 | 3.269 / 3.179 | +0.217 / +0.292 | 33.94 / 35.19 | 29.47 / 30.60 | 0.0686 / 0.0710 |
| 56Fe | 3.558 / 3.505 | 3.521 / 3.469 | +0.070 / +0.067 | 34.40 / 35.87 | 29.92 / 31.26 | 0.0701 / 0.0730 |
| 108Ag | 4.335 / 4.315 | 4.239 / 4.241 | +0.168 / +0.132 | 35.06 / 36.25 | 30.49 / 31.58 | 0.0716 / 0.0741 |
| 184W | 5.068 / 5.117 | 4.895 / 4.988 | +0.285 / +0.214 | 35.72 / 36.11 | 31.05 / 31.45 | 0.0726 / 0.0734 |
| 208Pb | 5.309 / 5.381 | 5.110 / 5.247 | +0.323 / +0.219 | 35.67 / 36.07 | 31.04 / 31.43 | 0.0723 / 0.0732 |

- Woods-Saxon radii are smaller for most nuclei up to A ~ 100 and larger for the heaviest ones. The largest changes are those of weakly bound neutrons (11Be: radius +6%, skin 0.13 -> 0.50 fm). N = Z nuclei get a negative skin from the Coulomb potential.
- The kinetic energy is 1-6% higher, except for 9Be, 10Be and 11Be (down to -5%).
- n(k): the largest change is at 1.5 fm^-1, between the mean-field and the correlated part (+28% for 56Ni, -7% for 208Pb; hard core). Above 2.5 fm^-1 the ratio is almost constant for a nucleus: 1.01 for A >= 184, 1.05-1.09 for 12C (VMC up to 1.12).
- The fractions of the pairs with given S, T of the measured pair hardly depend on the mean field (at most 0.004, 4He).

Wall times in seconds (VMC, 4 threads, low priority) and peak memory. "S, T" = all four S, T of the measured pair with both two-body distributions:

| nucleus | setup, norms, radii, kin. energy | `obmd` | `obwd` | two-body | `obdens` | angles | `shells=pairs` | S, T | S, T oscillator | peak MB without S, T | peak MB S, T |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4He | 0.0 | 0.6 | 1.3 | 0.7 | 0.2 | 0.4 | 0.9 | 2.1 | 0.5 | 92 | 233 |
| 12C | 0.2 | 0.9 | 3.3 | 1.7 | 0.4 | 1.2 | 1.3 | 6.1 | 0.7 | 190 | 635 |
| 16O | 0.3 | 0.8 | 2.5 | 1.4 | 0.4 | 1.4 | 1.7 | 6.7 | 0.6 | 246 | 670 |
| 27Al | 0.4 | 1.1 | 6.3 | 4.0 | 0.7 | 2.7 | 2.6 | 21.2 | 0.9 | 730 | 1429 |
| 40Ca | 0.6 | 1.1 | 5.2 | 4.0 | 0.8 | 3.3 | 3.7 | 30.2 | 1.0 | 716 | 1414 |
| 48Ca | 1.2 | 1.9 | 13.3 | 7.9 | 1.3 | 7.6 | 6.8 | 76.5 | 1.9 | 1177 | 2526 |
| 56Fe | 1.0 | 1.6 | 11.6 | 13.3 | 1.9 | 13.3 | 6.3 | 162.1 | 2.2 | 1432 | 2858 |
| 84Kr | 2.3 | 2.6 | 19.0 | 15.2 | 3.7 | 14.7 | 8.7 | 153.5 | 5.7 | 973 | 1771 |
| 108Ag | 3.3 | 3.3 | 25.8 | 24.2 | 4.2 | 23.1 | 10.0 | 238.9 | 8.2 | 1130 | 1839 |
| 124Xe | 5.2 | 4.1 | 28.2 | 24.0 | 5.1 | 24.0 | 13.5 | 265.0 | 8.5 | 1262 | 1969 |
| 132Xe | 7.1 | 4.9 | 38.6 | 60.2 | 8.1 | 61.4 | 19.2 | 769.9 | 25.2 | 1665 | 3615 |
| 184W | 10.5 | 5.2 | 65.5 | 106.5 | 13.2 | 111.0 | 35.0 | 1302.6 | 41.0 | 2294 | 4072 |
| 196Pt | 16.5 | 6.9 | 76.9 | 268.0 | 19.9 | 262.0 | 56.8 | - | 117.7 | 3131 | > 7500 |
| 208Pb | 17.8 | 8.8 | 108.8 | 228.1 | 19.7 | 229.4 | 63.5 | 2780.6 | 75.9 | 3587 | 6593 |

The column S, T is from before #179. Since then, with the same results: 48Ca 43 s and 1.6 GB, 108Ag 95 s and 1.3 GB, 208Pb 25 minutes and 4.0 GB, 196Pt 44 minutes and 4.2 GB (the last two while other jobs were running).

The Woods-Saxon series took 48 minutes for the 35 nuclei with VMC, the S, T of the measured pair 2 h 21 min (31 nuclei and the part of 196Pt before it was stopped); the oscillator S, T of all 35 nuclei took 12 minutes.

### Oscillator parameter scan, angles, selected pairs and heavy nuclei (2026-12-25)

Four series, kept in `lca_reference` (see above; the folders in `~/Git/LCA_runs/` that are named in this section were deleted after that), hard-core and VMC. The last three: a = 45, b = 25, commit `19c6c12` (#179); the scan: commit `b8a0309` (#180).

| directory | content |
|---|---|
| `scan_hbaromega_2026-12-25` (253 MB) | radii, kinetic energy, `obmd`, density and charge density of all 35 nuclei, oscillator, with `a` and `b` both multiplied by 0.85, 0.9, 0.95, 1, 1.05, 1.1 (hbar omega scales with them), with and without `cm=yes`: 840 runs, 47 minutes |
| `angles_2026-12-25` (184 MB) | `tbmd_td` at 0, 30, 60 and 90 degrees, oscillator, the 30 nuclei that are not in the reference results; 16 s for the heaviest |
| `selection_s00_2026-12-25` (598 MB) | `obmd`, `tbmd_td`, `tbmd_rel` of all 35 nuclei, oscillator, from correlated pairs with n = 0, l = 0 before the correlation operator: `nA0_lA0_nB0_lB0` (bra and ket) and `nA0_lA0` (one of them, with the interference). Norms are those of all states |
| `ws_spin_isospin_2026-12-25` (134 MB) | S and T of the measured pair (`mS=each mT=each relative=yes`) with the Woods-Saxon mean field for 196Pt, 197Au, 200Hg, 202Hg (and 208Pb with VMC, as a check): completes `regen_tree_extra_2026-12-24` for this quantity. 27 to 44 minutes and at most 4.2 GB per run |

Checks: every run ended without error and all values are finite. The four S, T add up to the total of `regen_tree_ws_2026-12-24` to 5e-6 of the maximum (n2(k) and n2(k, P), pp, nn, np); a repeated angle run of 12C equals the reference.

**Change of hbar omega that gives the measured charge radius**, motion of the centre of mass removed (interpolated in the scan; the radius includes the nucleon form factors and the Darwin-Foldy term; `<` and `>`: outside of the scan), and the charge radius with the standard parameters:

| nucleus | measured [fm] | hard core [fm] | VMC [fm] | change, hard core | change, VMC |
|---|---|---|---|---|---|
| 4He | 1.675 | 1.714 | 1.767 | +6.0% | > +10% |
| 9Be | 2.519 | 2.226 | 2.283 | < -15% | < -15% |
| 12C | 2.470 | 2.408 | 2.464 | -5.3% | -0.6% |
| 16O | 2.699 | 2.534 | 2.589 | -12.2% | -8.7% |
| 27Al | 3.061 | 2.971 | 3.020 | -5.8% | -2.8% |
| 40Ca | 3.478 | 3.255 | 3.307 | -12.1% | -9.8% |
| 48Ca | 3.477 | 3.344 | 3.388 | -7.3% | -5.1% |
| 56Fe | 3.738 | 3.596 | 3.642 | -7.2% | -5.1% |
| 108Ag | 4.564 | 4.304 | 4.345 | -10.6% | -9.1% |
| 197Au | 5.437 | 5.077 | 5.118 | -12.1% | -10.9% |
| 208Pb | 5.501 | 5.165 | 5.203 | -11.2% | -10.2% |

**Sensitivity to hbar omega** (values for -10 / 0 / +10%, centre of mass removed; tail = part of int k^2 n(k) dk above 2 fm^-1, on the default grid up to 4.9 fm^-1):

| nucleus | T/A hard core [MeV] | T/A VMC [MeV] | tail hard core [%] | tail VMC [%] |
|---|---|---|---|---|
| 4He | 21.79 / 24.30 / 26.79 | 17.70 / 19.75 / 21.78 | 4.92 / 5.50 / 6.08 | 4.37 / 4.94 / 5.52 |
| 12C | 27.45 / 30.58 / 33.68 | 23.49 / 26.25 / 29.00 | 5.59 / 6.25 / 6.92 | 5.22 / 5.94 / 6.69 |
| 40Ca | 30.40 / 33.71 / 36.96 | 26.15 / 29.14 / 32.11 | 6.32 / 6.98 / 7.63 | 5.96 / 6.71 / 7.47 |
| 208Pb | 32.21 / 35.64 / 39.00 | 27.90 / 31.02 / 34.11 | 6.57 / 7.22 / 7.85 | 6.17 / 6.90 / 7.62 |

For 10% in hbar omega T/A changes by 9 to 10% and the tail by 9 to 13%. The parameters that reproduce the charge radii of A >= 12 therefore lower both by roughly the change of hbar omega in the table above.

**Part of the high-momentum tail (k > 2 fm^-1) from pairs with n = 0, l = 0** (bra and ket, hard core):

| | 4He | 12C | 16O | 40Ca | 48Ca | 56Fe | 108Ag | 208Pb |
|---|---|---|---|---|---|---|---|---|
| `obmd` | 1.00 | 0.88 | 0.87 | 0.73 | 0.70 | 0.67 | 0.57 | 0.47 |
| n2(k), np | 1.00 | 0.89 | 0.87 | 0.72 | 0.69 | 0.66 | 0.56 | 0.46 |
| n2(k), pp | 1.00 | 0.88 | 0.86 | 0.72 | 0.71 | 0.67 | 0.57 | 0.48 |

So these pairs alone give most of the tail of light nuclei, but only half of it for 208Pb. With VMC the parts in `obmd` are 0.03 to 0.04 smaller (A >= 12), those in n2(k) 0.01 to 0.02. Selecting only one of bra and ket gives nearly the same.

**The same tail by n and l of the correlated pair** (`obmd`, all 35 nuclei, oscillator mean field; series `selection_l0_2026-12-26`, 70 MB, 770 runs in 3 minutes, commit `b8a0309`). Parts of int k^2 n(k) dk between 2 and 4.9 fm^-1, all protons and neutrons, the same selection in bra and ket. The columns l = 0, 1, 2 contain all n and the interference between different n (`lA= lB=`), the columns n l one n only (`nA= lA= nB= lB=`):

| nucleus | l = 0 | l = 1 | l = 2 | 0 0 | 1 0 | 2 0 | 3 0 | 4 0 | l = 0, VMC | 0 0, VMC | l = 0, WS | 0 0, WS | l = 0, WS, VMC |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 4He | 1.000 | 0 | 0 | 1.000 | 0 | 0 | 0 | 0 | 1.000 | 1.000 | 0.990 | 0.906 | 0.991 |
| 9Be | 0.937 | 0.055 | 0.010 | 0.907 | 0.031 | 0 | 0 | 0 | 0.902 | 0.874 | 0.928 | 0.884 | 0.892 |
| 12C | 0.930 | 0.058 | 0.014 | 0.878 | 0.053 | 0 | 0 | 0 | 0.889 | 0.842 | 0.921 | 0.800 | 0.877 |
| 16O | 0.938 | 0.054 | 0.011 | 0.867 | 0.073 | 0 | 0 | 0 | 0.899 | 0.831 | 0.934 | 0.801 | 0.890 |
| 27Al | 0.912 | 0.070 | 0.020 | 0.776 | 0.136 | 0.004 | 0 | 0 | 0.863 | 0.738 | 0.911 | 0.726 | 0.861 |
| 40Ca | 0.911 | 0.072 | 0.019 | 0.730 | 0.169 | 0.015 | 0 | 0 | 0.861 | 0.692 | 0.911 | 0.683 | 0.859 |
| 48Ca | 0.902 | 0.078 | 0.022 | 0.697 | 0.189 | 0.020 | 0 | 0 | 0.850 | 0.660 | 0.902 | 0.659 | 0.849 |
| 56Fe | 0.898 | 0.079 | 0.024 | 0.668 | 0.203 | 0.029 | 0 | 0 | 0.844 | 0.632 | 0.897 | 0.627 | 0.844 |
| 108Ag | 0.891 | 0.083 | 0.026 | 0.572 | 0.245 | 0.069 | 0.009 | 0 | 0.836 | 0.541 | 0.891 | 0.538 | 0.837 |
| 132Xe | 0.886 | 0.087 | 0.027 | 0.540 | 0.252 | 0.083 | 0.015 | 0 | 0.829 | 0.510 | 0.887 | 0.513 | 0.832 |
| 184W | 0.881 | 0.091 | 0.029 | 0.490 | 0.253 | 0.103 | 0.031 | 0.005 | 0.822 | 0.462 | 0.883 | 0.476 | 0.827 |
| 208Pb | 0.879 | 0.091 | 0.029 | 0.473 | 0.258 | 0.110 | 0.034 | 0.006 | 0.820 | 0.446 | 0.882 | 0.458 | 0.826 |

The part of n = 0, l = 0 falls with A because pairs with l = 0 and n > 0 take over: all l = 0 pairs together give 0.88 to 0.94 of the tail for every nucleus above 4He (VMC 0.82 to 0.91). Interference between different n is at most 0.004; l >= 3 and the interference between different l together at most 0.003. This agrees with Fig. 7 of arXiv:1405.3814 (4He, 9Be, 16O, 27Al, 48Ca, 108Ag: n = 0, l = 0 dominates above 2 fm^-1, l = 0 with n > 0 gains with A), which gives no numbers. Checks: the runs without selection equal the reference results and those with n = 0, l = 0 the series above, in all printed digits.

**With the Woods-Saxon mean field** (the last three columns; series `selection_l0_ws_2026-12-26`, l = 0, 1, 2 and n = 0 to 4 with l = 0, 560 runs in 34 minutes, commit `b8a0309`, the totals are those of `regen_tree_ws_2026-12-24`) the pairs with l = 0 give the same part of the tail: 0.88 to 0.93 above 4He (VMC 0.83 to 0.89). The difference from the oscillator is at most 0.017 (8Be) and below 0.01 for all nuclei above 12C. The part of n = 0, l = 0 changes more: it is smaller than with the oscillator (except for 11Be, 0.01 larger), by up to 0.08 for light nuclei above 4He and 0.01 to 0.02 for A > 180. n has less meaning here: n and l are those of oscillator states, a Woods-Saxon pair is a mixture of several n, and the interference between them (l = 0 minus the sum over n) is up to 0.07 of the tail above 4He, against at most 0.004 with the oscillator. So the statement on l = 0 does not depend on the mean field, the one on n does. The tail itself changes by -3% (11Be) to +9%.

**Woods-Saxon, 197Au, 200Hg, 202Hg** (series `ws_heavy_2026-12-26`, 47 MB, commit `19c6c12`): `obdens`, `obmd shells=pairs` and n2(k, P, theta) at four angles, hard-core and VMC. With `ws_spin_isospin_2026-12-25` this completes `regen_tree_extra_2026-12-24`: every quantity now exists for all 35 nuclei with both mean fields. Four to six minutes per nucleus and correlation function. Checks: `obmd` equals `regen_tree_ws_2026-12-24` in all digits, the integral of r^2 rho(r) is A to 4e-5, and the radii from rho(r) equal those in `radius.dat` to 6e-5 fm.

**Fitted Woods-Saxon potential** (series `regen_wsfit_2026-12-29`, 0.64 GB, commit `c02ec6e`; `obmd` and `spectral` of 108Ag `75db7e3`, #256; 171 MB in the archive, added on 2026-12-29): `meanfield=wsfit` with `cm=yes`, hard-core and VMC, for 22 nuclei: those of the usual list from 8Be to 63Cu, 108Ag and 208Pb (no 4He, for which `wsfit` is not meant). Radii, kinetic energy, `obmd`, `obwd`, `obdens` with the charge density, `tbmd_td`, `tbmd_rel` and `spectral` (without the tables for event generators, energies of the holes as for every mean field: shifted eigenvalues of `ws`). 1 h 45 min with 4 threads, of which 208Pb takes 55 min (`spectral` 19 min per correlation function).
Checks: all values are finite, the integral of r^2 rho(r) is A to 7e-5, the radii from rho(r) equal those in `radius.dat` to 6e-5 fm, the spectral function summed over E equals `obmd` below 2 fm^-1 to 2e-4 of the maximum (4e-4 for 108Ag).

Charge radius, average charge density in a sphere of 1 fm around the centre relative to the measured one (two values: two analyses of the data) and kinetic energy per nucleon in MeV, all without the motion of the centre of mass:

| nucleus | measured r_ch [fm] | hard core: r_ch | rho/measured, r < 1 fm | T IPM, LCA | VMC: r_ch | rho/measured, r < 1 fm | T IPM, LCA |
|---|---|---|---|---|---|---|---|
| 8Be | - | 2.329 | - | 13.1, 25.8 | 2.331 | - | 13.8, 23.3 |
| 9Be | 2.519 | 2.329 | - | 12.7, 25.0 | 2.326 | - | 13.4, 22.6 |
| 10Be | 2.355 | 2.326 | - | 12.8, 25.1 | 2.322 | - | 13.4, 22.6 |
| 10B | 2.4277 | 2.441 | - | 13.7, 27.1 | 2.440 | - | 14.4, 24.4 |
| 11Be | 2.463 | 2.335 | - | 12.5, 24.5 | 2.328 | - | 13.1, 22.0 |
| 11B | 2.406 | 2.439 | - | 13.3, 26.5 | 2.435 | - | 13.9, 23.8 |
| 12C | 2.4702 | 2.527 | 0.98, 0.99 | 13.9, 28.1 | 2.525 | 0.96 | 14.6, 25.2 |
| 16O | 2.6991 | 2.674 | 1.04, 1.03 | 13.6, 28.6 | 2.669 | 1.03, 1.02 | 14.3, 25.6 |
| 18O | 2.7726 | 2.675 | - | 13.9, 28.3 | 2.665 | - | 14.5, 25.3 |
| 20Ne | 3.0055 | 2.881 | - | 14.7, 29.6 | 2.873 | - | 15.4, 26.5 |
| 27Al | 3.061 | 3.100 | 0.77 | 15.3, 30.4 | 3.089 | 0.81 | 15.9, 27.2 |
| 40Ar | 3.4274 | 3.350 | 1.28 | 15.4, 31.1 | 3.342 | 1.31 | 15.9, 27.8 |
| 40Ca | 3.4776 | 3.429 | 1.15, 1.17 | 15.3, 31.4 | 3.422 | 1.18, 1.19 | 15.7, 27.9 |
| 48Ca | 3.4771 | 3.462 | 1.14, 1.15 | 15.8, 31.4 | 3.448 | 1.20 | 16.2, 27.9 |
| 52Cr | 3.6452 | 3.661 | 1.04 | 16.1, 32.1 | 3.649 | 1.10 | 16.6, 28.5 |
| 54Fe | 3.6933 | 3.750 | 1.01 | 16.2, 32.2 | 3.738 | 1.07 | 16.6, 28.6 |
| 56Fe | 3.7377 | 3.752 | 1.04 | 16.2, 32.2 | 3.742 | 1.09 | 16.6, 28.6 |
| 56Ni | - | 3.831 | - | 16.3, 32.4 | 3.820 | - | 16.7, 28.8 |
| 58Ni | 3.7757 | 3.833 | 0.98 | 16.2, 32.4 | 3.823 | 1.02 | 16.7, 28.7 |
| 63Cu | 3.8823 | 3.875 | 1.02 | 16.2, 32.4 | 3.868 | 1.06 | 16.6, 28.8 |
| 108Ag | - | 4.515 | - | 16.7, 33.2 | 4.508 | - | 17.0, 29.3 |
| 208Pb | 5.5012 | 5.497 | 1.13, 1.10 | 17.2, 33.8 | 5.501 | 1.14, 1.11 | 17.4, 29.6 |

From 12C on the charge radii are within 2.3% of the data, except those of 18O (-4%), 20Ne (-4%) and 40Ar (-2.5%). 9Be and 11Be are 5 to 8% too small: spherical j shells of one potential contain neither the clusters of 9Be nor the halo of 11Be, and none of these nuclei is in the fit.

**Spectral functions** (series `spectral_v3`, 2.0 GB, commit `b514941`; 316 MB in the archive, added on 2026-12-28): P(p, E) of protons and neutrons (`spectral.p.dat`, `spectral.n.dat`) for all 35 nuclei, hard-core and VMC, each for three settings: the oscillator mean field with the motion of the centre of mass, the same without it (`cm=yes`), and Woods-Saxon functions (with the motion). a = 45, b = 25, default grid (p up to 4.9 fm^-1, E from 0 to 600 MeV in bins of 1 MeV), default energies of the shells (shifted Woods-Saxon eigenvalues, see "Spectral function" in section 2), no tables for event generators (`--pke no`).
All 210 runs finished, in 4 h 3 min.

Part of the nucleons in the two-hole part, and mean removal energy of all nucleons and of the two-hole part (up to 600 MeV and 4.9 fm^-1), hard core. "c.o.m. included": the motion of the centre of mass is still in the result, "c.o.m. removed": `cm=yes`:

| nucleus | | two holes, c.o.m. included | c.o.m. removed | Woods-Saxon, c.o.m. included | mean E (MeV): all / two holes, c.o.m. included | c.o.m. removed | Woods-Saxon, c.o.m. included |
|---|---|---|---|---|---|---|---|
| 4He | p | 7.3% | 7.0% | 7.5% | 34.1 / 168 | 33.3 / 161 | 34.8 / 172 |
| 4He | n | 7.3% | 7.0% | 7.6% | 34.9 / 168 | 34.2 / 161 | 35.7 / 172 |
| 12C | p | 8.4% | 8.4% | 8.8% | 41.7 / 208 | 40.4 / 204 | 42.7 / 211 |
| 12C | n | 8.4% | 8.4% | 8.8% | 44.1 / 209 | 42.8 / 205 | 45.2 / 212 |
| 16O | p | 9.0% | 9.0% | 9.4% | 41.0 / 207 | 40.0 / 204 | 41.8 / 209 |
| 16O | n | 9.0% | 9.0% | 9.4% | 44.3 / 208 | 43.2 / 205 | 45.2 / 211 |
| 40Ca | p | 9.9% | 9.9% | 10.2% | 40.6 / 209 | 40.0 / 207 | 41.2 / 209 |
| 40Ca | n | 9.9% | 9.9% | 10.3% | 47.6 / 211 | 47.0 / 210 | 48.4 / 213 |
| 48Ca | p | 11.0% | 11.0% | 11.3% | 49.0 / 211 | 48.5 / 210 | 49.7 / 212 |
| 48Ca | n | 8.8% | 8.8% | 9.0% | 41.4 / 214 | 40.9 / 213 | 41.7 / 215 |
| 56Fe | p | 10.4% | 10.4% | 10.8% | 45.0 / 213 | 44.6 / 212 | 45.6 / 213 |
| 56Fe | n | 9.5% | 9.5% | 9.8% | 47.0 / 216 | 46.5 / 215 | 47.6 / 217 |
| 108Ag | p | 11.3% | 11.3% | 11.6% | 42.2 / 205 | 41.9 / 204 | 42.5 / 204 |
| 108Ag | n | 9.6% | 9.6% | 9.8% | 42.8 / 209 | 42.5 / 208 | 43.1 / 209 |
| 208Pb | p | 12.2% | 12.2% | 12.3% | 45.0 / 203 | 44.8 / 203 | 44.7 / 202 |
| 208Pb | n | 9.3% | 9.3% | 9.5% | 41.5 / 209 | 41.3 / 208 | 41.4 / 208 |


- **VMC:** the two-hole part is the same to 5% (relative), its mean energy is 22 to 28 MeV lower and the mean energy of all nucleons 2 to 3 MeV lower.
- **Motion of the centre of mass:** without it the mean removal energy is lower, by 1.7 MeV for 8Be, 1.3 MeV for 12C, 0.5 MeV for 48Ca and 0.1 to 0.2 MeV for 208Pb. The two-hole part decreases by 3 to 4% for 4He and by at most 1% for the other nuclei.
- **Woods-Saxon functions:** the two-hole part is up to 7% larger, except for the neutrons of 9Be, 10Be and 11Be (2 to 6% smaller) and the protons of 11Be (0.5% smaller). The mean removal energy is up to 1.1 MeV higher; it is lower for the neutrons of 9Be, 10Be and 11Be (0.1 to 0.8 MeV) and for A > 180 (0.1 to 0.3 MeV).

Checks, for all 420 files, against `obmd` with the same settings (calculated for this, code of #224):

| mean field | c.o.m. motion | integral over E against `obmd`, p <= 2 fm^-1 | nucleons outside of the energy grid or lost by the cut |
|---|---|---|---|
| oscillator | included | 4e-5 | <= 0.10% |
| oscillator | removed | 3e-5 | <= 0.10% |
| Woods-Saxon | included | 6e-3 | <= 0.16% |

The 6e-3 is at 1.8 fm^-1 for the neutrons of 200Hg; for 48Ca, 120Sn and 200Hg the difference is below 5e-4 of n(0) at every p. The likely reason is the cut on small components of the pair states (`cut`), the only approximation that `obmd` does not have. At large p a part of n(p) is above 600 MeV, up to 18% at 4.9 fm^-1; the header of every file gives it. The two-hole part is never negative.
The one-hole part is negative at some points, with at most 1.3e-5 of the strength in any column: with the Woods-Saxon functions for the sum of the shells too, with the oscillator only for single shells. It is not positive by construction, because the cross terms between different second nucleons belong to three-body terms that the LCA leaves out (manual, appendix on the spectral function).

Wall time in seconds, 4 threads, on a laptop that was partly used for other work (the times of one nucleus vary by up to a factor 3 for that reason):

| setting | c.o.m. motion | central function | 12C | 40Ca | 48Ca | 56Fe | 108Ag | 208Pb | all 35 (min) |
|---|---|---|---|---|---|---|---|---|---|
| oscillator | included | hard core | 0.5 | 2.2 | 3.7 | 13 | 48 | 263 | 36 |
| oscillator | included | VMC | 0.8 | 3.5 | 6.2 | 8.7 | 45 | 315 | 35 |
| oscillator, `cm=yes` | removed | hard core | 1.0 | 5.6 | 16 | 32 | 148 | 324 | 52 |
| oscillator, `cm=yes` | removed | VMC | 0.8 | 3.5 | 6.9 | 11 | 62 | 321 | 43 |
| Woods-Saxon | included | hard core | 2.0 | 9.4 | 14 | 19 | 68 | 254 | 38 |
| Woods-Saxon | included | VMC | 2.5 | 9.7 | 12 | 20 | 71 | 258 | 39 |


Memory: at most 226 MB (oscillator), 309 MB (`cm=yes`) and 857 MB (Woods-Saxon).

This series replaces `spectral_2026-12-26` (644 MB, commit `aaa3ec1`, not in the archive any more): 31 nuclei, oscillator with the motion of the centre of mass only, made before #211. There the Breit-Wigner tails of the holes end with an edge at an excitation energy of 100 MeV; now they go smoothly to zero between 60 and 100 MeV (mean E 0.5 to 0.8 MeV lower, the integral over E is the same).

### Kinetic energies: comparison with the Wigner paper

Table 2 of Cosyn, Ryckebusch, PLB 820, 136526 (2021), arXiv:2106.01249, lists kinetic energies per nucleon and point radii of 12C, 40Ca and 48Ca. The paper integrates
the Wigner files over k. The same integration of the reference `obwd` files gives the table back to 0.1 MeV; the last column is the operator (`kinenergy`), T in MeV, a = 45, b = 25:

| model | nucleus | paper | reference `obwd` files | `kinenergy` |
|---|---|---|---|---|
| no correlations | 12C | 16.1 | 16.12 | 16.12 |
| | 40Ca | 16.5 | 16.53 | 16.53 |
| | 48Ca p / n | 15.7 / 18.0 | 15.73 / 17.98 | 15.73 / 17.98 |
| hard core | 12C | 29.7 | 29.69 | 31.51 |
| | 40Ca | 31.9 | 31.86 | 33.92 |
| | 48Ca p / n | 32.5 / 31.6 | 32.45 / 31.55 | 34.58 / 33.49 |
| VMC | 12C | 26.8 | 26.75 | 27.18 |
| | 40Ca | 28.9 | 28.88 | 29.35 |
| | 48Ca p / n | 29.5 / 28.7 | 29.44 / 28.72 | 29.95 / 29.13 |

- The three models of the table with fitted oscillator parameters agree as well (checked with files from before #126; 12 values, <= 0.1 MeV; 40Ca with VMC 28.0 instead of 27.8, the old files also give 28.0).
- **Cutoff:** the default k grid of `obmd` / `obwd` ends at 4.9 fm^-1. The tail beyond it carries about 6% (hard core) or 1.5% (VMC) of the kinetic energy, so the correlated values
  of the paper are values up to about 5 fm^-1. For the full T use `kinenergy`, which integrates analytically, or a longer grid (`kmax`).
- The radii of the table are reproduced too (48Ca neutron skin 0.216 fm for the hard core). They come from the Wigner files, so the error fixed in #107 did not affect them.
- The integral in the footer of the `obmd` files is that of k^2 n(k) (the number of nucleons), a check of the normalisation, not the kinetic energy.

### First regeneration (2026-12-21, superseded) and comparison with the old reference files

`tools/regenerate/regenerate.py` (4 threads) recomputed norms, radii, kinetic energy and `obmd` of 35 nuclei (4He to 208Pb) and `obwd` of 12C, 40Ca, 48Ca with the
tree layout; the output lives outside the repository. Comparison with the old reference files (`~/Calculations/Momdistr/results`, those whose header norms
show the same parameters):

- norms and rms radii (all, p, n; `rms4.txt` / `norms.dat`): equal at the printed digits for all 13 nuclei that have a reference row (4He ... 208Pb); a difference of
  1e-4 fm in some p radii.
- `obmd` pp, nn, np and all-nucleon channels: agree to 1e-4 ... 1e-3 of the column maximum (fixed quadrature rules); N = Z nuclei also in the np_p / np_n and all_p / all_n files.
- `obmd` np_p, np_n, all_p, all_n of N != Z nuclei (9Be, 10Be, 11B, 11Be, 48Ca, 54Fe, 18O, 63Cu): differ from the old files by 1-6% (correlated column up to 20%), the effect of #21-#23.
- `obwd` (12C, 40Ca, 48Ca vs `wigner_iso_ob2.*`): all columns of the pp, nn, np, all-nucleon files agree to 1e-3 ... 5e-3 of the column maximum; for 48Ca the np.p / np.n split of the interference columns
  differs by up to 6% (#66); the cross columns of the N = Z nuclei vanish identically (1e-7 numerical noise).

Wall times (4 threads, setup + radius + kinetic energy + obmd): up to 20Ne about 1 s, 40Ca 6 s (+ Wigner), 48Ca 1 min, 84Kr 3.6 min, 108Ag-124Xe 8 min, 132Xe / 142Nd 30 min, 184W 1 h,
196Pt / 197Au / 200Hg 3.0-3.2 h with a peak of 8.1-8.2 GB (the thread-local 3j tables grow with the run). 202Hg was killed by the memory watchdog a few minutes before the end (available memory below 1.5 GB), 208Pb was stopped by hand after 37 minutes of obmd; both are to be rerun. The rows of these files are in thread-completion order (the ordered writers came with #101).
These times are from before #104, which sums over the angular momentum projections first. With it `obmd` alone takes 2 s for 48Ca, 7 s for 84Kr (was 202 s) and 85 s for 200Hg (was 3 h, peak now 3.6 GB); the pair setup (5-6 min for 200Hg) is then the longest step. #108 does the same for the radii and the kinetic energy (84Kr: 11.7 s to 0.4 s together) and #109 for the pair setup (208Pb: 7 min to 0.03 s). #110 does it for `obwd` (48Ca: 83 s to 5 s; 108Ag 43 s with 2.2 GB). #111 reduces the memory of `obwd` (108Ag 0.5 GB, 208Pb 4.0 GB and 5 min).
The 200Hg `obmd` files of #104 agree with those of this first regeneration at the printed digits, apart from the last digit of some numbers and a few entries of the tensor cross-term columns where these nearly vanish (1e-5 of the column maximum).

## 9. License

The code, its manual and its notebooks are free software: you can redistribute them and/or modify them under the terms of the GNU General Public License as published by the
Free Software Foundation, either version 3 of the License, or (at your option) any later version. They are distributed in the hope that they will be useful, but without any warranty;
without even the implied warranty of merchantability or fitness for a particular purpose. The full text is in `LICENSE`, the authors are in `AUTHORS.md`.

The tables with results of others (`notebooks/vmc_tables/`, `data/radii/`, `data/densities/`, `data/energies/`) are not covered by this license; `AUTHORS.md` says where their sources are.
