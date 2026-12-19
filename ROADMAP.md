# Roadmap

Derived from `claude_initial.txt`. Order matters: tests first, since later changes (speedups, spectral function) need a safety net.

## Status (update in every PR)
Last updated with PR "Tests: rms".
- [x] ctest infrastructure (`test/check.h`, `enable_testing()`), PRs #2.
- [x] Level 1 unit tests: 3j symbols (`test_threej`), Moshinsky brackets (`test_recmosh`), shell table (`test_shell`), pair counting incl. N or Z = 1 (`test_pairs`). HO normalisation / Fourier transforms (`hoft`, `hotest`) are still print-only programs: **todo**.
- [x] Level 2 intermediate: link strengths of `Paircoef`/`IsoPaircoef` against an independent recomputation (`test_links`).
- [x] Level 2 norms: `test_norms` checks the light-nucleus rows of `results/norms.dat` (standard/hard-core correlations) and `results/norms_VMC.dat` (VMC), the mean-field pair counts and the published table (PR "Tests: norms"). Heavier rows (A > 18) are not covered by a unit test (too slow) but were regenerated with the current code, see the PR.
- [x] Level 2 rms: `test_rms` (PR "Tests: rms"): mean-field rms of p, n and all nucleons against the closed-form HO result `sum (2n+l+3/2)/nu` computed independently in the test; all 16 columns of the `rms4.txt` rows hard/soft/MFfit/MFfitcorr/hardfit/hardfitcorr/softfit/softfitcorr for 4He, 9Be, 12C, 16O (subset copied to `test/reference/rms4_light.txt`, which also exercises `setHard`/`nunorm` with other oscillator parameters); correlations shrink the radius, hard core more than VMC, p = n for N = Z, n > p for 9Be.
- [ ] Still open at level 2: rms (np part) vs a Wigner-distribution moment (needs the Wigner test setup), kinetic energy (`kinenergy_ob`).
- [ ] Level 3 end-to-end obmd/obwd regression vs `dens_iso_ob5*`, `wigner_iso_ob2*` (needs trusted reference versions, tolerances, fast parameters).
- Bugs found by the tests so far: data race in the shared 3j cache (fixed, #4); `Isolinkstrength::operator+` np typo (fixed, #6, unused); `normob_iso` wrote VMC results into `results/norms.dat` regardless of the `hard` flag (fixed in "Tests: norms"; now `norms.dat` = standard/hard-core, `norms_VMC.dat` = VMC, driver gets a usage check); deuteron/3H/3He NaN: the placeholder for the non-existent pp/nn channel was divided by the zero pair weight (inf, then inf*0 = NaN), now set after the division (mean field 1, correlated 0), see the PR.
- Open observations: the all-nucleon LCA rms is defined in three slightly different ways in `rms_calc.cpp` (LCA, LCA2, LCA3 columns; they differ at the 1e-3 level for N != Z, e.g. 9Be 2.2126 / 2.2122 / 2.2139 fm); the test pins all three but which one is the "right" definition should be decided and the others dropped; `RecMosh` ignores its path argument (static cache keyed on quantum numbers); other statics (`speedy`, `wavefunctionp`) and omp critical sections not audited for races; the driver scales poorly with threads (1.2x at 8 threads for C12).
- [ ] Documentation (README, manual reorganisation, papers index), argument checking + provenance logging, Python interface, Docker/CI, spectral function: not started (only `normob_iso` has a first usage check).

## 1. Test suite
- Add `enable_testing()` + ctest, one test executable per area, assertions with tolerances (no printing-only tests). Light nuclei only (He4, Li/Be9, C12, O16).
- Level 1, unit: Moshinsky brackets (`recmosh`; unitarity/orthogonality, known closed-form cases, compare with cached `data/mosh`); 3j symbols (`threej`) vs GSL; HO normalization and Fourier transforms (`hoft`, `hotest`); shell filling and pair counting (A(A-1)/2 total, N,Z=1 edge cases, `pairs`).
- Level 2, intermediate: link strengths / `IsoMatrixElement` sums; pair-sum vs coef-sum agree (noted in TODO as already true for norm, rms); norms vs `results/norms.dat` and `~/Calculations/Momdistr/results/norms*`; rms (np part vs Wigner moment).
- Level 3, end-to-end: obmd and obwd for He4/C12 compared with stored `dens_iso_ob5*` / `wigner_iso_ob2*` reference files (these are outside the repo; copy a small subset into `test/reference/`); checks: p+n = all, per-isospin normalisation, integral of n(k) equals the norm, Wigner distribution integrates to n(k) and to the density.
- Need from owner: which reference file versions are trusted, tolerances, and a fast set of parameters (`qmax`, integration precision).

## 2. Documentation
- Replace README with up-to-date build/run/arguments/data layout (current README is Maarten-era, mentions nonexistent scripts and `new_results2017`).
- Reorganize `manual/`: separate (a) theory/derivations, (b) code guide mapping equations to classes, (c) known errors in the thesis. Incorporate the two Wigner/rms derivations (transcribe carefully, verify against code and reference results).
- Collect papers with a short index (pair counting, LCA, momdistr).

## 3. Improvements (suggestions)
- Build: add `lib/` creation, make tests/mains optional, remove `-march=native` from default for portability, guard against empty `build/`; consider C++17.
- Make data/output paths configurable (CLI/env) instead of hard-coded `../data/mosh`; stop writing into tracked `data/mosh`.
- Real argument parsing and validation in all `main/*.cpp` (Z>A, argc checks); a shared driver for nucleus + correlation setup, deduplicating `obmd`/`obwd`/`rms_iso`/`normob_iso`.
- **Argument checking:** a shared helper used by every driver that parses arguments by name or position, checks argc, types and ranges (Z<=A, A,Z>=1, p/n/all and pp/nn/np/all/iso choices, hard in {0,1}, a,b>0, existing data/output dirs), and prints a usage message and exits non-zero on error. Add tests that feed it bad input.
- **Provenance logging:** every output file gets a header, or a sidecar `.log`/`.json` next to it, recording the executable name, full command line, all resolved parameters (A, Z, hard/soft, a, b, qmax, integration precision, correlation-function variant), date/time, host and thread count, and the git commit hash plus a dirty-tree flag (and the diff if dirty). Embed the version at configure/build time (CMake `git describe --always --dirty` into a generated header) so it is the version that was compiled, not the one checked out later. Reading old outputs should still work (header lines start with `#`).
- Retire the legacy path: `mainop.cpp`, non-iso operator classes and Ws* code once the iso versions are covered by tests; remove dead `TODO` items.
- Performance: cache or tabulate 3j symbols (dominant for A>20), better 1D interpolation class in `speedy.cpp`, binary single-file Moshinsky storage (TODO #7), look at integration precision for noisy tails, parallelize over (nA,lA) loops; profile `l=6` shells for Pb208.
- Replace the global/print-heavy style with a logger and a verbosity flag.

## 3b. Python interface and portability
- **Python interface:** expose the library to Python so calculations can be scripted and results analysed without parsing text files. Suggested order: (1) a thin Python package that runs the drivers and reads their outputs (momentum/Wigner distributions, norms, rms) into numpy arrays together with the provenance header, which is cheap and works now; (2) real bindings (pybind11 or nanobind) around a cleaned-up API: build a nucleus, choose correlation functions/parameters, compute norms, `obmd`, `obwd`, rms, return arrays. This depends on the argument-checking and logging work above (a driver-independent core function per quantity instead of logic inside `main()`), on the thread-safety audit (calls from Python must be reentrant, no static state that survives between calls, a `nucleus`/cache object with a clear lifetime), and on replacing hard-coded `../data/mosh` paths with configurable ones. The later spectral-function work would then be prototyped on top of this interface.
- **Docker image for portability:** a Dockerfile (Ubuntu base with a compiler, CMake, GSL, OpenMP, optionally doxygen/python) that builds the code, runs `ctest`, and provides the executables with `data/` and an output volume mounted, so results are reproducible on other machines/clusters (Apptainer/Singularity for HPC). Pin the compiler/GSL versions and drop `-march=native` from the image build (see Build item). Record the image tag/digest in the provenance log. Add the same build+ctest steps as a GitHub Actions workflow, so PRs get a CI check (there is none today).

## 4. Spectral function (later)
- Await papers/method from owner.
- Planned structure: single-particle strength per shell with widths; correlated strength built from mean-field shell combinations, which requires "unfolding" the current momentum distribution into per-shell-pair contributions (currently summed in `density_*_ob3`; need to keep the (nA,lA,nB,lB) resolution, which `write(..., nA,lA,nB,lB,...)` partly supports); Lorentzian (or similar) energy smearing; sum rules (norm, energy-weighted) as tests.
