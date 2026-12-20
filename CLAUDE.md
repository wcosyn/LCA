# CLAUDE.md

Guidance for working in this repo. See also `claude_initial.txt` (the owner's original brief) and `ROADMAP.md`.

## What this is

C++11 code for the **Low-order Correlation Operator Approach (LCA)** to nuclear short-range correlations. It computes, for closed/open-shell nuclei with a harmonic-oscillator (HO) mean field plus central/tensor/spin-isospin correlation operators:

- one-body momentum distributions (`obmd`) and Wigner distributions (`obwd`), also per isospin (p, n, all; and per pair type pp/nn/np)
- norms (`normob*`, `normtb`), rms radii (`rms*`), kinetic energy, pair counting (`pairs`)
- two-body relative / c.m. momentum distributions (`tbmd_rel`)

Originally Maarten Vanhalst's PhD code (his thesis is the primary reference; the thesis has known errors, see below), restyled and extended by Wim Cosyn. The `_iso_` classes are the newer version that computes all isospin combinations in a single pass.

## Build

```
cd build && cmake .. && make -j && make install
```

- Needs GSL, OpenMP, CMake >= 3.6. Default build type is Release (`-march=native -fopenmp`; `-DNMD_NATIVE=OFF` drops `-march=native` for portable binaries, used by the Dockerfile and CI). Other options: `-DCMAKE_BUILD_TYPE=Debug|Profile`, `-DSTATIC_BUILD=yes`.
- `make install` copies executables to `bin/` and the shared lib `libnmd.so` to `lib/` (rpath is set to `lib/`).
- All of `src/*.cpp` except the `main*.cpp` files goes into the shared library `nmd` (list in `src/CMakeLists.txt`; new source files must be added there by hand).
- `make doc` builds Doxygen docs (headers are Doxygen-commented).
- The build directory is currently empty, nothing has been built in this checkout.

## Running

Executables in `main/` are small single-purpose drivers. **By default they need `../data/mosh` (and `../results` for `pairs`/`normob_iso`) to resolve**, conventionally run from `bin/` or `build/`; the locations are configurable through `LCA_MOSH_DIR`, `LCA_CACHE_DIR` (writable bracket cache, falls back to the shipped dir for missing files) and `LCA_RESULTS_DIR` (`include/paths.h`, `paths::setup()` in every driver). They write output into the cwd or a given output dir. Examples (check the `main()` in each file; argument handling is inconsistent and mostly unchecked):

- `obmd A Z name p|n|all pp|nn|np|pn|all|iso hardcore|vmc outputdir [a=45] [b=25] [qmax=10] [correlations=all|central,tensor,spinisospin]` (see `main/obmd.cpp`; `hardcore|vmc` may also be written hard|soft or 1|0; a legacy positional `a b` pair still works; correlations other than `all` only in iso mode)
- `obwd A Z name hardcore|vmc [a=45] [b=25] [qmax=10] [correlations=...]` (Wigner distribution, written to the cwd)
- `normob_iso A Z`, `rms_iso limit`, `pairs A Z`, `tbmd_rel A Z name`

`src/mainop.cpp` (964 lines) is Maarten's legacy all-in-one main (also `mainwswf.cpp`); the `main/` drivers superseded it.

## Layout

- `include/`, `src/`: library (flat, ~50 classes). `main/`: drivers. `test/`: ad-hoc test programs (not a real test suite, no assertions/ctest). `data/mosh/`: cached Moshinsky brackets `recmosh<n><l><N><L>.dat`. `manual/`: LaTeX manual (`manual.tex`, derivations in Maarten's notation, partly disorganized; `manual_reorg.tex` + `parts/` is the same text reordered into theory / code guide / thesis errors, with new `parts/new_*.tex`; `pdflatex` twice; original kept, edit the parts when fixing the manual; Wigner and rms derivations typed from the handwritten notes are `parts/new_wigner.tex` / `new_rms.tex`; `manual/checks/angular_checks.py` (sympy) verifies the angular sums of `wigner_iso_ob3::get_me` and `rms_iso_ob::get_me` against the spherical-harmonic integrals). `TODO`, `pending_issues.txt`: owner's notes and a long DONE log.
- `results/norms.dat`: only reference output tracked in the repo.

## Architecture (data flow)

1. **Shells / nucleus** (`shell.h`, `nucleus.h`): fill HO shells for given A, Z; `Nucleus` subclasses `NucleusAll/NN/NP/PP` and `NucleusIso` generate all nucleon pairs. A `Pair` is two coupled single-particle states, `Paircoef` / `IsoPairCoef` are the pairs re-expanded in relative (n,l) / c.m. (N,L) HO coordinates (this needs Moshinsky brackets). Pairs sharing coefficients are merged into "coefs" so matrix elements are computed once. Partially filled shells are handled via `Pair::setfnorm`. `Triplet*`/`threebodycoef` are the three-body analogues.
2. **Moshinsky brackets** (`recmosh.h`): computed by recursion, cached in `data/mosh/*.dat` (written to the `resultdir` passed to `Nucleus`, which is the same dir as the input dir). Pair data in `newcoef.h`.
3. **Links** (`isolinkstrength`, `IsoMatrixElement`): link strengths between pair coefficients; the iso version carries 4 doubles (pp, nn, np, pn) so one pass yields all isospin channels.
4. **Operators** (`operator_virtual*.h`): abstract classes with `sum_me_pairs`, `sum_me_coefs`, `sum_me_corr` (mean-field, correlated parts); concrete: `norm_ob`/`norm_iso_ob`, `rms_ob`/`rms_iso_ob`, `kinenergy_ob`, `norm_tb`, `density_ob3`/`density_iso_ob3` (momentum distr.), `wigner_iso_ob3` (Wigner distr.), `density_rel`/`density_td` (two-body).
5. **Correlation functions** (`correlation_functions.h`): central (hard-core or VMC fit), tensor, spin-isospin; fitted forms and power-expansion coefficients (`get_central_pow` etc.). `fitcode` fits parameters. The parameters `hard`, `a`, `b` select hard/soft central correlation and the HO parameter (nu) / correlation fit params.
6. **Integrals**: `density_*_integrand*`: radial integrals over relative coordinate with GSL; `speedy.h` interpolation tables; `threej.h`: cached 3j symbols (Rasch & Yu storage scheme, dominant cost for A >~ 20). Wave-function transforms in `wavefunctionp.h`, `wswf`/`wsnucleus*`/`wspair` (Woods-Saxon, a side-branch, `wsexpansion`).

Normalisation: results are normalised so that the (all-isospin) MF + correlated norm is consistent; the `_iso_` outputs also normalise per isospin component (earlier versions did not, see `~/Calculations/Momdistr/results/dens_iso_ob4*` vs `ob5*`: **prefer `ob5*`**).

## Cost / performance

- `obmd` wall times with 8 threads (after the performance PRs #37-#50: 40Ca trim, 3j hoisting, flat hash, grid/tail trim, obwd maps, lazy Bessel table): 4He 0.11 s, 12C 0.2 s, 16O 0.23 s, 40Ca 1.3 s (3.9 s single thread) (originally 5.8 / 36 / 32 s / ~90 s single thread for 40Ca); `obwd` 4He 0.13 s, 12C 0.9 s (3.2 s single thread; was 130-190 s). 208Pb still takes minutes. What is behind it: (1) the correlation-function Hankel integrals are a fixed composite Gauss-Legendre rule (`integration::cf_fixed`, trailing nodes below `integration::cf_tail_cut` = 1e-13 of the row maximum are dropped per power, `get_grid` only computes the P points up to the rule's pmax, `density_ob_integrand_cf::calculate_powers`, per-thread shared `j_l` tables, `lca::dot` from `include/dot.h`; old adaptive qag = `calculate_adaptive`, reference only, noisy where the exact value is tiny; `test_cf_quadrature`); (2) the radial P integrals of `density_iso_ob_integrand3` / `wigner_iso_ob_integrand3` are Gauss-Legendre per cell of the linearly interpolated P grid of `density_ob_integrand_cf` (`integration::obmd_fixed` / `wigner_fixed`, order 4, P <= 8; coefficients cached per thread; adaptive versions `calculate_adaptive` / `radial_adaptive` are the less accurate reference, epsrel 1e-3; `test_obmd_quadrature`, `test_wigner_quadrature`), so outputs differ from older versions by up to ~4e-3 of the column maximum (the old qag error); change a rule only together with its test; (3) 3j symbols: dense per-thread table, in hot loops fetch the handle once with `threej::local()` (`threej::Table::get` is inline); (4) the integrand `add()` methods are lock-free (per-thread `lca::FlatKeyMap` containers, sorted by key after the merge so the summation order is deterministic; merged by the first `get`, an always-locked overflow container for threads beyond the allocated ones; never call `add` concurrently with `get`; this removed the `omp critical(add)` that serialised the correlated part), helper `include/norm_laguerre.h`; the legacy `density_ob_integrand3` still has the old pattern. Profile of 40Ca now (single thread, 7.3 s, after hoisting the m_q independent 3j factors and skipping parity-forbidden (l, la, kA, kB, k) combinations in `density_iso_ob3::get_me_corr_both`): 18% 3j lookups, 13% `dot`, 9% `get_me_corr_both`, the `add` containers are now flat hash maps (`include/flat_key_map.h`, was ~20% `std::map`; 40Ca 1 thread 7.3 -> 6.6 s). The same hoisting is also applied to `get_me` and `get_me_corr_left/right` (40Ca 1 thread 6.6 -> 6.0 s), and (since the Wigner PR) to the `wigner_iso_ob3::get_me*` functions (40Ca obwd with 8 threads 13.6 -> 10.6 s), not yet to the legacy classes. Tests should be limited to light nuclei. `perf`/`gprof`/`gdb -p` may be unavailable: use `tools/profile/` (self-sampling profiler, README there).
- Use `lca::sph_bessel_jl` (`include/sphbessel.h`) instead of `gsl_sf_bessel_jl` in hot code (order <= 12, agrees with GSL to 2e-14 of the envelope, `test_ho`).
- OpenMP is used inside the library.

## Conventions and gotchas

- Style: K&R, 4-space indent (`astyle --style=kr --indent=spaces=4`). Doxygen comments on headers (`@brief`/`@param`/`@return`/`@throws`; also the helper headers `cliargs.h`, `options.h`, `provenance.h`, which are warning-free under doxygen).
- Units: fm and fm^-1 (check each function; several are dimensionless internally and rescaled with nu).
- Console output goes through `include/log.h`: `lca::logger::info()` (result summaries, shown by default) and `lca::logger::debug()` (progress/internal state, only with `-v` or `LCA_VERBOSE=2`); every driver strips `-v/--verbose/-q/--quiet` from its arguments with `lca::logger::init(argc, argv)` before parsing. Never write library messages to `std::cout` directly (`mainop.cpp`/`mainwswf.cpp` and the drivers' own result prints still do). Tag temporary prints (`[mymarker]`) and grep them; run with `-v` to see the old chatter. Tests that grep stdout need `-v` (see `driver_paths`).
- Known doc errors: thesis Eq. D.37 (qmax sum) is incomplete, see manual; thesis Eq. C.6 gives k+1 not k+3/2 arguments plus factor 2/sqrt(pi) (TODO #44).
- Wigner files (`wigner_iso_ob2*`): `mf` is un-normalised, `total` = `mf`/norm + `corr` (norms in the `# norms` header); obmd files already divide mf by the norm.
- `--version` on every driver prints the baked-in code version; a `dirty` build also records the SHA1 of the uncommitted tracked diff and the changed files in the header (`uncommitted changes`), sidecars have a `.provenance.json` twin. Integral tolerances live in `include/integration_params.h` (record changes there, not as literals).
- Provenance: output files of `obmd`/`obwd` start with `# provenance:` lines (command, parameters, git describe/dirty/commit, build, host, threads); `normob_iso` writes `<table>.provenance` sidecars; `tbmd_rel` output (`dens_rel.*`, `dens_td.*`, `dens_ang.*`) carries the header too (`normtb`/`normob`/`rms`/`fitcode`/`rms_iso` print the block to stdout first, for redirects). The git state is baked in at build time (`cmake/GitVersion.cmake`, `build/nmd_gitversion.cpp`), so rebuild (`make`) before producing results you want to cite; a `dirty` flag means tracked files differed from the commit. New output writers should call `provenance::header()`, new drivers `provenance::init` + `provenance::set`.
- `test_obmd_legacy He3|He4|Li7` (legacy pair-based `density_ob3`, p/n/pp/nn/np modes; the legacy linear terms had the same wrong assignment as the iso code, fixed) and `test_obmd Li7` (N != Z) pins the np_p / np_n split of the momentum distribution; the linear correlation terms in `density_iso_ob3` are assembled as `get(cf_corr, cf0)` (correlated set first; `wigner_iso_ob3` has the opposite argument convention: `get(r, cf0, cf_corr)`). (The `lA`/`lB` typo in `get_me_corr_right` is fixed; that code is dead for the default selections.)
- Isospin: the correlated part is **not** diagonal in T (manual p.11/p.31), do not assume it. pp/nn are symmetric so `IsoPairCoef` keys use |M_T|.
- Operator sum convention: the 1/(A-1) factor at the end of `sum_me_*` arises because O(1)+O(2) is computed (norm uses an explicit 2).
- Nuclei with Z=1 or N=1 have no pp or nn pairs; that channel's norm is a placeholder (mean field 1, correlated 0) set in `operator_virtual_iso_ob::sum_me_coefs/corr`. `normob_iso [nuclei 1-19] [hard 1|0]` writes `results/norms.dat` (standard, hard=1) or `results/norms_VMC.dat` (VMC, hard=0); the two tables are reproduced exactly by the current code and checked by `test_norms` for A <= 18.
- rms: `rms_iso_ob` returns r^2 per channel; `main/rms_calc.cpp` builds three variants of the all-nucleon LCA radius (LCA/LCA2/LCA3) that differ at 1e-3 for N != Z. The mean-field radius is the closed-form HO value with nu = 938 hbar_omega / (197.327)^2 fm^-2, hbar_omega = a A^(-1/3) - b A^(-2/3) (a=45, b=25 MeV default). Order matters in `rms_calc`: `setHard` and `nunorm(a,b[,norm])` carry state between parameter sets.
- Kinetic energy: legacy pair-based `kinenergy_ob` (all/p/n) and the iso version `kinenergy_iso_ob` (pp/nn/np_p/np_n in one pass; the np proton/neutron split includes the T=0<->1 P.p term (`cross_me`), validated against T from n(k) for 9Be; no driver yet) both with central, tensor and spin-isospin correlations; units hbar^2/2m = 20.7498 MeV fm^2). Normalise with the norm of the SAME correlation set (`norm_ob(nuc, c, t, s)`). It is validated against n(k) integrals, but the drivers' k grid (0-4.9 fm^-1) is too short for T from n(k) (6% low for 4He; T converges slowly, the tail beyond 4.9 matters): trust the operator, or extend the grid. Plot scripts for n(k)-based T: `~/Calculations/Momdistr/plots/rms_kin_*.py`. The obsolete overload `Pair::getCoeff(i, Newcoef**, double*)` exits; use `const Newcoef& Pair::getCoeff(i)`.
- Argument checking: `obmd`, `obwd`, `pairs`, `rms_iso`, `normob_iso` validate their command line through `include/cliargs.h` (exit status 2 and an `[Error]` line on bad input; named options from `include/options.h`: `hardcore|vmc` (also `hard|soft|1|0`), key=value `a= b= qmax= correlations=`). All drivers are covered (`rms_calc`, `rms`, `normob`, `tbmd_rel`, `normtb`, `fitcode` too); use the `cli::` helpers in any new driver. `tbmd_rel` works again (`test_tbmd_rel`: integrals of the mf/2b/3b parts equal the `norm_tb` norms; 4He ~40 s). `rms_calc N` writes `rms4.txt` + `rms4.txt.provenance` in the cwd and takes under a second for the light nuclei.
- Moshinsky files are written into the cache dir at runtime; with the default (no `LCA_CACHE_DIR`) that is the tracked `data/mosh/`, so runs can modify tracked files. The Python `Runner` sets all three variables (nothing is written into the repo).
- `ho_norm(nu,n,l)` was wrong by `nu^(9/4)` (fixed, `test_ho`/`test_tbmd_rel`): the two-body (`density_rel`/`td`/`angle`) results from before this fix were off by `nu^(9/2)` in the mean-field and 2b parts.
- `Nucleus::tripletcoefsMade` used to be uninitialised (random 3-body failures); a flaky test that fails only on CI is often an uninitialised member: check constructors first.
- The 3j cache (`threej`) is `thread_local` per OpenMP thread (a shared map was a data race). Audited (see ROADMAP "Race audit"): `RecMosh` is now mutex-protected; `speedy`/`Shell` are read-only after init; `WavefunctionP` maps are only safe in serial loops. Use valgrind helgrind/memcheck on a `-DNMD_NATIVE=OFF` build (native binaries SIGILL under valgrind) and ignore libgomp-internal reports. `RecMosh` caches by (n1,l1,n2,l2) only and ignores its path argument.
- `Nucleus::getTripletcoef` used to test `pairsMade` (re-accumulating the tripletcoefs, call-order dependent 3b norm); fixed, `test_tbmd_rel` checks it. When a result depends on which getter was called first, compare the `*Made` flag each getter tests.
- `.gitignore` ignores `results/`, `bin/`, `lib/`; `claude_initial.txt` is untracked.

## Reference material (outside the repo)

- `docs/LITERATURE.md`: papers, thesis, notes and their mapping to manual and code (the core LCA reference is arXiv:1405.3814).

- `~/Calculations/Momdistr/results/`: reference output, files `dens_iso_ob{4,5}.<T-selection>.<...>.<Nucleus>...`, `wigner_iso_ob2*`, plus `norms*`, `rms*`. `ob5` = correct per-isospin normalisation (also `_Hard`, `_VMC` variants and `hard0.nu...` fits). `scripts/` has Lua batch + `sort.py`. `ForWimSep2022/` is a snapshot sent to collaborators.
- `~/writings/Notes/wigner/`: `Wigner_LCA_derivation.pdf`, `LCA_rms_derivation.pdf` (handwritten, read carefully). The rms np-part was checked against the Wigner results (commit c6f6fa8).
- Papers (Vanhalst / Ryckebusch / Colle / Cosyn) on pair counting, LCA, momentum distributions: owner to point out location.

- CI/Docker: `.github/workflows/ci.yml` runs build + `make install` + `ctest` (and builds the `Dockerfile`) on every push/PR; check the PR's checks before merging. `.dockerignore` keeps `results/norms*.dat` (tracked test references), the build context has no `.git` (version via `GIT_DESCRIBE` build arg). The README is the user-facing doc; keep it in sync (drivers, arguments, output columns).

- Python wrapper: `python/lca` (`io.py` readers, `run.py` sandbox runner; numpy only). Its readers encode the output conventions (column names, unsorted raw rows, Wigner `mf` un-normalised); keep them in sync when file formats change (add the new columns/header lines to `io.py` and a test).

## Workflow (how we work in this repo)

1. Every change goes on its own new branch (never commit to master) and into a pull request.
2. Before starting the next piece of work, merge the finished PRs first: merge bottom-up, retarget each stacked PR to `master` after its base merges, then `git checkout master && git pull`. Merge only with the full suite green (`cd build && cmake .. && make -j && make install && ctest`; `ctest -LE slow` is the quick check while iterating).
3. `make install` is required after a rebuild: test binaries load `lib/libnmd.so` via rpath, so `ctest` otherwise runs against a stale library.
4. Run drivers from a scratch directory with the locations in the environment (`LCA_MOSH_DIR=<repo>/data/mosh LCA_CACHE_DIR=<scratch>/cache LCA_RESULTS_DIR=<scratch>/results`, results dir must exist), not from `bin/`: otherwise they write into `results/` (tracked `results/norms.dat`) and cache files into `data/mosh`. Check `git status` for stray modifications afterwards.
5. Before submitting any PR, update the progress and documentation in the same PR: tick/annotate the items in `ROADMAP.md` (Status section) and add the PR itself as a row of its "Done" table (PR number, one line; the table is easy to forget, check that it lists every merged PR), and update `CLAUDE.md` (testing status, gotchas, workflow) and any other docs the change touches (README/manual when relevant).
6. Tests must be deterministic and fast (light nuclei, seconds). Concurrency-sensitive code is tested with several threads (`OMP_NUM_THREADS=8`); a flaky test is a bug to investigate, not to retry. Check that a new test fails when its expectation is perturbed.

## Testing status

Quick suite: `ctest -LE slow` (or `make check_fast`, 83 tests, ~25 s with `-j4`). Full suite: plain `ctest` (`make check_full`, 84 tests, ~50 s with `-j4`; what CI runs). Slow tests (label `slow`, list at the end of `test/CMakeLists.txt`): only `test_norms_heavy` (23 s) since the performance PRs. ctest sets `OMP_WAIT_POLICY=passive` for every test (the default spinning wait policy collapses when parallel tests with 8 threads oversubscribe the cores: `test_tbmd_td` 0.5 s alone, 4 minutes in `ctest -j4`; use the same when you run several OpenMP jobs at once). Run the full suite before merging; label any new test taking more than ~15 s as slow.

`ctest` suite in `test/` (`check.h` = tiny CHECK/CHECK_NEAR helper): `test_threej`, `test_threej_threads`, `test_recmosh_threads`, `test_recmosh`, `test_shell`, `test_pairs`, `test_links`, `test_norms` (+ `test_norms_heavy`, rows with A up to 84), `test_rms`, `test_kinenergy`, `test_kinenergy_iso`, `test_tbmd_rel` (d, He4), `test_tbmd_td` (d, He4: `density_td` integrals vs `norm_tb`), `test_paths` + `driver_paths` (data location variables), `test_ws` (Woods-Saxon radial states + HO expansion for 16O), `test_obmd_quadrature` / `test_wigner_quadrature` (fixed radial rules vs higher order and qag, 2 s each), `test_integrand_add` / `test_wigner_integrand_add` (parallel vs serial `add`, also with more threads than at construction), `test_flat_key_map` (`lca::FlatKeyMap` vs `std::map`), `test_cf_quadrature` (fixed rule vs qag and a finer rule, ~12 s), `test_ho` (HO helpers, Hankel transform, correlation fits), `python_wrapper` (unittest of `python/lca`, needs numpy), `test_cliargs`, `test_options`, `test_provenance` + 37 `cli_*` driver bad-input cases (`ctest -L cli`), `test_obwd He4` (~15 s, also rms np/pp vs Wigner r^2 moment), `test_obmd_legacy He3|He4|Li7`, `test_obmd He4|C12|Li7` (ctest names `test_obmd_He4` ~6 s, `test_obmd_C12` ~30 s, `test_obmd_Li7` ~35 s; they write into a temp dir) (reference data in `test/reference/`). The older print-only programs (`threej_test`, `nucleus_test`, `ho_test`, `newcoef_test`, `hoft_test`) are still there. Next steps are in ROADMAP.md (open decisions: LCA rms definition, kinenergy).
