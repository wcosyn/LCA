# attic

Code that is not built and not maintained, kept for reference (history is in git).

- `density_angle.cpp/.h`: angle-dependent two-body momentum distribution. Still implements the old `Newcoef*` interface of `operator_virtual`, so the class is abstract and cannot be instantiated. Moved here from `src/`/`include/` (no driver used it). To revive, port it to the current `get_me(Pair*, ...)` interface and add it to `src/CMakeLists.txt`; `density_rel` / `density_td` are the working two-body analogues. Plan: bring the angle back as multipoles in `density_td` (ROADMAP, section C, two-body distributions, item 7).
