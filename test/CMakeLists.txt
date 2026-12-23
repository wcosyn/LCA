# ---- automated tests (run with `ctest` in the build dir) ----
# Fast unit tests only; they must run in seconds on light nuclei.
foreach(t test_threej test_recmosh test_recmosh_cache test_wavefunctionp test_shell test_pairs test_links test_norms test_rms test_kinenergy test_cliargs test_provenance test_options test_driver test_kinenergy_iso test_settings test_errors test_ho test_cf_quadrature test_integrand_add test_projected_links test_projected_operators test_shell_pair_setup test_wigner_integrand_add test_wigner_quadrature test_obmd_quadrature test_custom_grid test_flat_key_map test_radial_memo test_selection_header test_legacy_reference test_pair_density test_spectator_density test_pair_marginal)
    add_executable(${t} ${t}.cpp)
    target_link_libraries(${t} ${LIBS} nmd)
    target_compile_definitions(${t} PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh" RESULTS_DIR="${CMAKE_SOURCE_DIR}/results" REFERENCE_DIR="${CMAKE_SOURCE_DIR}/test/reference")
    add_test(NAME ${t} COMMAND ${t})
endforeach()

# the kinenergy driver (runs the executable, compares with the closed form and an independent assembly from the operators)
add_executable(test_kinenergy_driver test_kinenergy_driver.cpp)
target_link_libraries(test_kinenergy_driver ${LIBS} nmd)
target_compile_definitions(test_kinenergy_driver PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh" KINENERGY_EXE="$<TARGET_FILE:kinenergy>")
add_dependencies(test_kinenergy_driver kinenergy)
add_test(NAME test_kinenergy_driver COMMAND test_kinenergy_driver)

# the radius driver (norms and rms radii of any nucleus; compares with the rms_calc reference table and results/norms.dat)
add_executable(test_radius_driver test_radius_driver.cpp)
target_link_libraries(test_radius_driver ${LIBS} nmd)
target_compile_definitions(test_radius_driver PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh" REFERENCE_DIR="${CMAKE_SOURCE_DIR}/test/reference" RESULTS_DIR="${CMAKE_SOURCE_DIR}/results" RADIUS_EXE="$<TARGET_FILE:radius>")
add_dependencies(test_radius_driver radius)
add_test(NAME test_radius_driver COMMAND test_radius_driver)

# Concurrency regression tests: must run with several threads (a former data race in the
# shared 3j cache made makepairs segfault/drop pairs in ~25% of 8-thread runs).
add_test(NAME test_norms_heavy COMMAND test_norms heavy)
set_tests_properties(test_norms_heavy PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
set_tests_properties(test_pairs PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
set_tests_properties(test_wavefunctionp PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
add_executable(test_threej_threads test_threej_threads.cpp)
target_link_libraries(test_threej_threads ${LIBS} nmd)
add_test(NAME test_threej_threads COMMAND test_threej_threads)
add_executable(test_recmosh_threads test_recmosh_threads.cpp)
target_link_libraries(test_recmosh_threads ${LIBS} nmd)
add_test(NAME test_recmosh_threads COMMAND test_recmosh_threads)
set_tests_properties(test_recmosh_threads PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
set_tests_properties(test_threej_threads PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
set_tests_properties(test_links PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
set_tests_properties(test_kinenergy test_kinenergy_iso PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")

# obmd: He4 is fast; C12 (~30 s with 8 threads) is compared with the dens_iso_ob5 reference files
add_executable(test_obmd test_obmd.cpp)
target_link_libraries(test_obmd ${LIBS} nmd)
target_compile_definitions(test_obmd PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh" REFERENCE_DIR="${CMAKE_SOURCE_DIR}/test/reference")
add_test(NAME test_obmd_He4 COMMAND test_obmd He4)
add_test(NAME test_obmd_C12 COMMAND test_obmd C12)
add_test(NAME test_obmd_Li7 COMMAND test_obmd Li7)
set_tests_properties(test_obmd_He4 test_obmd_C12 test_obmd_Li7 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")

# obwd (Wigner distribution): He4 against the 2018 wigner_iso_ob2 reference (~15 s with 8 threads)
add_executable(test_obwd test_obwd.cpp)
target_link_libraries(test_obwd ${LIBS} nmd)
target_compile_definitions(test_obwd PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh" REFERENCE_DIR="${CMAKE_SOURCE_DIR}/test/reference")
add_test(NAME test_obwd_He4 COMMAND test_obwd He4)
set_tests_properties(test_obwd_He4 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
add_executable(test_obwd_corr test_obwd_corr.cpp)
target_link_libraries(test_obwd_corr ${LIBS} nmd)
target_compile_definitions(test_obwd_corr PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh")
add_test(NAME test_obwd_corr_Li7 COMMAND test_obwd_corr Li7)
add_test(NAME test_obwd_corr_C12 COMMAND test_obwd_corr C12)
set_tests_properties(test_obwd_corr_Li7 test_obwd_corr_C12 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")

# norm_tb vs norm_iso_ob and its three-body part, per combination of correlation operators
add_executable(test_norm_tb test_norm_tb.cpp)
target_link_libraries(test_norm_tb ${LIBS} nmd)
target_compile_definitions(test_norm_tb PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh")
add_test(NAME test_norm_tb COMMAND test_norm_tb)
# mean-field momentum distribution of heavy nuclei vs the closed form (default qmax large enough)
add_executable(test_heavy_mean_field test_heavy_mean_field.cpp)
target_link_libraries(test_heavy_mean_field ${LIBS} nmd)
target_compile_definitions(test_heavy_mean_field PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh")
add_test(NAME test_heavy_mean_field COMMAND test_heavy_mean_field)

# tbmd_rel (two-body relative momentum distribution): normalisation of mf / 2b / 3b parts
add_executable(test_tbmd_rel test_tbmd_rel.cpp)
target_link_libraries(test_tbmd_rel ${LIBS} nmd)
target_compile_definitions(test_tbmd_rel PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh")
add_test(NAME test_tbmd_rel_d COMMAND test_tbmd_rel d)
add_test(NAME test_tbmd_rel_He4 COMMAND test_tbmd_rel He4)
set_tests_properties(test_tbmd_rel_d test_tbmd_rel_He4 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")

# density_td (n2(k,P)): integrals of the mf / correlated parts vs norm_tb
add_executable(test_tbmd_td test_tbmd_td.cpp)
target_link_libraries(test_tbmd_td ${LIBS} nmd)
target_compile_definitions(test_tbmd_td PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh")
add_test(NAME test_tbmd_td_d COMMAND test_tbmd_td d)
add_test(NAME test_tbmd_td_He4 COMMAND test_tbmd_td He4)
set_tests_properties(test_tbmd_td_d test_tbmd_td_He4 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")

# shape of n2(k) and n2(k,P) vs an independent calculation for closed LS shells
add_executable(test_obmd_shape test_obmd_shape.cpp)
target_link_libraries(test_obmd_shape ${LIBS} nmd)
target_compile_definitions(test_obmd_shape PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh")
add_test(NAME test_obmd_shape_He4 COMMAND test_obmd_shape He4)
add_test(NAME test_obmd_shape_O16 COMMAND test_obmd_shape O16)
add_test(NAME test_obmd_shape_Ca40 COMMAND test_obmd_shape Ca40)
set_tests_properties(test_obmd_shape_He4 test_obmd_shape_O16 test_obmd_shape_Ca40 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
add_executable(test_tbmd_shape test_tbmd_shape.cpp)
target_link_libraries(test_tbmd_shape ${LIBS} nmd)
target_compile_definitions(test_tbmd_shape PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh")
add_test(NAME test_tbmd_shape_He4 COMMAND test_tbmd_shape He4)
add_test(NAME test_tbmd_shape_O16 COMMAND test_tbmd_shape O16)
add_test(NAME test_tbmd_shape_Ca40 COMMAND test_tbmd_shape Ca40)
add_test(NAME test_tbmd_shape_He4_vmc COMMAND test_tbmd_shape He4 vmc)
add_test(NAME test_tbmd_shape_O16_vmc COMMAND test_tbmd_shape O16 vmc)
set_tests_properties(test_tbmd_shape_He4_vmc test_tbmd_shape_O16_vmc test_tbmd_shape_He4 test_tbmd_shape_O16 test_tbmd_shape_Ca40 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
# radial integrals of the three-body part of density_rel: fixed rule vs adaptive integration
add_executable(test_rel_quadrature test_rel_quadrature.cpp)
target_link_libraries(test_rel_quadrature ${LIBS} nmd)
add_test(NAME test_rel_quadrature COMMAND test_rel_quadrature)
set_tests_properties(test_rel_quadrature PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")
# three-body part of n2(k) for the p shell (test_tbmd_threebody O16 takes about a minute, run it by hand)
add_executable(test_tbmd_threebody test_tbmd_threebody.cpp)
target_link_libraries(test_tbmd_threebody ${LIBS} nmd)
target_compile_definitions(test_tbmd_threebody PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh")
add_test(NAME test_tbmd_threebody_He4 COMMAND test_tbmd_threebody He4)
add_test(NAME test_tbmd_threebody_C12 COMMAND test_tbmd_threebody C12)
add_test(NAME test_tbmd_threebody_He4_vmc COMMAND test_tbmd_threebody He4 vmc)
set_tests_properties(test_tbmd_threebody_He4_vmc test_tbmd_threebody_He4 test_tbmd_threebody_C12 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4")

# Woods-Saxon side branch (WSWF, WSexpansion) for 16O proton shells
add_executable(test_ws test_ws.cpp)
target_link_libraries(test_ws ${LIBS} nmd)
add_test(NAME test_ws COMMAND test_ws)
add_executable(test_ws_nucleus test_ws_nucleus.cpp)
target_link_libraries(test_ws_nucleus ${LIBS} nmd)
target_compile_definitions(test_ws_nucleus PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh")
add_test(NAME test_ws_nucleus COMMAND test_ws_nucleus)

# Command-line checking of the drivers: bad input must be rejected (exit status 2, "[Error]" message)
# before any computation starts. Each case is fast; the argument checks run before the data-dir check.
function(cli_bad_arg_test name)
    add_test(NAME cli_${name} COMMAND ${ARGN})
    set_tests_properties(cli_${name} PROPERTIES PASS_REGULAR_EXPRESSION "\\[Error\\]" LABELS cli)
endfunction()
# every driver understands --version
foreach(d obmd obwd pairs rms_iso rms_calc normob_iso tbmd_rel tbmd_td normtb)
    add_test(NAME version_${d} COMMAND ${d} --version)
    set_tests_properties(version_${d} PROPERTIES PASS_REGULAR_EXPRESSION "LCA code [^\n]*\\((clean|dirty|unknown)\\)" LABELS cli)
endforeach()
cli_bad_arg_test(obmd_noargs obmd)
cli_bad_arg_test(obmd_Z_gt_A obmd 4 5 He4 all iso 1 /tmp)
cli_bad_arg_test(obmd_A_not_int obmd four 2 He4 all iso 1 /tmp)
cli_bad_arg_test(obmd_bad_nucleons obmd 4 2 He4 proton iso 1 /tmp)
cli_bad_arg_test(obmd_bad_pairs obmd 4 2 He4 all xx 1 /tmp)
cli_bad_arg_test(obmd_bad_hard obmd 4 2 He4 all iso 2 /tmp)
cli_bad_arg_test(obmd_missing_outdir obmd 4 2 He4 all iso 1 /nonexistent/outdir)
cli_bad_arg_test(obmd_only_a obmd 4 2 He4 all iso 1 /tmp 45)
cli_bad_arg_test(obmd_negative_a obmd 4 2 He4 all iso 1 /tmp -45 25)
cli_bad_arg_test(obmd_bad_name obmd 4 2 ../He4 all iso 1 /tmp)
cli_bad_arg_test(obmd_unknown_option obmd 4 2 He4 all iso hardcore /tmp foo=1)
cli_bad_arg_test(obmd_tensor_without_central obmd 4 2 He4 all iso hardcore /tmp correlations=tensor)
cli_bad_arg_test(obmd_bad_qmax obmd 4 2 He4 all iso hardcore /tmp qmax=0)
cli_bad_arg_test(obmd_removed_mode obmd 4 2 He4 p np hardcore /tmp)
set_tests_properties(cli_obmd_removed_mode PROPERTIES PASS_REGULAR_EXPRESSION "\\[Error\\].*legacy-final")
cli_bad_arg_test(obmd_kmax_too_large obmd 4 2 He4 all iso hardcore /tmp kmax=21)
cli_bad_arg_test(obmd_kstep_larger_than_kmax obmd 4 2 He4 all iso hardcore /tmp kmax=1 kstep=2)
cli_bad_arg_test(obmd_no_r_grid obmd 4 2 He4 all iso hardcore /tmp rmax=5)
cli_bad_arg_test(kinenergy_no_grid kinenergy 4 2 He4 hardcore /tmp kmax=10)
cli_bad_arg_test(obwd_too_many_points obwd 4 2 He4 hardcore kstep=0.01 rmax=10 rstep=0.01)
cli_bad_arg_test(lca_all_kmax_not_a_number lca_all 4 2 He4 hardcore /tmp kmax=big)
cli_bad_arg_test(obwd_bad_correlations obwd 4 2 He4 vmc correlations=foo)
cli_bad_arg_test(kinenergy_noargs kinenergy)
cli_bad_arg_test(radius_noargs radius)
cli_bad_arg_test(lca_all_noargs lca_all)
cli_bad_arg_test(lca_all_bad_step lca_all 4 2 He4 hardcore /tmp steps=foo)
cli_bad_arg_test(lca_all_Z_gt_A lca_all 4 5 He4 hardcore /tmp)
cli_bad_arg_test(radius_Z_gt_A radius 4 5 He4 hardcore /tmp)
cli_bad_arg_test(radius_bad_central radius 4 2 He4 hard-ish /tmp)
cli_bad_arg_test(kinenergy_Z_gt_A kinenergy 4 5 He4 hardcore /tmp)
cli_bad_arg_test(kinenergy_bad_central kinenergy 4 2 He4 hard-ish /tmp)
cli_bad_arg_test(kinenergy_central_key_bad kinenergy 4 2 He4 /tmp central=foo)
cli_bad_arg_test(kinenergy_central_key_twice kinenergy 4 2 He4 /tmp central=vmc central=hard)
cli_bad_arg_test(obmd_central_key_bad obmd 4 2 He4 all iso /tmp central=foo)
cli_bad_arg_test(obwd_central_key_twice obwd 4 2 He4 central=vmc --central=hard)
cli_bad_arg_test(kinenergy_missing_outdir kinenergy 4 2 He4 hardcore /nonexistent/outdir)
cli_bad_arg_test(kinenergy_unknown_option kinenergy 4 2 He4 hardcore /tmp foo=1)
cli_bad_arg_test(kinenergy_tensor_without_central kinenergy 4 2 He4 hardcore /tmp correlations=tensor)
cli_bad_arg_test(obwd_noargs obwd)
cli_bad_arg_test(obwd_Z_gt_A obwd 4 9 He4 1)
cli_bad_arg_test(obwd_bad_hard obwd 4 2 He4 maybe)
cli_bad_arg_test(pairs_noargs pairs)
cli_bad_arg_test(pairs_Z_gt_A pairs 2 3)
cli_bad_arg_test(rms_iso_noargs rms_iso)
cli_bad_arg_test(rms_iso_too_many rms_iso 12)
cli_bad_arg_test(rms_calc_noargs rms_calc)
cli_bad_arg_test(rms_calc_bad_limit rms_calc 0)
cli_bad_arg_test(rms_calc_not_int rms_calc many)
cli_bad_arg_test(rms_calc_bad_variants rms_calc 1 variants=lca2)
cli_bad_arg_test(rms_calc_bad_option rms_calc 1 foo=bar)
cli_bad_arg_test(tbmd_rel_noargs tbmd_rel)
cli_bad_arg_test(tbmd_rel_Z_gt_A tbmd_rel 4 9 He4)
cli_bad_arg_test(tbmd_rel_bad_spin tbmd_rel 4 2 He4 S=2)
cli_bad_arg_test(tbmd_rel_bad_pairs tbmd_rel 4 2 He4 pairs=ppp)
cli_bad_arg_test(tbmd_rel_kmax_too_large tbmd_rel 4 2 He4 kmax=11)
cli_bad_arg_test(tbmd_rel_no_P_grid tbmd_rel 4 2 He4 Pmax=2)
cli_bad_arg_test(tbmd_rel_bad_normalised tbmd_rel 4 2 He4 normalised=1)
cli_bad_arg_test(tbmd_rel_pairs_each tbmd_rel 4 2 He4 pairs=each)
cli_bad_arg_test(tbmd_rel_normalised_pp tbmd_rel 4 2 He4 pairs=pp normalised=yes)
cli_bad_arg_test(tbmd_td_all_pairs tbmd_td 4 2 He4 pairs=all)
cli_bad_arg_test(tbmd_td_bad_parts tbmd_td 4 2 He4 parts=4b)
cli_bad_arg_test(tbmd_td_triplets_without_3b tbmd_td 4 2 He4 parts=2b triplets=yes)
cli_bad_arg_test(tbmd_td_bad_angle tbmd_td 4 2 He4 angles=30,200)
set_tests_properties(cli_tbmd_rel_normalised_pp PROPERTIES PASS_REGULAR_EXPRESSION "\\[Error\\].*needs pairs=all")
cli_bad_arg_test(tbmd_td_noargs tbmd_td)
cli_bad_arg_test(tbmd_td_odd_multipole tbmd_td 4 2 He4 Kmax=3)
cli_bad_arg_test(tbmd_td_too_many_points tbmd_td 4 2 He4 kstep=0.005 Pstep=0.005)
cli_bad_arg_test(tbmd_td_bad_central tbmd_td 4 2 He4 central=foo)
cli_bad_arg_test(tbmd_td_no_selection tbmd_td 4 2 He4 S=1)
cli_bad_arg_test(normtb_extra_arg normtb 12)
cli_bad_arg_test(fitcode_extra_arg fitcode 1)
cli_bad_arg_test(fitcode_bad_set fitcode set=foo)
cli_bad_arg_test(normob_iso_noargs normob_iso)
cli_bad_arg_test(normob_iso_bad_n normob_iso 20 1)
cli_bad_arg_test(normob_iso_bad_hard normob_iso 3 7)

# Python wrapper (python/lca): reader tests always, driver-running tests when the drivers are installed (make install)
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy" RESULT_VARIABLE NUMPY_MISSING OUTPUT_QUIET ERROR_QUIET)
    if(NUMPY_MISSING EQUAL 0)
        add_test(NAME python_wrapper COMMAND ${Python3_EXECUTABLE} -m unittest discover -s ${CMAKE_SOURCE_DIR}/python/tests -v)
        set_tests_properties(python_wrapper PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_SOURCE_DIR}/python;LCA_ROOT=${CMAKE_SOURCE_DIR};LCA_REQUIRE_CORE=$<BOOL:${NMD_PYTHON}>" LABELS python) # test_core.py: must run with -DNMD_PYTHON=ON, skipped otherwise (a module left over from an older build is not used)
    else()
        message(STATUS "[info] numpy not found: python wrapper tests disabled")
    endif()
endif()

# the combined driver lca_all vs the single drivers, and the plan of tools/regenerate/regenerate.py
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(NAME test_lca_all COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/test_lca_all.py $<TARGET_FILE:lca_all> $<TARGET_FILE:radius> $<TARGET_FILE:kinenergy> $<TARGET_FILE:obmd> $<TARGET_FILE:obwd> ${CMAKE_SOURCE_DIR}/tools/regenerate/regenerate.py ${CMAKE_SOURCE_DIR}/data/mosh)
    set_tests_properties(test_lca_all PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2")
    add_test(NAME test_tbmd_drivers COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/test_tbmd_drivers.py $<TARGET_FILE:tbmd_rel> $<TARGET_FILE:tbmd_td> ${CMAKE_SOURCE_DIR}/data/mosh)
endif()

# verbosity streams (log.h)
add_executable(test_log test_log.cpp)
target_link_libraries(test_log ${LIBS} nmd)
add_test(NAME test_log COMMAND test_log)
# the initial level comes from LCA_VERBOSE
add_test(NAME test_log_env COMMAND ${CMAKE_COMMAND} -E env LCA_VERBOSE=2 $<TARGET_FILE:test_log_env_probe>)
add_executable(test_log_env_probe test_log_env_probe.cpp)
target_link_libraries(test_log_env_probe ${LIBS} nmd)

# configurable data locations (paths.h, RecMosh fallback directory)
add_executable(test_paths test_paths.cpp)
target_link_libraries(test_paths ${LIBS} nmd)
add_test(NAME test_paths COMMAND test_paths)

# a driver run from a directory without ../data/mosh and ../results, with the locations given by the environment
# (the cache is separate from the shipped data, which stays untouched); the results directory must exist
file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/paths_results)
add_test(NAME driver_paths
         COMMAND ${CMAKE_COMMAND} -E env LCA_MOSH_DIR=${CMAKE_SOURCE_DIR}/data/mosh
                 LCA_CACHE_DIR=${CMAKE_BINARY_DIR}/paths_cache LCA_RESULTS_DIR=${CMAKE_BINARY_DIR}/paths_results
                 $<TARGET_FILE:pairs> 4 2 -v
         WORKING_DIRECTORY /tmp)
set_tests_properties(driver_paths PROPERTIES PASS_REGULAR_EXPRESSION "total pairs 6")
# an uncaught lca::Error ends a program that called lca::logger::init with "[Error] <message>" (handler installed there)
add_test(NAME test_errors_uncaught COMMAND test_errors uncaught)
set_tests_properties(test_errors_uncaught PROPERTIES PASS_REGULAR_EXPRESSION "\\[Error\\] boom from the library")
# a driver that cannot write its output reports it and fails (rms_calc writes rms4.txt into the cwd; /proc is not writable)
if(EXISTS /proc/self)
    add_test(NAME driver_unwritable_output
             COMMAND ${CMAKE_COMMAND} -E env LCA_MOSH_DIR=${CMAKE_SOURCE_DIR}/data/mosh
                     LCA_CACHE_DIR=${CMAKE_BINARY_DIR}/paths_cache LCA_RESULTS_DIR=${CMAKE_BINARY_DIR}/paths_results
                     $<TARGET_FILE:rms_calc> 1
             WORKING_DIRECTORY /proc)
    set_tests_properties(driver_unwritable_output PROPERTIES PASS_REGULAR_EXPRESSION "\\[Error\\] cannot open 'rms4.txt' for writing")
endif()
# the drivers that only print to stdout start with the provenance block (so the output can be piped to a file)
set(rms_iso_args 1)
set(normtb_args 4 2)
foreach(drv rms_iso normtb)
    add_test(NAME stdout_provenance_${drv}
             COMMAND ${CMAKE_COMMAND} -E env LCA_MOSH_DIR=${CMAKE_SOURCE_DIR}/data/mosh
                     LCA_CACHE_DIR=${CMAKE_BINARY_DIR}/paths_cache LCA_RESULTS_DIR=${CMAKE_BINARY_DIR}/paths_results
                     $<TARGET_FILE:${drv}> ${${drv}_args}
             WORKING_DIRECTORY /tmp)
    set_tests_properties(stdout_provenance_${drv} PROPERTIES PASS_REGULAR_EXPRESSION "# provenance: command = [^\n]*${drv}")
endforeach()
# fit of the oscillator parameters for the mean field (2 s; the LCA sets take a minute each)
add_test(NAME fitcode_mean_field
         COMMAND ${CMAKE_COMMAND} -E env LCA_MOSH_DIR=${CMAKE_SOURCE_DIR}/data/mosh LCA_CACHE_DIR=${CMAKE_BINARY_DIR}/paths_cache
                 LCA_RESULTS_DIR=${CMAKE_BINARY_DIR}/paths_results $<TARGET_FILE:fitcode> set=MFfitcorr
         WORKING_DIRECTORY /tmp)
set_tests_properties(fitcode_mean_field PROPERTIES PASS_REGULAR_EXPRESSION "MFfitcorr a = 40.046[0-9] .* b = 2.66[0-9][0-9] ")
# without -v the library is silent
add_test(NAME driver_quiet
         COMMAND ${CMAKE_COMMAND} -E env LCA_MOSH_DIR=${CMAKE_SOURCE_DIR}/data/mosh
                 LCA_CACHE_DIR=${CMAKE_BINARY_DIR}/paths_cache LCA_RESULTS_DIR=${CMAKE_BINARY_DIR}/paths_results
                 $<TARGET_FILE:pairs> 4 2
         WORKING_DIRECTORY /tmp)
set_tests_properties(driver_quiet PROPERTIES FAIL_REGULAR_EXPRESSION "pairs made|Speedy|recmosh")

# Slow tests (more than ~15 s on their own): label "slow". The quick suite is `ctest -LE slow`
# (also `make check_fast`), the full suite is plain `ctest` (`make check_full`, what CI runs).
# (Empty now; add tests to the list in the loop, e.g. IN ITEMS test_a test_b.)
foreach(t IN ITEMS)
    set_property(TEST ${t} APPEND PROPERTY LABELS slow)
endforeach()
add_custom_target(check_fast COMMAND ${CMAKE_CTEST_COMMAND} -LE slow --output-on-failure
                  WORKING_DIRECTORY ${CMAKE_BINARY_DIR} COMMENT "quick tests (excluding label slow)")
add_custom_target(check_full COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
                  WORKING_DIRECTORY ${CMAKE_BINARY_DIR} COMMENT "all tests")

# Tests running in parallel (`ctest -j`) with 8 OpenMP threads each oversubscribe the cores; with the default (spinning) wait policy
# the threads of fine-grained parallel loops then burn their time slices (test_tbmd_td: 0.5 s alone, 4 minutes next to other tests).
# Passive waiting makes the suite robust against that.
get_directory_property(_all_tests TESTS)
foreach(t ${_all_tests})
    set_property(TEST ${t} APPEND PROPERTY ENVIRONMENT "OMP_WAIT_POLICY=passive")
endforeach()
