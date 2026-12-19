

add_executable(threej_test threej_test.cpp)
target_link_libraries(threej_test ${LIBS} nmd)

add_executable(nucleus_test nucleus_test.cpp)
target_link_libraries(nucleus_test ${LIBS} nmd)

add_executable(ho_test hotest.cpp)
target_link_libraries(ho_test ${LIBS} nmd)

add_executable(newcoef_test newcoef_test.cpp)
target_link_libraries(newcoef_test ${LIBS} nmd)

add_executable(hoft_test hoft_test.cpp)
target_link_libraries(hoft_test ${LIBS} nmd)

install(TARGETS threej_test nucleus_test ho_test newcoef_test hoft_test
	RUNTIME DESTINATION ${CMAKE_SOURCE_DIR}/bin)

if(STATIC_BUILD)
	add_executable(threej_testST threej_test.cpp)
	target_link_libraries(threej_testST PUBLIC "-static" ${LIBS} nmdST -Wl,-no-whole-archive)

	add_executable(nucleus_testST nucleus_test.cpp)
	target_link_libraries(nucleus_testST PUBLIC "-static" ${LIBS} nmdST -Wl,-no-whole-archive)

	add_executable(ho_testST hotest.cpp)
	target_link_libraries(ho_testST PUBLIC "-static" ${LIBS} nmdST -Wl,-no-whole-archive)

	add_executable(newcoef_testST newcoef_test.cpp)
	target_link_libraries(newcoef_testST PUBLIC "-static" ${LIBS} nmdST -Wl,-no-whole-archive)

	add_executable(hoft_testST hoft_test.cpp)
	target_link_libraries(hoft_testST PUBLIC "-static" ${LIBS} nmdST -Wl,-no-whole-archive)

	install(TARGETS threej_testST nucleus_testST ho_testST newcoef_testST hoft_testST
	RUNTIME DESTINATION ${CMAKE_SOURCE_DIR}/bin)

endif(STATIC_BUILD)


# ---- automated tests (run with `ctest` in the build dir) ----
# Fast unit tests only; they must run in seconds on light nuclei.
foreach(t test_threej test_recmosh test_shell test_pairs test_links test_norms test_rms test_kinenergy)
    add_executable(${t} ${t}.cpp)
    target_link_libraries(${t} ${LIBS} nmd)
    target_compile_definitions(${t} PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh" RESULTS_DIR="${CMAKE_SOURCE_DIR}/results" REFERENCE_DIR="${CMAKE_SOURCE_DIR}/test/reference")
    add_test(NAME ${t} COMMAND ${t})
endforeach()

# Concurrency regression tests: must run with several threads (a former data race in the
# shared 3j cache made makepairs segfault/drop pairs in ~25% of 8-thread runs).
set_tests_properties(test_pairs PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
add_executable(test_threej_threads test_threej_threads.cpp)
target_link_libraries(test_threej_threads ${LIBS} nmd)
add_test(NAME test_threej_threads COMMAND test_threej_threads)
set_tests_properties(test_threej_threads PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
set_tests_properties(test_links PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
set_tests_properties(test_kinenergy PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")

# obmd: He4 is fast; C12 (~30 s with 8 threads) is compared with the dens_iso_ob5 reference files
add_executable(test_obmd test_obmd.cpp)
target_link_libraries(test_obmd ${LIBS} nmd)
target_compile_definitions(test_obmd PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh" REFERENCE_DIR="${CMAKE_SOURCE_DIR}/test/reference")
add_test(NAME test_obmd_He4 COMMAND test_obmd He4)
add_test(NAME test_obmd_C12 COMMAND test_obmd C12)
set_tests_properties(test_obmd_He4 test_obmd_C12 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")

# obwd (Wigner distribution): He4 against the 2018 wigner_iso_ob2 reference (~15 s with 8 threads)
add_executable(test_obwd test_obwd.cpp)
target_link_libraries(test_obwd ${LIBS} nmd)
target_compile_definitions(test_obwd PRIVATE DATA_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh" REFERENCE_DIR="${CMAKE_SOURCE_DIR}/test/reference")
add_test(NAME test_obwd_He4 COMMAND test_obwd He4)
set_tests_properties(test_obwd_He4 PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")
