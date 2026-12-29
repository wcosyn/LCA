set( SRC
	correlation_functions.cpp
	driver.cpp
	driver_steps.cpp
	density_iso_ob3.cpp
	hole_strength.cpp
	two_hole_density.cpp
	pairs_at_rest.cpp
	hole_energies.cpp
	spectral_function.cpp
	spectral_parts.cpp
	one_body_density.cpp
	wigner_density.cpp
	shifted_products.cpp
	pair_separation.cpp
	pair_waves.cpp
	distribution_iso_ob.cpp
	provenance.cpp
	options.cpp
	lca_error.cpp
	output_layout.cpp
	density_iso_ob_integrand3.cpp
	density_ob_integrand_cf.cpp
	triplet_relative_density.cpp
	triplet_relative_integral.cpp
	pair_sum_density.cpp
	isolinkstrength.cpp
	isopaircoef.cpp
	projected_links.cpp
	isomatrixelement.cpp
	kinenergy_iso_ob.cpp
	newcoef.cpp
	norm_iso_ob.cpp
	two_body_norm.cpp
	nucleusall.cpp
	nucleus.cpp
	nucleusnn.cpp
	nucleusnp.cpp
	nucleuspp.cpp
	nucleus_iso.cpp
	oscillator_reference.cpp
	density_at_rest.cpp
	parts_at_rest.cpp
	wigner_at_rest.cpp
	operator_virtual.cpp
	mean_field.cpp
	operator_virtual_iso_ob.cpp
	paircoef.cpp
	pair.cpp
	pair_density.cpp
	log.cpp
	paths.cpp
	recmosh.cpp
	rms_iso_ob.cpp
	shell.cpp
	relative_density.cpp
	spectator_density.cpp
	speedy.cpp
	threebodycoef.cpp
	threej.cpp
	tripletcoef.cpp
	triplet.cpp
	two_body_states.cpp
	wavefunctionp.cpp
	wigner_iso_ob3.cpp
	wigner_iso_ob_integrand3.cpp
	wsexpansion.cpp
	wsnucleus.cpp
	wsnucleusnp.cpp
	wsnucleuspp.cpp
	wspair.cpp
	wswf.cpp )

add_executable(mainwswf mainwswf.cpp)
target_link_libraries(mainwswf ${LIBS} nmd)
target_compile_options(mainwswf PUBLIC "$<$<CONFIG:DEBUG>:${DEBUG_FLAGS}>")
target_compile_options(mainwswf PUBLIC "$<$<CONFIG:RELEASE>:${RELEASE_FLAGS}>")
target_compile_options(mainwswf PUBLIC "$<$<CONFIG:PROFILE>:${PROFILE_FLAGS}>")


# git version / dirty flag of the compiled sources, refreshed on every build (see cmake/GitVersion.cmake)
find_package(Git QUIET)
set(NMD_GITVERSION_CPP "${CMAKE_BINARY_DIR}/nmd_gitversion.cpp")
add_custom_target(gitversion ALL
    COMMAND ${CMAKE_COMMAND} -DSRC_DIR=${CMAKE_SOURCE_DIR} -DOUT=${NMD_GITVERSION_CPP} -DGIT_EXECUTABLE=${GIT_EXECUTABLE}
            -DBUILD_TYPE=${CMAKE_BUILD_TYPE} -DFALLBACK_DESCRIBE=${NMD_GIT_FALLBACK} "-DCXX_FLAGS_INFO=${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}"
            -P ${CMAKE_SOURCE_DIR}/cmake/GitVersion.cmake
    BYPRODUCTS ${NMD_GITVERSION_CPP}
    COMMENT "Recording git version")
set_source_files_properties(${NMD_GITVERSION_CPP} PROPERTIES GENERATED TRUE)

add_library(nmd SHARED ${SRC} ${NMD_GITVERSION_CPP})
add_dependencies(nmd gitversion)
target_include_directories(nmd PUBLIC "${CMAKE_SOURCE_DIR}/include" ${GSL_INCLUDE_DIRS})
target_link_libraries(nmd "${GSL_LIBRARIES}" ${OpenMP_CXX_FLAGS})
target_compile_options(nmd PUBLIC "$<$<CONFIG:DEBUG>:${DEBUG_FLAGS}>")
target_compile_options(nmd PUBLIC "$<$<CONFIG:RELEASE>:${RELEASE_FLAGS}>")
target_compile_options(nmd PUBLIC "$<$<CONFIG:PROFILE>:${PROFILE_FLAGS}>")
set_target_properties(nmd 
    PROPERTIES
        VERSION   "${nmd_version}"
        SOVERSION "${nmd_version}"
        SUFFIX    ".so"
)

install(TARGETS mainwswf nmd
RUNTIME DESTINATION ${CMAKE_SOURCE_DIR}/bin
LIBRARY DESTINATION ${CMAKE_SOURCE_DIR}/lib)
if(SKBUILD)
  install(TARGETS nmd LIBRARY DESTINATION lca/lib COMPONENT wheel NAMELINK_SKIP)
  install(DIRECTORY ${CMAKE_SOURCE_DIR}/data/mosh ${CMAKE_SOURCE_DIR}/data/energies ${CMAKE_SOURCE_DIR}/data/radii ${CMAKE_SOURCE_DIR}/data/densities DESTINATION lca/data COMPONENT wheel)
endif()



if(STATIC_BUILD)
		add_library(nmdST STATIC ${SRC} ${NMD_GITVERSION_CPP})
		add_dependencies(nmdST gitversion)
		target_compile_options(nmdST PUBLIC "$<$<CONFIG:DEBUG>:${DEBUG_FLAGS}>")
		target_compile_options(nmdST PUBLIC "$<$<CONFIG:RELEASE>:${RELEASE_FLAGS}>")
		target_compile_options(nmdST PUBLIC "$<$<CONFIG:PROFILE>:${PROFILE_FLAGS}>")
		target_include_directories(nmdST PUBLIC ${GSL_INCLUDE_DIRS})
		target_link_libraries(nmdST PUBLIC ${GSL_LIBRARIES} -Wl,-no-whole-archive ${OpenMP_CXX_FLAGS})
		set_target_properties(nmdST PROPERTIES OUTPUT_NAME nmd)
		install(TARGETS nmdST DESTINATION "${CMAKE_SOURCE_DIR}/lib")


		add_executable(mainwswfST mainwswf.cpp)
		target_link_libraries(mainwswfST PUBLIC "-static" ${LIBS} nmdST -Wl,-no-whole-archive)
		target_compile_options(mainwswfST PUBLIC "$<$<CONFIG:DEBUG>:${DEBUG_FLAGS}>")
		target_compile_options(mainwswfST PUBLIC "$<$<CONFIG:RELEASE>:${RELEASE_FLAGS}>")
		target_compile_options(mainwswfST PUBLIC "$<$<CONFIG:PROFILE>:${PROFILE_FLAGS}>")
		

		install(TARGETS mainwswfST DESTINATION ${CMAKE_SOURCE_DIR}/bin)

endif(STATIC_BUILD)
	  