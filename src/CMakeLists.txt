set( SRC
	correlation_functions.cpp
	density_ob3.cpp
	driver.cpp
	driver_steps.cpp
	density_iso_ob3.cpp
	provenance.cpp
	options.cpp
	lca_error.cpp
	output_layout.cpp
	density_ob_integrand3.cpp
	density_iso_ob_integrand3.cpp
	density_ob_integrand_cf.cpp
	density_ob_integrand_pow.cpp
	density_rel.cpp
	density_rel_integrand2.cpp
	density_td.cpp
	isolinkstrength.cpp
	isopaircoef.cpp
	projected_links.cpp
	isomatrixelement.cpp
	kinenergy_ob.cpp
	kinenergy_iso_ob.cpp
	newcoef.cpp
	norm_ob.cpp
	norm_iso_ob.cpp
	norm_tb.cpp
	nucleusall.cpp
	nucleus.cpp
	nucleusnn.cpp
	nucleusnp.cpp
	nucleuspp.cpp
	nucleus_iso.cpp
	operator_virtual.cpp
	operator_virtual_ob.cpp
	operator_virtual_iso_ob.cpp
	paircoef.cpp
	pair.cpp
	log.cpp
	paths.cpp
	recmosh.cpp
	rms_ob.cpp
	rms_iso_ob.cpp
	shell.cpp
	speedy.cpp
	threebodycoef.cpp
	threej.cpp
	tripletcoef.cpp
	triplet.cpp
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

add_executable(mainop mainop.cpp)
target_link_libraries(mainop ${LIBS} nmd)
target_compile_options(mainop PUBLIC "$<$<CONFIG:DEBUG>:${DEBUG_FLAGS}>")
target_compile_options(mainop PUBLIC "$<$<CONFIG:RELEASE>:${RELEASE_FLAGS}>")
target_compile_options(mainop PUBLIC "$<$<CONFIG:PROFILE>:${PROFILE_FLAGS}>")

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

install(TARGETS mainwswf mainop nmd
RUNTIME DESTINATION ${CMAKE_SOURCE_DIR}/bin
LIBRARY DESTINATION ${CMAKE_SOURCE_DIR}/lib)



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
		
		add_executable(mainopST mainop.cpp)
		target_link_libraries(mainopST PUBLIC "-static" nmdST -Wl,-no-whole-archive)
		target_compile_options(mainopST PUBLIC "$<$<CONFIG:DEBUG>:${DEBUG_FLAGS}>")
		target_compile_options(mainopST PUBLIC "$<$<CONFIG:RELEASE>:${RELEASE_FLAGS}>")
		target_compile_options(mainopST PUBLIC "$<$<CONFIG:PROFILE>:${PROFILE_FLAGS}>")

		install(TARGETS mainwswfST mainopST DESTINATION ${CMAKE_SOURCE_DIR}/bin)

endif(STATIC_BUILD)
	  