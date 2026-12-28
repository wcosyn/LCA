CMAKE_MINIMUM_REQUIRED(VERSION 3.6.0 FATAL_ERROR)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
project(NuclearMomentumDistributions)

set (NuclearMomentumDistributions_VERSION_MAJOR 1)
set (NuclearMomentumDistributions_VERSION_MINOR 0)
set (nmd_version "${NuclearMomentumDistributions_VERSION_MAJOR}.${NuclearMomentumDistributions_VERSION_MINOR}")

#set(EXECUTABLE_OUTPUT_PATH ${CMAKE_SOURCE_DIR}/bin)


#set defaults
if(NOT CMAKE_BUILD_TYPE)
set(CMAKE_BUILD_TYPE Release)
endif()

option(NMD_NATIVE "compile with -march=native (not portable to other CPUs)" ON)
set(NMD_ARCH "" CACHE STRING "with NMD_NATIVE=OFF: processor for -march=, e.g. x86-64-v3 (AVX2, x86 processors since about 2013); empty = any; ignored if the compiler does not know it (other architectures)")
# e.g. -DNMD_SANITIZE=address,undefined (use -DNMD_SANITIZE=thread alone); also gives the code symbols for the reports
option(NMD_WERROR "treat compiler warnings as errors (GNU compilers; used by CI)" OFF)
option(NMD_PYTHON "build the Python module lca._core (needs pybind11 and the Python headers)" OFF)
set(NMD_SANITIZE "" CACHE STRING "comma separated -fsanitize= list (address, undefined, thread); empty = off")
if(NMD_SANITIZE)
  message(" -- [info] sanitizers: ${NMD_SANITIZE}")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fsanitize=${NMD_SANITIZE} -fno-omit-frame-pointer -g")
  set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fsanitize=${NMD_SANITIZE} -fno-omit-frame-pointer -g")
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -fsanitize=${NMD_SANITIZE}")
  set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} -fsanitize=${NMD_SANITIZE}")
endif()

if(NOT STATIC_BUILD)
  set(STATIC_BUILD no)
endif()


MESSAGE(" -- [info] c++ ${CMAKE_CXX_COMPILER}")
MESSAGE(" -- [info] c ${CMAKE_C_COMPILER}")
MESSAGE(" -- [info] Type ${CMAKE_BUILD_TYPE}")

# FindGSL of CMake takes the GSL in GSL_ROOT_DIR (option or environment). Without it: that of the gsl-config in GSL_HOME/bin or the PATH, e.g. of a module on a cluster
if(NOT GSL_ROOT_DIR AND NOT DEFINED ENV{GSL_ROOT_DIR})
  find_program(GSL_CONFIG gsl-config HINTS ENV GSL_HOME PATH_SUFFIXES bin)
  if(GSL_CONFIG)
    execute_process(COMMAND ${GSL_CONFIG} --prefix OUTPUT_VARIABLE GSL_ROOT_DIR OUTPUT_STRIP_TRAILING_WHITESPACE)
  endif()
endif()
find_package(GSL REQUIRED)
message(STATUS "GSL ${GSL_VERSION}: ${GSL_LIBRARIES}")
if(STATIC_BUILD)   # by name: the linker takes the static library for programs with -static, the shared one for libnmd.so
  get_filename_component(GSL_LIBRARY_DIR "${GSL_LIBRARY}" DIRECTORY)
  set(GSL_LIBRARIES "-L${GSL_LIBRARY_DIR}" gsl gslcblas m)
endif()
find_package(Doxygen)
find_package(OpenMP REQUIRED)

set(RELEASE_FLAGS -Wall -Wextra -Wunused -Wvla -Wsuggest-override -Wnon-virtual-dtor)
set(DEBUG_FLAGS ${RELEASE_FLAGS})
set(PROFILE_FLAGS ${RELEASE_FLAGS})

if (CMAKE_COMPILER_IS_GNUCXX)
MESSAGE("--- Found GNU compiler collection")
  # -march=native makes the binaries machine specific; switch it off (-DNMD_NATIVE=OFF) for images/CI/clusters
  if(NMD_NATIVE)
    set(RELEASE_FLAGS ${RELEASE_FLAGS} -march=native -mtune=native)
  elseif(NMD_ARCH)
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag(-march=${NMD_ARCH} NMD_ARCH_KNOWN)
    if(NMD_ARCH_KNOWN)
      set(RELEASE_FLAGS ${RELEASE_FLAGS} -march=${NMD_ARCH})
    endif()
  endif()
  set(RELEASE_FLAGS ${RELEASE_FLAGS} -pipe -fopenmp)
  if(NMD_WERROR)
    set(RELEASE_FLAGS ${RELEASE_FLAGS} -Werror)
    set(DEBUG_FLAGS ${DEBUG_FLAGS} -Werror)
  endif()
  # set(DEBUG_FLAGS ${DEBUG_FLAGS} -g )
  set(PROFILE_FLAGS ${PROFILE_FLAGS} -g -O3 -fopenmp)
endif (CMAKE_COMPILER_IS_GNUCXX)

# if(${CMAKE_BUILD_TYPE} MATCHES "Profile")
#   MESSAGE ("----profiling")
#   SET( CMAKE_EXE_LINKER_FLAGS  ${CMAKE_EXE_LINKER_FLAGS} -pg)
# endif(${CMAKE_BUILD_TYPE} MATCHES "Profile")


# set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wunused -std=c++11 -fopenmp")
set(LIBS "${LIBS}${GSL_LIBRARIES}")

# make sure our executables will find dynamical library:
if(SKBUILD)   # a Python package (pyproject.toml): only the component `wheel` is installed, below lca/, and finds its library from there
  set(CMAKE_INSTALL_RPATH "$ORIGIN/lib" "$ORIGIN/../lib")   # of the module lca/_core and of the drivers lca/bin
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)   # a GSL that is not in a system directory
else()
set(CMAKE_INSTALL_PREFIX ${CMAKE_BINARY_DIR})
set(CMAKE_INSTALL_RPATH "${CMAKE_SOURCE_DIR}/lib")
endif()
set(CMAKE_INSTALL_NAME_DIR "${CMAKE_SOURCE_DIR}/lib")
set(CMAKE_BUILD_WITH_INSTALL_RPATH 1)


set(CMAKE_EXPORT_COMPILE_COMMANDS ON) #to create compile_commands.json file used in VS code

set(CMAKE_VERBOSE_MAKEFILE ON)


include_directories("${CMAKE_SOURCE_DIR}/include")
message("-- [info] CXX FLAGS ARE ${CMAKE_CXX_FLAGS}")
enable_testing()
if(SKBUILD AND NOT NMD_GIT_FALLBACK)   # the version in the headers of the output if there is no git
  set(NMD_GIT_FALLBACK "${SKBUILD_PROJECT_VERSION_FULL}")
endif()
add_subdirectory(${CMAKE_SOURCE_DIR}/src)
if(NMD_PYTHON)
  add_subdirectory(${CMAKE_SOURCE_DIR}/python)
else()
  file(GLOB NMD_OLD_MODULE ${CMAKE_SOURCE_DIR}/python/lca/_core*.so)
  if(NMD_OLD_MODULE)
    message(WARNING "NMD_PYTHON is OFF, but there is a module from an earlier build that will not match the new library: ${NMD_OLD_MODULE}. Delete it or configure with -DNMD_PYTHON=ON")
  endif()
endif()
if(NOT SKBUILD)
  add_subdirectory(${CMAKE_SOURCE_DIR}/test)
endif()
add_subdirectory(${CMAKE_SOURCE_DIR}/main)


## Doxygen configuration
# configure_file replaces variables referenced with @VAR@ with their values defined in CMAKE
# custom target will make a doc target that we can use as
# $> make doc
##
if(DOXYGEN_FOUND)
    configure_file(${CMAKE_SOURCE_DIR}/Doxyfile.in ${CMAKE_BINARY_DIR}/Doxyfile @ONLY)
    add_custom_target( doc
        COMMAND "${DOXYGEN_EXECUTABLE}" "${CMAKE_BINARY_DIR}/Doxyfile"
        SOURCES "${CMAKE_BINARY_DIR}/Doxyfile"
        COMMENT " -- [info] Building DOXYGEN info" VERBATIM
        )
endif()

