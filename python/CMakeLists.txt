# Python module lca._core (python/src/core.cpp), switched on with -DNMD_PYTHON=ON. `make install` puts it into python/lca/.
# Needs the Python headers and pybind11 (package pybind11-dev, or `pip install pybind11` for the Python that is used).
# Another Python: -DPython3_EXECUTABLE=/path/to/python3
find_package(Python3 REQUIRED COMPONENTS Interpreter Development)
if(NOT pybind11_DIR)
    execute_process(COMMAND ${Python3_EXECUTABLE} -m pybind11 --cmakedir OUTPUT_VARIABLE pybind11_HINT OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
endif()
set(PYBIND11_PYTHON_VERSION ${Python3_VERSION_MAJOR}.${Python3_VERSION_MINOR})
set(PYTHON_EXECUTABLE ${Python3_EXECUTABLE}) # in case pybind11 looks for Python with its own (old) module
find_package(pybind11 REQUIRED CONFIG HINTS ${pybind11_HINT})
message(STATUS "[info] Python module: Python ${Python3_VERSION} (${Python3_EXECUTABLE}), pybind11 ${pybind11_VERSION}")
pybind11_add_module(_core src/core.cpp)
target_link_libraries(_core PRIVATE nmd)
target_compile_definitions(_core PRIVATE NMD_MOSH_DIR="${CMAKE_SOURCE_DIR}/data/mosh")
install(TARGETS _core LIBRARY DESTINATION ${CMAKE_SOURCE_DIR}/python/lca)
if(SKBUILD)
  install(TARGETS _core LIBRARY DESTINATION lca COMPONENT wheel)
endif()
