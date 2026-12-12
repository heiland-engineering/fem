cmake_minimum_required(VERSION 3.18)

project(FEMSolver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_CXX_EXTENSIONS ON)

# Put all executables (solvers, femplot) and the shm_module Python extension
# into <repo>/bin, independent of the build directory. Intermediate files and
# static libraries stay in the build directory.
set(FEM_BIN_DIR ${PROJECT_SOURCE_DIR}/bin)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${FEM_BIN_DIR})
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${FEM_BIN_DIR})
# Multi-config generators (e.g. Visual Studio) would otherwise add Debug/Release subfolders
foreach(config ${CMAKE_CONFIGURATION_TYPES})
    string(TOUPPER ${config} CONFIG)
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_${CONFIG} ${FEM_BIN_DIR})
    set(CMAKE_LIBRARY_OUTPUT_DIRECTORY_${CONFIG} ${FEM_BIN_DIR})
endforeach()

# Subdirectories
add_subdirectory(cpp/core)       # header-only library
add_subdirectory(cpp/solvers)    # all solvers
add_subdirectory(cpp/bindings)   # pybind11 module
add_subdirectory(cpp/renderer)   # FEM mesh renderer
