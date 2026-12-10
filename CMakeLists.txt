cmake_minimum_required(VERSION 3.18)

project(FEMSolver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_CXX_EXTENSIONS ON)

# Subdirectories
add_subdirectory(cpp/core)       # header-only library
add_subdirectory(cpp/solvers)    # all solvers
add_subdirectory(cpp/bindings)   # pybind11 module
add_subdirectory(cpp/renderer)   # FEM mesh renderer
