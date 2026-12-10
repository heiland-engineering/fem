add_executable(solverLinearDynamics2d solverLinearDynamics2d.cpp)
add_executable(solverLinearDynamics3d solverLinearDynamics3d.cpp)
add_executable(solverLinearHeatConduction2d solverLinearHeatConduction2d.cpp)
add_executable(solverLinearHeatConduction3d solverLinearHeatConduction3d.cpp)

add_library(solver_common INTERFACE)
target_compile_definitions(solver_common INTERFACE
    VIENNACL_WITH_OPENMP=1
    VIENNACL_WITH_EIGEN=1
    EIGEN_NO_DEBUG=1
)

# Apply to all  targets
foreach(target
    solverLinearHeatConduction2d
    solverLinearHeatConduction3d
    solverLinearDynamics2d
    solverLinearDynamics3d)

    target_link_libraries(${target} PRIVATE solver_common)
    target_precompile_headers(${target} PRIVATE pch.hpp)

endforeach()

# Find OpenMP
find_package(OpenMP REQUIRED)
# Find Boost
find_package(Boost REQUIRED)

target_link_libraries(solverLinearDynamics3d
    PRIVATE
        fem_core_3d    # header-only FEM core
        OpenMP::OpenMP_CXX
        Boost::boost
)

target_link_libraries(solverLinearDynamics2d
    PRIVATE
        fem_core_2d    # header-only FEM core
        OpenMP::OpenMP_CXX
        Boost::boost
)

target_link_libraries(solverLinearHeatConduction2d
    PRIVATE
        fem_core_2d    # header-only FEM core
        OpenMP::OpenMP_CXX
        Boost::boost
)

target_link_libraries(solverLinearHeatConduction3d
    PRIVATE
        fem_core_3d    # header-only FEM core
        OpenMP::OpenMP_CXX
        Boost::boost
)


