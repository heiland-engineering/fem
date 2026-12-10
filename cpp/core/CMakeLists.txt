add_library(fem_core_2d
    ${CMAKE_CURRENT_SOURCE_DIR}/include/elements2d/line2.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/elements2d/triangle3.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/elements2d/quadrangle4.cpp
)

target_include_directories(fem_core_2d
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
        ${CMAKE_CURRENT_SOURCE_DIR}/include/Eigen
        ${CMAKE_CURRENT_SOURCE_DIR}/include/ViennaCL
        ${CMAKE_CURRENT_SOURCE_DIR}/include/elements2d
)

add_library(fem_core_3d
    ${CMAKE_CURRENT_SOURCE_DIR}/include/elements3d/line2.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/elements3d/triangle3.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/elements3d/quadrangle4.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/elements3d/tetrahedron4.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/elements3d/hexahedron8.cpp
)

target_include_directories(fem_core_3d
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
        ${CMAKE_CURRENT_SOURCE_DIR}/include/Eigen
        ${CMAKE_CURRENT_SOURCE_DIR}/include/ViennaCL
        ${CMAKE_CURRENT_SOURCE_DIR}/include/elements3d
)

find_package(OpenMP REQUIRED)

target_compile_features(fem_core_2d PUBLIC cxx_std_20)
target_compile_options(fem_core_2d PUBLIC -Wall -Wextra)

target_compile_features(fem_core_3d PUBLIC cxx_std_20)
target_compile_options(fem_core_3d PUBLIC -Wall -Wextra)
