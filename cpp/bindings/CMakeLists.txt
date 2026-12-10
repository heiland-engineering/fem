find_package(pybind11 REQUIRED)
find_package(Boost REQUIRED)

pybind11_add_module(shm_module shm_module.cpp)

target_link_libraries(shm_module
    PRIVATE
        Boost::boost)
