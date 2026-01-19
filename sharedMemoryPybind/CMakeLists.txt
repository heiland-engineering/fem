cmake_minimum_required(VERSION 3.15)
project(shm_module LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(pybind11 REQUIRED)
find_package(Boost REQUIRED)

pybind11_add_module(shm_module shm_module.cpp)

target_link_libraries(shm_module PRIVATE Boost::boost)
