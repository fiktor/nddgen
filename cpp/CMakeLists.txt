cmake_minimum_required(VERSION 3.15)

project(nddgen_cpp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

find_package(Python3 COMPONENTS Interpreter Development NumPy REQUIRED)
find_package(pybind11 CONFIG REQUIRED)
find_package(Catch2 3 CONFIG REQUIRED)

add_library(upauli STATIC
    src/upauli.cpp
    src/basis_completion.cpp
    src/gen_ndd_slow.cpp
)
target_include_directories(upauli PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(upauli PUBLIC cxx_std_23)

pybind11_add_module(nddgen_cpp
    src/bindings.cpp
)
target_link_libraries(nddgen_cpp PRIVATE upauli)

install(TARGETS nddgen_cpp
    LIBRARY DESTINATION ${CMAKE_SOURCE_DIR}/python/nddgen
)

enable_testing()
add_executable(upauli_tests
    tests/test_upauli.cpp
)
target_link_libraries(upauli_tests PRIVATE upauli Catch2::Catch2WithMain)
include(Catch)
catch_discover_tests(upauli_tests)

add_executable(bench_complete_basis
    benchmarks/bench_complete_basis.cpp
)
target_link_libraries(bench_complete_basis PRIVATE upauli)

add_executable(bench_gen_ndd
    benchmarks/bench_gen_ndd.cpp
    src/utils_bench.cpp
)
target_link_libraries(bench_gen_ndd PRIVATE upauli)
