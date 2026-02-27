cmake_minimum_required(VERSION 3.15)

project(nddgen_cpp LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

find_package(Python3 COMPONENTS Interpreter Development NumPy REQUIRED)
find_package(pybind11 CONFIG REQUIRED)
find_package(Catch2 3 CONFIG REQUIRED)

add_library(lib_upauli STATIC
    src/upauli.cpp
    src/basis_completion.cpp
    src/gen_ndd_slow.cpp
)
set_target_properties(lib_upauli PROPERTIES OUTPUT_NAME "upauli")
target_include_directories(lib_upauli PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(lib_upauli PUBLIC cxx_std_23)
add_library(lib_gf2_system STATIC
    src/gf2_system.cpp
)
set_target_properties(lib_gf2_system PROPERTIES OUTPUT_NAME "gf2_system")
target_include_directories(lib_gf2_system PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(lib_gf2_system PUBLIC cxx_std_23)

add_library(lib_gen_ndd_v2 STATIC
    src/gen_ndd_v2.cpp
)
set_target_properties(lib_gen_ndd_v2 PROPERTIES OUTPUT_NAME "gen_ndd_v2")
target_include_directories(lib_gen_ndd_v2 PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(lib_gen_ndd_v2 PUBLIC cxx_std_23)

add_library(lib_costs3x3 STATIC
    src/costs3x3.cpp
)
set_target_properties(lib_costs3x3 PROPERTIES OUTPUT_NAME "costs3x3")
target_include_directories(lib_costs3x3 PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(lib_costs3x3 PUBLIC cxx_std_23)

add_library(lib_ndd_bench_instances STATIC
    src/ndd_bench_instances.cpp
)
set_target_properties(lib_ndd_bench_instances PROPERTIES OUTPUT_NAME "ndd_bench_instances")
target_include_directories(lib_ndd_bench_instances PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(lib_ndd_bench_instances PUBLIC cxx_std_23)
target_link_libraries(lib_ndd_bench_instances PUBLIC lib_upauli lib_costs3x3)

pybind11_add_module(p11_nddgen_cpp
    src/bindings.cpp
)
set_target_properties(p11_nddgen_cpp PROPERTIES OUTPUT_NAME "nddgen_cpp")
target_link_libraries(p11_nddgen_cpp PRIVATE lib_upauli)

install(TARGETS p11_nddgen_cpp
    LIBRARY DESTINATION ${CMAKE_SOURCE_DIR}/python/nddgen
)

enable_testing()
include(Catch)
add_executable(test_upauli
    tests/test_upauli.cpp
)
target_link_libraries(test_upauli PRIVATE lib_upauli Catch2::Catch2WithMain)
catch_discover_tests(test_upauli)
add_executable(test_gf2_system
  tests/test_gf2_system.cpp)
target_link_libraries(test_gf2_system PRIVATE lib_gf2_system Catch2::Catch2WithMain)
catch_discover_tests(test_gf2_system)
add_executable(test_costs3x3
    tests/test_costs3x3.cpp
)
target_link_libraries(test_costs3x3 PRIVATE lib_costs3x3 Catch2::Catch2WithMain)
catch_discover_tests(test_costs3x3)
add_executable(test_ndd_bench_instances
    tests/test_ndd_bench_instances.cpp
)
target_link_libraries(test_ndd_bench_instances PRIVATE lib_ndd_bench_instances Catch2::Catch2WithMain)
catch_discover_tests(test_ndd_bench_instances)

add_executable(bench_complete_basis
    benchmarks/bench_complete_basis.cpp
)
target_link_libraries(bench_complete_basis PRIVATE lib_upauli)

add_executable(bench_gen_ndd
    benchmarks/bench_gen_ndd.cpp
    src/utils_bench.cpp
)
target_link_libraries(bench_gen_ndd PRIVATE lib_upauli)

add_executable(bench_gen_ndd_v2
    benchmarks/bench_gen_ndd_v2.cpp
    src/utils_bench.cpp
)
target_link_libraries(bench_gen_ndd_v2 PRIVATE lib_gen_ndd_v2 lib_ndd_bench_instances)
