cmake_minimum_required(VERSION 3.16)
project(delaunay32 VERSION 0.9.0 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
find_package(Threads REQUIRED)

if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(DELAUNAY32_TOP_LEVEL ON)
else()
    set(DELAUNAY32_TOP_LEVEL OFF)
endif()

option(
    DELAUNAY32_BUILD_BENCHMARKS
    "Build the standalone performance benchmark"
    ${DELAUNAY32_TOP_LEVEL})
option(
    DELAUNAY32_BUILD_EXTRAS
    "Build the optional sampling, geometry JSON, and SVG companion library"
    ON)
option(
    DELAUNAY32_BUILD_EXAMPLES
    "Build the example programs"
    ${DELAUNAY32_TOP_LEVEL})
option(
    DELAUNAY32_BUILD_TESTS
    "Build the validation suite"
    ${DELAUNAY32_TOP_LEVEL})

if(DELAUNAY32_TOP_LEVEL AND
   NOT CMAKE_CONFIGURATION_TYPES AND
   NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

function(delaunay32_enable_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4)
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        target_compile_options(
            ${target}
            PRIVATE
                -Wall
                -Wextra
                -Wconversion
                -Wshadow
                -Wsign-conversion
        )
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra)
    endif()
endfunction()

add_library(
    delaunay32
    src/constraints.cpp
    src/delaunay.cpp
    src/export.cpp
    src/edge_arena.hpp
    src/internal.hpp
    src/polygon.hpp
    src/predicates.hpp
    src/triangulator_impl.hpp
    src/polygon.cpp
    src/quantization.cpp
    src/result.cpp
    src/topology.cpp
    src/worker_team.cpp
)
add_library(delaunay32::delaunay32 ALIAS delaunay32)
target_compile_features(delaunay32 PUBLIC cxx_std_17)
target_include_directories(delaunay32
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(delaunay32 PUBLIC Threads::Threads)
delaunay32_enable_warnings(delaunay32)

if(DELAUNAY32_BUILD_EXTRAS)
    add_library(
        delaunay32_extras
        extras/geometry.cpp
        extras/internal.hpp
        extras/json.cpp
        extras/sampling.cpp
        extras/svg.cpp
    )
    add_library(delaunay32::extras ALIAS delaunay32_extras)
    set_target_properties(delaunay32_extras PROPERTIES EXPORT_NAME extras)
    target_compile_features(delaunay32_extras PUBLIC cxx_std_17)
    target_include_directories(delaunay32_extras
        PUBLIC
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
            $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    )
    target_link_libraries(
        delaunay32_extras PUBLIC delaunay32::delaunay32)
    delaunay32_enable_warnings(delaunay32_extras)
endif()

function(delaunay32_add_program name source library)
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE ${library})
    delaunay32_enable_warnings(${name})
endfunction()

if(DELAUNAY32_BUILD_EXAMPLES)
    if(NOT DELAUNAY32_BUILD_EXTRAS)
        message(FATAL_ERROR
            "DELAUNAY32_BUILD_EXAMPLES requires "
            "DELAUNAY32_BUILD_EXTRAS=ON")
    endif()
    foreach(example hello_mesh quantization constraints polygon logo_polygon)
        delaunay32_add_program(
            delaunay32_${example}_example
            examples/delaunay32_${example}_example.cpp
            delaunay32::extras)
    endforeach()
    target_compile_definitions(
        delaunay32_logo_polygon_example
        PRIVATE
            DELAUNAY32_LOGO_INPUT_PATH="${CMAKE_CURRENT_SOURCE_DIR}/examples/data/delaunay32_logo.json")
endif()

if(DELAUNAY32_BUILD_BENCHMARKS)
    delaunay32_add_program(
        delaunay_benchmark benchmarks/benchmark.cpp delaunay32::delaunay32)
    if(DELAUNAY32_BUILD_EXTRAS)
        delaunay32_add_program(
            delaunay_workload_benchmark
            benchmarks/workloads.cpp
            delaunay32::extras)
    endif()
endif()

if(DELAUNAY32_BUILD_TESTS)
    enable_testing()
    # Core tests share the benchmark data generators and may reach internal
    # headers for implementation limits.
    foreach(test validation stress_validation arena_recovery parallel_fallback)
        delaunay32_add_program(
            delaunay_${test}_tests tests/${test}.cpp delaunay32::delaunay32)
        target_include_directories(
            delaunay_${test}_tests
            PRIVATE
                ${CMAKE_CURRENT_SOURCE_DIR}/benchmarks
                ${CMAKE_CURRENT_SOURCE_DIR}/src)
        add_test(NAME ${test} COMMAND delaunay_${test}_tests)
        set_tests_properties(${test} PROPERTIES TIMEOUT 300)
    endforeach()

    if(DELAUNAY32_BUILD_EXTRAS)
        delaunay32_add_program(
            delaunay_extras_tests
            tests/extras_validation.cpp
            delaunay32::extras)
        add_test(
            NAME extras_validation
            COMMAND delaunay_extras_tests
                    "${CMAKE_CURRENT_BINARY_DIR}/extras-roundtrip.json"
                    "${CMAKE_CURRENT_BINARY_DIR}/extras-mesh.svg"
                    "${CMAKE_CURRENT_BINARY_DIR}/extras-polygon.svg")
    endif()

    if(DELAUNAY32_BUILD_EXAMPLES)
        foreach(example hello_mesh quantization constraints polygon)
            add_test(
                NAME example_${example}
                COMMAND delaunay32_${example}_example)
            set_tests_properties(
                example_${example} PROPERTIES LABELS examples)
        endforeach()
        add_test(
            NAME example_logo_polygon
            COMMAND
                delaunay32_logo_polygon_example
                "${CMAKE_CURRENT_SOURCE_DIR}/examples/data/delaunay32_logo.json"
                "${CMAKE_CURRENT_BINARY_DIR}/example-logo-polygon.svg")
        set_tests_properties(
            example_logo_polygon PROPERTIES LABELS examples)
    endif()
endif()

set(DELAUNAY32_INSTALL_TARGETS delaunay32)
if(DELAUNAY32_BUILD_EXTRAS)
    list(APPEND DELAUNAY32_INSTALL_TARGETS delaunay32_extras)
endif()
install(
    TARGETS ${DELAUNAY32_INSTALL_TARGETS}
    EXPORT delaunay32Targets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(
    FILES
        include/delaunay32/delaunay.hpp
        include/delaunay32/quantization.hpp
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/delaunay32
)
if(DELAUNAY32_BUILD_EXTRAS)
    install(
        DIRECTORY include/delaunay32/extras
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/delaunay32
    )
endif()
install(
    EXPORT delaunay32Targets
    FILE delaunay32Targets.cmake
    NAMESPACE delaunay32::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/delaunay32
)

configure_package_config_file(
    cmake/delaunay32Config.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/delaunay32Config.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/delaunay32
)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/delaunay32ConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMinorVersion
)
install(
    FILES
        "${CMAKE_CURRENT_BINARY_DIR}/delaunay32Config.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/delaunay32ConfigVersion.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/delaunay32
)
install(
    FILES LICENSE
    DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/delaunay32
)
