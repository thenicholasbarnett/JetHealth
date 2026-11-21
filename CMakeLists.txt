# Jet health: kinematics, PF composition and MC response from HiForests
# (prompt vs rereco PbPb MC first). Built from nsb-sw/root-analysis.

cmake_minimum_required(VERSION 3.10)

execute_process(COMMAND hostname
    OUTPUT_VARIABLE ANALYSIS_HOSTNAME
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
if(ANALYSIS_HOSTNAME MATCHES "lxplus" AND NOT DEFINED ENV{CMSSW_BASE})
    message(FATAL_ERROR
        "This looks like lxplus (${ANALYSIS_HOSTNAME}), but cmsenv is not active.\n"
        "HTCondor builds need CMSSW GCC + CMSSW ROOT -- run cmsenv first.")
endif()

if(NOT EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/external/nsbsw/io)
    message(FATAL_ERROR
        "external/nsbsw is empty -- run: git submodule update --init")
endif()

include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/CMSSWCompat.cmake)

project(JetHealth)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)

# Some Arch ROOT builds declare a Vdt CMake dependency that isn't installed --
# prepend our cmake/ stub so it takes precedence over ROOT's FindVdt.cmake.
if(NOT DEFINED ENV{CMSSW_BASE})
    list(PREPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
endif()

find_package(ROOT REQUIRED COMPONENTS RIO Tree Hist MathCore Gpad Graf)
include(${ROOT_USE_FILE})

# Embed the found ROOT lib path as RPATH so cmsenv's LD_LIBRARY_PATH cannot
# swap in a different ROOT version at runtime
set(CMAKE_BUILD_RPATH "${ROOT_LIBRARY_DIR}")

# Shared library built from src/*.cxx. Vendored .cc files needing compilation
# should ride in via thin .cxx wrappers in src/external/ so CMake and SCRAM
# can share one glob -- header-only vendored deps need nothing here.
# ANALYSIS_DIR = repo root, for reading tracked inputs from any working dir
file(GLOB SOURCES CONFIGURE_DEPENDS src/*.cxx src/external/*.cxx)
if(SOURCES)
    add_library(analysis SHARED ${SOURCES})
    target_include_directories(analysis PUBLIC include external)
    target_compile_definitions(analysis PUBLIC STANDALONE
        ANALYSIS_DIR="${PROJECT_SOURCE_DIR}")
    target_link_libraries(analysis ${ROOT_LIBRARIES})
else()
    # header-only placeholder until src/ is populated
    add_library(analysis INTERFACE)
    target_include_directories(analysis INTERFACE include external)
    target_compile_definitions(analysis INTERFACE
        ANALYSIS_DIR="${PROJECT_SOURCE_DIR}")
    target_link_libraries(analysis INTERFACE ${ROOT_LIBRARIES})
endif()

# build each entry-point in macros/ as a standalone executable
file(GLOB MACROS CONFIGURE_DEPENDS macros/*.C macros/*.cxx)
foreach(macro ${MACROS})
    get_filename_component(name ${macro} NAME_WE)
    add_executable(${name} ${macro})
    target_link_libraries(${name} analysis)
endforeach()

# tests
enable_testing()
file(GLOB TESTS CONFIGURE_DEPENDS tests/*.cxx)
foreach(test ${TESTS})
    get_filename_component(name ${test} NAME_WE)
    add_executable(${name} ${test})
    target_link_libraries(${name} analysis)
    add_test(NAME ${name} COMMAND ${name})
    set_tests_properties(${name} PROPERTIES WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
endforeach()

# interpreted tests: root -l -b -q on each tests/*.C, no build needed
file(GLOB INTERP_TESTS CONFIGURE_DEPENDS tests/*.C)
foreach(test ${INTERP_TESTS})
    get_filename_component(name ${test} NAME_WE)
    add_test(NAME ${name} COMMAND ${ROOT_BINDIR}/root -l -b -q ${test})
    set_tests_properties(${name} PROPERTIES WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
endforeach()
