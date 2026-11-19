# Jet health: kinematics, PF composition and MC response from HiForests
# (prompt vs rereco PbPb MC first).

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
file(GLOB SOURCES CONFIGURE_DEPENDS src/*.cxx src/external/*.cxx)
if(SOURCES)
    add_library(jethealth SHARED ${SOURCES})
    target_include_directories(jethealth PUBLIC include cfg external)
    target_compile_definitions(jethealth PUBLIC STANDALONE JETHEALTH_DIR="${PROJECT_SOURCE_DIR}")
    target_link_libraries(jethealth ${ROOT_LIBRARIES})
else()
    # header-only placeholder until src/ is populated
    add_library(jethealth INTERFACE)
    target_include_directories(jethealth INTERFACE include cfg external)
    target_link_libraries(jethealth INTERFACE ${ROOT_LIBRARIES})
endif()

# build each entry-point in macros/ as a standalone executable
file(GLOB MACROS CONFIGURE_DEPENDS macros/*.C macros/*.cxx)
foreach(macro ${MACROS})
    get_filename_component(name ${macro} NAME_WE)
    add_executable(${name} ${macro})
    if(SOURCES)
        target_link_libraries(${name} jethealth)
    else()
        target_include_directories(${name} PRIVATE include cfg external)
        target_link_libraries(${name} ${ROOT_LIBRARIES})
    endif()
endforeach()

# tests
enable_testing()
file(GLOB TESTS CONFIGURE_DEPENDS tests/*.cxx)
foreach(test ${TESTS})
    get_filename_component(name ${test} NAME_WE)
    add_executable(${name} ${test})
    if(SOURCES)
        target_link_libraries(${name} jethealth)
    else()
        target_include_directories(${name} PRIVATE include cfg external)
        target_link_libraries(${name} ${ROOT_LIBRARIES})
    endif()
    add_test(NAME ${name} COMMAND ${name})
    set_tests_properties(${name} PROPERTIES WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
endforeach()
