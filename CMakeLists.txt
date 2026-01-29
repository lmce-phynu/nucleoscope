#-------------------------------------------------
# CMake related variables
cmake_minimum_required(VERSION 3.19)
set(CMAKE_USER_MAKE_RULES_OVERRIDE "CMakeInitFlags.cmake")

#-------------------------------------------------
# Global project definitions and options
project(nucleoscope
        VERSION 0.1.0
        DESCRIPTION "A sampler of nucleons positions from a nuclear state"
        LANGUAGES CXX
        )

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)

#-------------------------------------------------
# Find external dependencies
find_package(BLAS)
find_package(LAPACK)
find_package(HDF5 COMPONENTS C CXX)

#-------------------------------------------------
# Define cache variables for ARMADILLO dependencies
set(ARMADILLO_INCDIR $ENV{ARMADILLO_INCDIR} CACHE PATH
    "Path to Armadillo include directory")
set(ARMADILLO_LIBDIR $ENV{ARMADILLO_LIBDIR} CACHE PATH
    "Path to the directory containing the Armadillo library")

#-------------------------------------------------
# Define path to embedded dependencies
set(RYML_INCDIR  ${PROJECT_SOURCE_DIR}/external/rapidyaml-0.3.0/src)
set(C4_INCDIR    ${PROJECT_SOURCE_DIR}/external/rapidyaml-0.3.0/ext/c4core/src)

#-------------------------------------------------
# Define compile rules for embedded libraries
add_subdirectory(external)

#-------------------------------------------------
# Define compile rules for this project main and library
add_subdirectory(src)

#-------------------------------------------------
# Define compile rules for tests
add_subdirectory(tests)

