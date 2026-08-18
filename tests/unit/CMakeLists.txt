cmake_minimum_required(VERSION 3.31)
cmake_policy (SET CMP0076 NEW)

project(
    "PlankTOM tests"
    VERSION 1.0.0
    LANGUAGES Fortran)

find_package(pFUnit REQUIRED 4.12)
enable_testing()

# Add include directories relative to installation
include_directories("${pFUnit_DIR}/installed/PFUNIT-4.12/include")
include_directories("${pFUnit_DIR}/installed/GFTL_SHARED-1.10/include/v1")

# Stub modules that replace NEMO dependencies for unit testing
add_library(oce_trc_stub stubs/oce_trc.f90)

# Add the relevant modules
add_library(utils ../../../PlankTOM/utils.f90)
target_link_libraries(utils oce_trc_stub)

# Create separate test executables for each test module
add_pfunit_ctest(
    test_simple_suite
    TEST_SOURCES test_simple.pf
)

add_pfunit_ctest(
    test_utils_suite
    TEST_SOURCES test_utils.pf
    LINK_LIBRARIES utils
)