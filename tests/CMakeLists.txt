cmake_minimum_required(VERSION 3.31)
cmake_policy (SET CMP0076 NEW)

project(
    "PlankTOM tests"
    VERSION 1.0.0
    LANGUAGES Fortran)

find_package(PFUNIT REQUIRED 4.12)
enable_testing()

# Create separate test executables for each test module
add_pfunit_ctest(
    test_example_suite
    TEST_SOURCES test_example.pf
)
