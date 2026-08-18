# Unit tests

## Description

Tests of functions in the PlankTOM code. Used to ensure that the functions behave
correctly, and that their behaviour does not change over time.

## Requirements

The unit tests use the pFUnit framework for Fortran. This library and instructions
on obtaining it can be found here: https://github.com/Goddard-Fortran-Ecosystem/pFUnit.
PFUnit v4.12 is required.

Additional requirements for the unit test suite are:

- CMake v3.31+
- Fortran compiler (e.g. gcc/gfortran)
- GNU make

## Building and Running

From the root directory of PlankTOM:
```bash
cd tests/unit
mkdir -p build
cd build
cmake .. -DCMAKE_PREFIX_PATH=<path-to-pfunit-install>
make
ctest --verbose
```

### Adding Unit Tests

Create a new pFUnit test file `test_myfeature.pf`:

```fortran
@test
subroutine test_my_function()
    use funit
    use my_module
    implicit none
    
    real :: result
    
    result = my_function(2.0, 3.0)
    @assertEqual(5.0, result, tolerance=1e-6)
    
end subroutine test_my_function
```

Add to `tests/CMakeLists.txt`:
```cmake
add_pfunit_ctest(test_myfeature_suite
    TEST_SOURCES test_myfeature.pf
)
```

### Unit Test Fails

1. Run specific test:
   ```bash
   cd tests/build
   ctest -R test_myfeature -V
   ```

2. Check test output for failure details

3. Debug with gdb if needed:
   ```bash
   gdb ./test_myfeature_suite
   ```
