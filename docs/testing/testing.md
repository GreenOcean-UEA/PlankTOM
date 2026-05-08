# Testing

## Test Suite

PlankTOM includes both unit tests and integration tests.

## Integration tests

The integration tests require running the whole model and need some setup.
See [Machine-specific Configuration of Integration Testing](machines.md).

The integration test:
1. Builds the model
2. Sets up a run directory with input files
3. Runs the model for 15 time steps (with or without SLURM)
4. Compares output files to golden references

Golden reference files are stored in `tests/golden/`:
- `ocean.output` - Main log file
- `*.nc` - NetCDF output files

### NetCDF Comparison

The integration test uses `nccmp` to compare NetCDF files:

```bash
nccmp -dfFqjS -t 2e-307 -T 1e-15 golden.nc result.nc
```

Tolerances:
- `-t 2e-307` - Absolute tolerance
- `-T 1e-15` - Relative tolerance (as a %)

### Updating Golden Files

When intentional changes affect output:

1. Verify the changes are correct
2. Run the test to generate new outputs
3. Review differences carefully
4. Copy new outputs to golden directory:
   ```bash
   cp $SCRATCH/integration/ocean.output tests/golden/
   cp $SCRATCH/integration/*.nc tests/golden/
   ```
   assuming we are in the top-level directory of the model,
   and where `$SCRATCH` is the directory where model outputs.
5. Commit updated golden files with clear explanation

## Unit Tests

Unit tests use the pFUnit framework for Fortran:

```bash
cd tests
mkdir -p build
cd build
FC=gfortran cmake -DpFUnit_DIR=/path/to/pFUnit/cmake ..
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

