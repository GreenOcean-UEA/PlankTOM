# Running Simulations

## Setup Process

PlankTOM uses a helper script system to set up model runs:

### 1. Create Setup Data

```bash
cd run
./create_setup_data.sh <run_name> <scratch_dir> <setup_dir> <data_files_dir> <base_dir> <config_name>
```

Example:
```bash
./create_setup_data.sh myrun ~/scratch/ModelRuns/ $PWD ~/scratch/PlankTOM-input-files $PWD/.. ORCA2_LIM_PlankTOM
```

This generates a `setUpData_myrun.dat` file with all paths and parameters.

### 2. Launch the Run

```bash
./setUpRun.sh setUpData_myrun.dat myrun
```

## Integration Testing

The test suite provides automated testing:

```bash
cd tests/integration
./integration_test.sh
```

Options:
- `--no-run` - Skip the run, only check outputs
- `--no-cleanup` - Keep previous model run directory
- `--long-run` - Use the long version of the test

For details about configuring SLURM and other HPC-specific settings, see the testing machines page: [machines.md](testing/machines.md)


## Output Files

After a successful run, you'll find:

- `ocean.output` - Main model log file
- `*_grid_T.nc` - Temperature grid output
- `*_grid_U.nc` - U-velocity grid output
- `*_grid_V.nc` - V-velocity grid output
- `*_grid_W.nc` - W-velocity grid output
- `*_icemod.nc` - Sea ice output
- `*_ptrc_T.nc` - Biogeochemical tracer output (PlankTOM)
- `restart_*.nc` - Restart files for continuing runs

## Monitoring Runs

### Check Progress

```bash
tail -f ocean.output
```

Look for the time step counter to track progress.

### Check for Errors

```bash
grep -i "E R R O R" ocean.output
```

### Performance Metrics

The `ocean.output` file contains timing information showing computational cost per timestep and per model component.

## Restart Runs

To continue from a previous run:

1. Ensure restart files exist: `restart_*.nc`
2. Update `namelist_cfg`:
   ```fortran
   &namrun
      nn_it000 = 5476  ! Start from next timestep
      nn_rstctl = 2    ! Read restart files
   /
   ```
3. Re-run setup and launch

## Troubleshooting

### Build Failures

- Check architecture file paths
- Verify all dependencies are installed
- Review compile output for missing libraries

### Runtime Errors

- Check `ocean.output` for error messages
- Verify input data files are accessible
- Check namelist parameters for consistency
- Ensure sufficient disk space for output

### Performance Issues

- Adjust MPI process count
- Check domain decomposition in `namelist_cfg`
- Monitor I/O performance (XIOS settings)
