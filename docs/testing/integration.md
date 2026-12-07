# Integration testing

## Description

We provide integration tests for validating PlankTOM. These tests perform a full
run of the `ORCA2_ICE_PlankTOM_test` configuration for 24 hours (short) or 1 year
(long). The results of the run is then compared to a "golden" output, to check for
numerical divergences.

Comparisons are performed using the python script `tests/integration/test_outputs.py`.
The following tests are performed for all tracers:

- `test_sum`: compare the global sum of the tracer between the golden and test output.
    The test fails if the difference between them exceeds a relative tolerance.
- `test_local_diff`: perform a piecewise comparison between the golden and test tracer
    arrays. The test fails if *any* comparison exceeds a relative tolerance.

## Requirements

The integration test performs a full run of the PlankTOM model, so has the same
requirements as running normally:

- Fortran compiler (e.g. gcc/gfortran) 
- netcdf (and netcdf-fortran)
- MPI (e.g. openmpi, intelmpi)
- XIOS 2.0

The test suite has the additional requirements of Python (version >=3.6.8) with the
following packages installed into the environment:

- numpy
- xarray
- netcdf4

These are documented in `tests/integration/requirements.txt`, which can be used to
automatically install all required dependencies.

## Running integration tests

Running the integration tests is done using the `integration_test.sh` script, located
in `tests/integration`. This script:

1. Cleans up previous test artifacts
2. Compiles the test configuration
3. Runs the simulation
4. Performs the outputs of the test run to the golden outputs

The script takes the following command line arguments to perfom the test:

- `--arch`: The name of the arch file to pass to `makenemo`. Follows the same convention,
    i.e to use the file `arch_gcc-csd3`, the argument would be `--arch gcc-csd3`.
- `--ncpus`: The number of MPI ranks for performing the test run. This should match the
    value provided in the namelists of the configuration, which by default is 48.
- `--scratch`: The path in which the script will create a run directory.
- `--xios_path`: The path to the compiled xios server binary (`xios_server.exe`)
- `--data_path`: The path to the root directory of the input files to use for the
    test run.
- `--golden_data_dir`: The directory of the golden output files.

PlankTOM is built inside a NEMO checkout (NEMO5-PlankTOM, which has this
repository as its `PlankTOM-NEMO-V5` submodule). When the script is run from
that submodule it finds the NEMO checkout itself; otherwise pass it:

- `--nemo_dir`: The NEMO5-PlankTOM checkout to build and set up the run in.
    `makenemo` is called there with `-e <this repository>/ext/nemo-5`, and
    `PLANKTOM_DIR` is exported so the test configuration compiles `src/`.

There are additional keyword arguments that can change the behaviour of the script:

- `--no-run`: Skips the run and just performs the numerical comparison on the output
    files previously generated.
- `--no-cleanup`: Skips the cleanup stage of the tests.
- `--long-run`: Performs a year long test run
- `--all-keys`: Builds the config with the full set of optional cpp keys (defined
    in `integration_test.sh`) instead of the default key set in
    `cpp_ORCA2_ICE_PlankTOM_test.fcm`. This uses `makenemo`'s `--def_key` option, which
    rewrites `cpp_ORCA2_ICE_PlankTOM_test.fcm` in place; the script backs up and
    restores this file so it isn't left modified once the build finishes.
- `--container_file`: An apptainer compatible container file for running the test
    run with.
- `--eophis`: Runs NEMO coupled to a Python Ecological Niche Model through
    OASIS/Eophis. Requires an OASIS-enabled arch file. See
    [ENM coupled integration testing](enm_integration.md).
- `--enm_dir`: Directory containing the trained ENM model, used with `--eophis`.
- `--instant-output`: For the short run, write per-time-step output of the fields
    used by the ENM demo (`file_def_nemo_instant.xml`) instead of the usual daily
    output (`file_def_nemo_daily.xml`). The resulting files cannot be compared
    with daily golden outputs.

## Additional tips

### Creating new golden outputs

When performing the tests on a new machine, or after a behaviour altering change,
it is necessary to create new golden outputs. This is as simple as performing a 
test run, and then moving the relevant outputs to a new directory. Once the test run
is completed, run the commands below:
```bash
cd $SCRATCH
mkdir new_golden_output
cp integration/ORCA2_* new_golden_output
cp integration/ocean.output new_golden_output
```
Repeat this for both a long and short run (creating separate directories for both).

### Standalone use of the `test_outputs.py` script

The python script for performing the numerical comparisons can be used standalone,
assuming it is being run in a valid python environment with the required packages
installed. This can be helpful for comparing single files to each other when debugging
numerical divergences. The list of arguments to the script can be found by running
```bash
python3 test_outputs.py --help
```

### MPI reproducibility

Some MPI implementations do not guarantee reproducibility between runs, for example
due to reductions being performed in a different order. For Intel MPI, this can be
avoided by setting an environment variable before performing the test/creating a
golden output:
```bash
export I_MPI_CBWR=1
```

### Input data directory structure

The test framework assumes that the input data adhears to this directory structure:
```bash
├── Atlas
│   ├── data_1m_potential_temperature_nomask.nc
│   └── data_1m_salinity_nomask.nc
├── AtmosCO2
│   ├── atmco2cfc.dat
│   └── atmco2.dat.static
├── Bathymetry
│   └── bathy.orca.nc
├── calving.nc
├── Chlorophyll
│   └── chlorophyll.nc
├── Dust
│   ├── dust.orca.nc
│   ├── ndeposition.nc
│   └── ndeposition.orca.nc
├── EddyVisc
│   ├── ahmcoef.nc
│   ├── eddy_viscosity_2D.nc
│   └── eddy_viscosity_3D.nc
├── Forcing_1947
│   ├── era5_bulk_11_y1947.nc
│   ├── era5_bulk_12_y1947.nc
│   ├── era5_bulk_13_y1947.nc
│   ├── era5_bulk_14_y1947.nc
│   ├── era5_bulk_15_y1947.nc
│   ├── era5_bulk_23_y1947.nc
│   ├── era5_bulk_8_y1947.nc
│   ├── era5_bulk_9_y1947.nc
│   ├── sss_data_y1947.nc
│   ├── sst_data_y1947.nc
│   ├── taux_1d_y1947.nc
│   └── tauy_1d_y1947.nc
├── Forcing_1948
│   ├── era5_bulk_11_y1948.nc
│   ├── era5_bulk_12_y1948.nc
│   ├── era5_bulk_13_y1948.nc
│   ├── era5_bulk_14_y1948.nc
│   ├── era5_bulk_15_y1948.nc
│   ├── era5_bulk_23_y1948.nc
│   ├── era5_bulk_8_y1948.nc
│   ├── era5_bulk_9_y1948.nc
│   ├── sss_data_y1948.nc
│   ├── sst_data_y1948.nc
│   ├── taux_1d_y1948.nc
│   └── tauy_1d_y1948.nc
├── Geothermal
│   └── geothermal_heating.nc
├── GridCoordinates
├── Heatflow
│   ├── K1rowdrg.nc
│   └── M2rowdrg.nc
├── hydrofe.orca.nc
├── Masks
│   ├── basin_mask.nc
│   └── mask_itf.nc
├── ORCA_R2_zps_domcfg.nc
├── par.orca.nc
├── RestartFiles
│   ├── restart_ice.nc
│   ├── restart.nc
│   └── restart_trc.nc
├── resto.nc
├── River
│   ├── river.nc
│   └── river.orca.nc
├── runoff_core_monthly.nc
├── sali_ref_clim_monthly.nc
├── sdw_ecwaves_orca2.nc
├── SOZONE_atmo
│   ├── atmb14.dat
│   ├── atmc14.dat
│   └── atmco2.dat.variable
├── weights_3D_r360x180_bilin.nc
└── zdfiwm_forcing_orca2.nc
```
