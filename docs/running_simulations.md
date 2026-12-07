# Running Simulations

This page takes you from nothing to a running PlankTOM simulation. PlankTOM is
not a standalone model: it is built into the NEMO 5 ocean model, so you need
both codes.

There are two routes:

- **GreenOcean members on HALI (recommended if you have access):** use
  [NEMO5-PlankTOM](https://github.com/GreenOcean-UEA/NEMO5-PlankTOM), a private
  copy of NEMO 5 that already contains the PlankTOM configurations, a HALI arch
  file, the run scripts, and this repository as a submodule.

- **Everyone else:** use the public NEMO 5 release with this repository, as
  described in [Coupling NEMO5 with PlankTOM](coupling/nemo5.md).

If you haven't used GitHub before see: [setting up GitHub](user/github_setup.md).

## 1. Get the code

### On HALI: NEMO5-PlankTOM

```bash
git clone --recurse-submodules https://github.com/GreenOcean-UEA/NEMO5-PlankTOM.git
cd NEMO5-PlankTOM
export PLANKTOM_DIR=$(realpath PlankTOM-NEMO-V5)
```

`--recurse-submodules` also clones PlankTOM into `PlankTOM-NEMO-V5/`. If you
forgot it, run `git submodule update --init` inside `NEMO5-PlankTOM`.

The submodule is pinned to the PlankTOM commit NEMO5-PlankTOM was last updated
with. To work on the latest PlankTOM instead, or on a branch:

```bash
cd PlankTOM-NEMO-V5
git checkout main && git pull     # or: git checkout <branch>
cd ..
```

`PLANKTOM_DIR` must be set (to an absolute path) whenever you build: the
configurations' cpp files read PlankTOM's sources from `%PLANKTOM_DIR/src`. Add
the `export` line to your `~/.bashrc` to make that permanent.

### Elsewhere: NEMO 5 and PlankTOM separately

```bash
git clone https://forge.nemo-ocean.eu/nemo/nemo.git -b 5.0.2 NEMO5
git clone https://github.com/GreenOcean-UEA/PlankTOM.git
export PLANKTOM_DIR=$(realpath PlankTOM)
```

Then add a PlankTOM configuration to NEMO: `cfgs/nemo-5/ORCA2_ICE_PlankTOM` in
this repository is a starting point, and
[Coupling NEMO5 with PlankTOM](coupling/nemo5.md) lists the lines its cpp file
needs. You will also need an arch file for your machine (see NEMO's `arch/`
directory). The run scripts in the rest of this page are only in
NEMO5-PlankTOM.

## 2. Build

On HALI, build on a compute node with the same modules the runs use:

```bash
srun -p ib --qos=ib -n 8 -t 1:00:00 --pty bash
module purge
module add gcc/9.2.0 netcdf/4.7.4/parallel/gcc-openmpi hdf5/1.10.6/gcc-openmpi mpi/openmpi/4.0.3/gcc/ib

cd NEMO5-PlankTOM
export PLANKTOM_DIR=$(realpath PlankTOM-NEMO-V5)
./makenemo -n ORCA2_ICE_PlankTOM -m gcc-hali -j 8 -e "$PLANKTOM_DIR/ext/nemo-5"
```

`-e` must be an absolute path. It points makenemo at PlankTOM's modified copies
of NEMO source files, which replace NEMO's own. A successful build ends with
`cfgs/ORCA2_ICE_PlankTOM/BLD/bin/nemo.exe`. Use
`-n ORCA2_ICE_PlankTOM_test` for the short test configuration.

To rebuild from scratch, add `clean` to the same command first:
`./makenemo -n ORCA2_ICE_PlankTOM -m gcc-hali clean`.

## 3. Set up and launch a run

The run scripts are in `NEMO5-PlankTOM/run`. You need the PlankTOM input files
(forcing, restarts, atmospheric CO2 and so on) in a directory of your own, for
example `~/scratch/PlankTOM-input-files-V5`.

### Create the setup data

```bash
cd run
./create_setup_data.sh <name> <basedir> <breakdown_parms> <model_data> <model_code> <xios_path> [config_name] [iodef_file]
```

| Argument | What it is |
|----------|-----------|
| `name` | Names the output file, `setUpData_<name>.dat` |
| `basedir` | Where model runs are saved, e.g. `~/scratch/ModelRuns` |
| `breakdown_parms` | The breakdown parameters file, e.g. `$PWD/breakdown/breakdown_parms` |
| `model_data` | Directory of PlankTOM input files |
| `model_code` | The NEMO5-PlankTOM directory |
| `xios_path` | Directory containing `xios_server.exe` |
| `config_name` | Configuration to run (default `ORCA2_LIM_PlankTOM`, so pass it) |
| `iodef_file` | Output definition file (default `file_def_nemo.xml`) |

`./create_setup_data.sh --help` also lists named versions of these options. For
example, on HALI:

```bash
./create_setup_data.sh myrun ~/scratch/ModelRuns $PWD/breakdown/breakdown_parms \
    /gpfs/data/greenocean/planktom-golden/PlankTOM-input-files-V5 $PWD/.. \
    /gpfs/software/ada/xios/2.0/gcc-openmpi/trunk/bin ORCA2_ICE_PlankTOM
```

This writes `setUpData_myrun.dat`. Edit it to set the run years, CO2 scenario
and so on.

### Launch the run

```bash
./setUpRun.sh setUpData_myrun.dat <version>_<initials>_<simulation>
```

The run ID has three parts separated by underscores, for example
`TOM12_AB_TEST`. `setUpRun.sh` creates the run directory under `basedir`,
links in the inputs and submits the job with `sbatch`.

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
