# ENM coupled test on HALI: step by step

This page lists the commands needed to build the OASIS/Eophis coupling stack on
HALI and run the ENM integration test. See [ENM coupled integration
testing](enm_integration.md) for background and troubleshooting.

Paths under `~/software` are suggestions; any location on `/gpfs` works.

## 1. Environment file (once)

Create `~/planktom-eophis.env`:

```bash
module purge
module add python/anaconda/2023.07/3.11.4 gcc/9.2.0 netcdf/4.7.4/parallel/gcc-openmpi hdf5/1.10.6/gcc-openmpi mpi/openmpi/4.0.3/gcc/ib

export PLANKTOM=~/PlankTOM-NEMO-V5
export OASIS_HOME=~/software/oasis3-mct
export XIOS_HOME=~/software/XIOS_OASIS
```

Source it in every new shell: `source ~/planktom-eophis.env`.

## 2. Interactive session

HALI blocks `python` on login nodes, so run steps 3–6 on a compute node:

```bash
srun -p ib --qos=ib -n 4 -t 2:00:00 --mem=16G --pty bash
source ~/planktom-eophis.env
```

## 3. PlankTOM and Python venv

```bash
git clone git@github.com:GreenOcean-UEA/PlankTOM-NEMO-V5.git $PLANKTOM
cd $PLANKTOM/tests/integration
git checkout 29-with-eophis

python -m venv venv
source venv/bin/activate
python -m pip install -U pip setuptools wheel cython
```

Install `mpi4py` against HALI's OpenMPI. Do this **before** Eophis; anaconda's
own MPICH is otherwise picked up:

```bash
MPI_PREFIX=$(dirname $(dirname $(which mpicc)))
cat > ~/mpicc-ompi-first <<EOF
#!/bin/bash
exec $MPI_PREFIX/bin/mpicc -L$MPI_PREFIX/lib "\$@"
EOF
chmod +x ~/mpicc-ompi-first
MPICC=~/mpicc-ompi-first python -m pip install --no-binary=mpi4py --no-cache-dir mpi4py
```

Check (the first should print `Open MPI v4.0.3`, the second `0 2` and `1 2`):

```bash
mpirun -np 1 python -c "from mpi4py import MPI; print(MPI.Get_library_version())"
mpirun -np 2 python -c "from mpi4py import MPI; c=MPI.COMM_WORLD; print(c.Get_rank(), c.Get_size())"
```

Make sure there is no copy in `~/.local/lib/python3.11/site-packages/mpi4py`.
If there is, delete it.

## 4. OASIS3-MCT

```bash
git clone https://gitlab.com/cerfacs/oasis3-mct.git $OASIS_HOME
cd $OASIS_HOME && git checkout OASIS3-MCT_5.0
cd util/make_dir
cp $PLANKTOM/machines/hali/oasis/make.hali .
echo "include $OASIS_HOME/util/make_dir/make.hali" > make.inc
make -f TopMakefileOasis3 pyoasis
```

Check:

```bash
ls $OASIS_HOME/BLD/lib $OASIS_HOME/BLD/include/mod_oasis.mod
source $OASIS_HOME/BLD/python/init.sh
mpirun -np 1 python -c "import pyoasis; print('pyoasis ok')"
```

## 5. XIOS with OASIS

```bash
git clone -b XIOS2 https://gitlab.in2p3.fr/ipsl/projets/xios-projects/xios.git $XIOS_HOME
cd $XIOS_HOME
cp $PLANKTOM/machines/hali/xios/arch-HALI.* arch/
./make_xios --full --prod --arch HALI --use_oasis oasis3_mct --job 4
```

Check:

```bash
ls $XIOS_HOME/bin/xios_server.exe $XIOS_HOME/lib/libxios.a $XIOS_HOME/inc/xios.mod
```

## 6. Eophis and ENM dependencies

```bash
cd $PLANKTOM/tests/integration
source venv/bin/activate
git clone https://github.com/meom-group/eophis.git ~/software/eophis
python -m pip install ~/software/eophis
python -m pip install -r $PLANKTOM/inference/requirements_enm_hub.txt
python -m pip install -r requirements.txt
```

Check that `mpi4py` was not replaced. This should still print `Open MPI v4.0.3`:

```bash
mpirun -np 1 python -c "from mpi4py import MPI; print(MPI.Get_library_version())"
```

Copy the trained model into the repository's `inference/` directory, which is
where `run_hali.sh` looks by default:

```bash
cp /path/to/rf_cod_orca2_toy.joblib $PLANKTOM/inference/
```

To keep models somewhere else, add `export ENM_DIR=/that/directory` to
`~/planktom-eophis.env`.

Leave the interactive session (`exit`).

## 7. Run the test

From a login node:

```bash
source ~/planktom-eophis.env
cd $PLANKTOM/tests/integration
sbatch --ntasks=49 run_hali.sh --eophis            # add --long-run for the 1-year run
squeue -u $USER
tail -f planktom.log
```

`run_hali.sh` picks up `OASIS_HOME` and `XIOS_HOME` from the environment, looks
for the model in `inference/` (or `$ENM_DIR` if set), and sources `$OASIS_HOME/BLD/python/init.sh` itself.

## 8. Check against the uncoupled golden outputs

The coupling only sends fields from PlankTOM to Python, so a coupled run should
give the same tracers as the uncoupled test. `--daily-output` writes the usual
daily output and compares it against the existing `golden-short`:

```bash
sbatch --ntasks=49 run_hali.sh --eophis --daily-output
```

The `*_ptrc_T.nc` comparison should pass. `ocean.output` will differ because of
the extra OASIS/Eophis start-up messages, so the script still ends with
"Integration test failed". Check the `diff` it prints shows only those lines.

## 9. ENM demo output: create its golden outputs

Without `--daily-output`, `--eophis` writes the ENM demo fields every time step
and compares against `golden-short-eophis`. The first such run fails the
comparison because that directory doesn't exist yet. If the run completed, save
its outputs as the reference:

```bash
GOLD=/gpfs/data/greenocean/planktom-golden/golden-short-eophis   # golden-long-eophis for --long-run
mkdir -p $GOLD
cp ~/scratch/ModelRuns/integration/ORCA2_* ~/scratch/ModelRuns/integration/ocean.output $GOLD/
```

Later runs are compared against this directory. To re-check an existing run
against a different reference without re-running, set `GOLDEN_DIR` and pass
`--no-run`:

```bash
GOLDEN_DIR=/path/to/golden sbatch run_hali.sh --eophis --no-run
```

## If something fails

Look in `~/scratch/ModelRuns/integration`:

| Stage | File |
|-------|------|
| Build | `planktom.log` |
| Eophis pre-run | `eophis_preprod.err`, `eophis_preprod.out` |
| Coupled run, Python side | `eophis.err`, `eophis.out` |
| Coupled run, NEMO side | `ocean.output` |

See [Troubleshooting](enm_integration.md) for common errors.
