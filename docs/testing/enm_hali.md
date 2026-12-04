# ENM coupled test on HALI: step by step

This page lists the commands needed to run the ENM integration test on HALI.
See [ENM coupled integration testing](enm_integration.md) for background and
troubleshooting.

The coupling stack (OASIS3-MCT, an OASIS-enabled XIOS, Eophis) and a Python
environment for it are installed once, in a shared directory:

```
/gpfs/data/greenocean/software/
├── source/
│   ├── oasis3-mct/        # OASIS3-MCT 5.0 with pyoasis      (OASIS_HOME)
│   ├── XIOS_OASIS/        # XIOS2 built with --use_oasis     (XIOS_HOME)
│   ├── eophis/            # Eophis source
│   └── venv-eophis/       # Python venv: mpi4py, eophis, ENM deps (VENV)
└── enm-models/            # trained ENM models, e.g. rf_cod_orca2_toy.joblib
```

`run_hali.sh` uses these by default. Most people only need
{ref}`enm-hali-running`. {ref}`enm-hali-shared-setup` is for whoever
maintains it.

(enm-hali-running)=
## Running the test

### 1. Get NEMO and PlankTOM

PlankTOM is built inside NEMO5-PlankTOM, which includes this repository as its
`PlankTOM-NEMO-V5` submodule. Clone it with the submodule, then put the
submodule on the ENM branch:

```bash
git clone --recurse-submodules https://github.com/GreenOcean-UEA/NEMO5-PlankTOM
cd NEMO5-PlankTOM/PlankTOM-NEMO-V5
git checkout 29-with-eophis
```

The remaining steps run inside `NEMO5-PlankTOM/PlankTOM-NEMO-V5`. The test
finds the NEMO checkout around it automatically. To use a PlankTOM clone kept
elsewhere, `export NEMO_DIR=/path/to/NEMO5-PlankTOM` before `sbatch`.

### 2. Copy the run_hali.sh script and the ENM model

```bash
cp /gpfs/data/greenocean/planktom-golden/run_hali.sh tests/integration
```

Since `run_hali.sh` looks for the model in the repository's `inference/` directory, then do:

```bash
cp /gpfs/data/greenocean/planktom-golden/enm-models/rf_cod_orca2_toy.joblib inference/
```

Alternatively, `export ENM_DIR=/gpfs/data/greenocean/planktom-golden/enm-models`
before `sbatch`.

### 3. Run

From a login node:

```bash
cd tests/integration
sbatch --ntasks=49 run_hali.sh --eophis            # add --long-run for the 1-year run
squeue -u $USER
tail -f planktom.log
```

The job loads the modules, uses the shared OASIS, XIOS and venv, builds NEMO
with OASIS and runs it coupled to the Python ENM (48 NEMO ranks + 1 Python rank).

### 4. Check against the uncoupled golden outputs

The coupling only sends fields from PlankTOM to Python, so a coupled run should
give the same tracers as the uncoupled test. `--daily-output` writes the usual
daily output and compares it against non-eophis
based `golden-short`:

```bash
sbatch --ntasks=49 run_hali.sh --eophis --daily-output
```

The `*_ptrc_T.nc` comparison should pass. `ocean.output` will differ because of
the extra OASIS/Eophis start-up messages, so the script still ends with
"Integration test failed". Check the `diff` it prints shows only those lines.

### If something fails

Look in `~/scratch/ModelRuns/integration`:

| Stage | File |
|-------|------|
| Build | `planktom.log` (in `tests/integration`) |
| Eophis pre-run | `eophis_preprod.err`, `eophis_preprod.out` |
| Coupled run, Python side | `eophis.err`, `eophis.out` |
| Coupled run, NEMO side | `ocean.output` |

See [Troubleshooting](enm_integration.md) for common errors.

### (Optional) Using your own builds

To use your own OASIS, XIOS or venv instead of the shared ones, export any of
these before `sbatch`:

```bash
export OASIS_HOME=~/software/oasis3-mct
export XIOS_HOME=~/software/XIOS_OASIS
export VENV=$PWD/venv
```

## Updating the ENM demo golden outputs

Step 3 (`--eophis` without `--daily-output`) writes the ENM demo fields every
time step and compares them against `golden-short-eophis`. Only update that
reference when it doesn't exist yet or the demo output is meant to change, and
only from a run you've checked. To save a run's outputs as the new reference:

```bash
GOLD=/gpfs/data/greenocean/planktom-golden/golden-short-eophis   # golden-long-eophis for --long-run
mkdir -p $GOLD
cp ~/scratch/ModelRuns/integration/ORCA2_* ~/scratch/ModelRuns/integration/ocean.output $GOLD/
```

To re-check an existing run against a different reference without re-running,
set `GOLDEN_DIR` and pass `--no-run`:

```bash
GOLDEN_DIR=/path/to/golden sbatch run_hali.sh --eophis --no-run
```


(enm-hali-shared-setup)=
## Setting up a shared install

This only needs doing once, by one person.
Everything below must be readable by the other
users, so you need access to `/gpfs/data/greenocean/software`.

### 1. Session and environment

HALI blocks `python` on login nodes, so use a compute node:

```bash
srun -p ib --qos=ib -n 4 -t 3:00:00 --mem=16G --pty bash

module purge
module add python/anaconda/2023.07/3.11.4 gcc/9.2.0 netcdf/4.7.4/parallel/gcc-openmpi hdf5/1.10.6/gcc-openmpi mpi/openmpi/4.0.3/gcc/ib

export SW=/gpfs/data/greenocean/software
export PLANKTOM=/path/to/your/PlankTOM-NEMO-V5     # for the machines/hali files
export OASIS_HOME=$SW/source/oasis3-mct
export XIOS_HOME=$SW/source/XIOS_OASIS
umask 0002 # new files group-writable
```

These are the same modules `run_hali.sh` loads. The venv in step 4 only works
with this Python module, so if `run_hali.sh` ever changes to a different
anaconda module, rebuild the venv.

### 2. OASIS3-MCT

**If you already have a working build** (e.g. in some other location
like `~/software/oasis3-mct`), copy it.
Its `BLD/python/init.sh` hard-codes the directory it was built in, so point it
at the new location:

```bash
cp -a ~/software/oasis3-mct $SW/source/
sed -i "s|^export PYOASIS_ROOT=.*|export PYOASIS_ROOT=$OASIS_HOME/BLD|" $OASIS_HOME/BLD/python/init.sh
sed -i "s|^setenv PYOASIS_ROOT .*|setenv PYOASIS_ROOT $OASIS_HOME/BLD|" $OASIS_HOME/BLD/python/init.csh
```

**Otherwise, build it in place:**

```bash
git clone https://gitlab.com/cerfacs/oasis3-mct.git $OASIS_HOME
cd $OASIS_HOME && git checkout OASIS3-MCT_5.0
cd util/make_dir
cp $PLANKTOM/machines/hali/oasis/make.hali .
echo "include $OASIS_HOME/util/make_dir/make.hali" > make.inc
make -f TopMakefileOasis3 pyoasis
```

Check, either way. `init.sh` should name `$SW/source/oasis3-mct/BLD`, not your
home directory:

```bash
cat $OASIS_HOME/BLD/python/init.sh
ls $OASIS_HOME/BLD/lib $OASIS_HOME/BLD/include/mod_oasis.mod
```

### 3. XIOS with OASIS

**Copy an existing build** (nothing in it depends on where it lives):

```bash
cp -a ~/software/XIOS_OASIS $SW/source/
```

**Or build it in place:**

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

### 4. Python venv

Create the venv **in its final location**. Don't copy an existing venv, because
venvs only work at the path where they were created. (This still needs to
inside the interactive mode `srun` from before).

```bash
python -m venv $SW/venv-eophis
source $SW/venv-eophis/bin/activate
python -m pip install -U pip setuptools wheel cython
```

Install `mpi4py` against HALI's OpenMPI, **before** Eophis; otherwise anaconda's
own MPICH is picked up:

```bash
MPI_PREFIX=$(dirname $(dirname $(which mpicc)))
cat > ~/mpicc-ompi-first <<EOF
#!/bin/bash
exec $MPI_PREFIX/bin/mpicc -L$MPI_PREFIX/lib "\$@"
EOF
chmod +x ~/mpicc-ompi-first
MPICC=~/mpicc-ompi-first python -m pip install --no-binary=mpi4py --no-cache-dir mpi4py
```

Then install Eophis and the ENM and test dependencies
(assuming that you have eophis already built at `~/software/eophis`).

```bash
cp -a ~/software/eophis $SW/source/     # or: git clone https://github.com/meom-group/eophis.git $SW/source/eophis
python -m pip install $SW/source/eophis
python -m pip install -r $PLANKTOM/inference/requirements_enm_hub.txt
python -m pip install -r $PLANKTOM/tests/integration/requirements.txt
```

Check. The first should print `Open MPI v4.0.3`, the second `0 2` and `1 2`, and
the third `ok`:

```bash
mpirun -np 1 python -c "from mpi4py import MPI; print(MPI.Get_library_version())"
mpirun -np 2 python -c "from mpi4py import MPI; c=MPI.COMM_WORLD; print(c.Get_rank(), c.Get_size())"
source $OASIS_HOME/BLD/python/init.sh
mpirun -np 1 python -c "import pyoasis, eophis, sklearn, xarray; print('ok')"
```

### 5. ENM model

Put any ENM models in a centralisted place. The above user
instructions assume they are stored with golden outputs in the parent
directory to `$SW` therefore:

```bash
cp /path/to/rf_cod_orca2_toy.joblib $SW/../planktom-golden/enm-models/
```

### 6. Permissions

Give the other users read access (and execute on directories and programs).
Replace `greenocean` with the Unix group the users share (`ls -ld
/gpfs/data/greenocean` shows it):

```bash
chgrp -R greenocean $SW/venv-eophis
chgrp -R greenocean $SW/source/oasis3-mct
chgrp -R greenocean $SW/source/XIOS_OASIS
chgrp -R greenocean $SW/source/eophis
chmod -R g+rX $SW/venv-eophis
chmod -R g+rX $SW/source/oasis3-mct
chmod -R g+rX $SW/source/XIOS_OASIS
chmod -R g+rX $SW/source/eophis
```

Finally, test it as a user would: in a fresh login shell, follow
{ref}`enm-hali-running`. Ideally someone else does this, to catch permission
problems.
