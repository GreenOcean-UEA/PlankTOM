(enm-hali-shared-setup)=
# Shared ENM coupling install on HALI

This page is for whoever maintains the shared software that the
[ENM coupled test on HALI](../testing/enm_hali.md) uses: OASIS3-MCT, XIOS
built with OASIS, Eophis, a Python venv for them, and the trained ENM models.
Users of the test don't need any of it.

This only needs doing once, by one person.
Everything below must be readable by the other
users, so you need access to `/gpfs/data/greenocean/software`.

## 1. Session and environment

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

## 2. OASIS3-MCT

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

## 3. XIOS with OASIS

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

## 4. Python venv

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

## 5. ENM models and the job script

The user instructions copy the trained ENM models and `run_hali.sh` from
`planktom-golden`, next to `$SW` and alongside the golden outputs:

```bash
mkdir -p $SW/../planktom-golden/enm-models
cp /path/to/rf_cod_orca2_toy.joblib $SW/../planktom-golden/enm-models/
cp $PLANKTOM/tests/integration/run_hali.sh $SW/../planktom-golden/
```

Copy `run_hali.sh` again whenever it changes in the repository.

## 6. Permissions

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
{ref}`enm-hali-running` on the user page. Ideally someone else does this, to catch permission
problems.
