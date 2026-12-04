# ENM coupled integration testing

## Description

The integration test can also be run in a coupled mode, where PlankTOM-NEMO passes
fields at runtime to one or more Python Ecological Niche Models (ENMs). The coupling
stack is:

```
PlankTOM (bgcbio.F90: send_to_python)
   └── pycpl.F90 / cpl_oasis3.F90   (Fortran side, needs key_oasis3)
         └── OASIS3-MCT
               └── Eophis           (Python side)
                     └── enm_hub.CouplingHub
                           └── ENM(s), e.g. random_forest.RandomForest
```

The test uses the demonstration ENM in `inference/predict_cod.py`, a random forest
that predicts Atlantic cod presence. PlankTOM sends it:

| Field   | Kind    | Levels | Source in `bgcbio.F90`            |
|---------|---------|--------|-----------------------------------|
| `tos`   | dynamic | 1      | surface temperature               |
| `sos`   | dynamic | 1      | surface salinity                  |
| `O2`    | dynamic | 31     | oxygen tracer                     |
| `EXP`   | dynamic | 31     | POC + GOC + HOC sinking flux      |
| `tmask` | static  | 1      | land/sea mask                     |
| `gphit` | static  | 1      | latitude                          |
| `glamt` | static  | 1      | longitude                         |

The dynamic fields are exchanged every 10800 s (3 hours). The ENM writes
`p_cod_presence` every 21600 s (6 hours) to
`cod_prediction_CouplingHub.nc` in the run directory.

:::{note}
The coupling is currently one-way: PlankTOM sends fields to Python but does not
receive anything back. The ENM therefore should not change PlankTOM's tracer
output. The pass/fail checks are the same as for the standard integration test
(see [Integration testing](integration.md)). The ENM output file is **not**
checked against a golden reference yet.
:::

## Requirements

On top of the [standard integration test requirements](integration.md):

- A Fortran and C compiler, and an MPI library. NEMO, OASIS3-MCT and XIOS must
  all be built with the **same** compiler and MPI.
- netCDF-Fortran >= 4.5.2 and netCDF-C >= 4.7.2.
- Python >= 3.10.
- **OASIS3-MCT 5.0**, built with its Python interface (`pyoasis`). See
  [Installing OASIS3-MCT](installing-oasis3-mct).
- **XIOS 2 built with OASIS support.** A standard XIOS build will not work. See
  [Installing XIOS with OASIS](installing-xios-with-oasis).
- **Eophis**, installed into the Python environment used for the test. See
  [Installing Eophis](installing-eophis).
- The Python packages in `inference/requirements_enm_hub.txt`, installed into
  the same environment.
- **`mpi4py`**, built against the same MPI library as NEMO, because the Python
  model runs as one rank of an MPMD `mpirun`.
- A trained ENM model. `predict_cod.py` expects a directory containing
  `rf_cod_orca2_toy.joblib`, which you pass with `--enm_dir`.

## Installing the coupling stack

These steps come from setting up Eophis with PlankTOM on CSD3 with Intel oneAPI
and Intel MPI. The CSD3 module names and paths are included as a worked example.
On another machine, substitute its own compiler, MPI and netCDF.

### Environment

On CSD3:

```bash
module load intel-oneapi-compilers/2022.1.0/gcc/b6zld2mz
module load intel-oneapi-mpi/2021.6.0/intel/guxuvcpm
module load netcdf-fortran/4.5.4/intel/intel-oneapi-mpi/lpmynf72
module load netcdf-c/4.8.1/intel/intel-oneapi-mpi/sbasfxmz
module load python/3.11.0-icl

python3 -m venv .eophis_venv
source .eophis_venv/bin/activate
```

Use the same modules and venv for every step below and when running the test.

(installing-oasis3-mct)=
### Installing OASIS3-MCT

Get the source and check out version 5.0:

```bash
git clone https://gitlab.com/cerfacs/oasis3-mct.git
cd oasis3-mct
git checkout OASIS3-MCT_5.0
cd util/make_dir
```

Create a machine header file in `util/make_dir`, then point `make.inc` at it.
The header sets the compilers, MPI and netCDF locations. A CSD3 example
(`make.csd3`) follows. Set `COUPLE` to the absolute path of your `oasis3-mct`
clone:

```make
#
# Include file for OASIS3-MCT on CSD3 (Intel oneAPI + Intel MPI + NetCDF)
#
###############################################################################
#
# CHAN : communication technique used in OASIS3 (MPI1/MPI2)
CHAN            = MPI1
#
# Paths for libraries, object files and binaries
#
# COUPLE : path for oasis3-mct main directory
COUPLE          := /your/path/to/oasis3-mct
#
# ARCHDIR : directory created when compiling
ARCHDIR         := $(COUPLE)/BLD
#
# MPI library
MPIDIR           = /usr/local/software/spack/spack-views/rocky8-icelake-20220710/intel-oneapi-mpi-2021.6.0/intel-2021.6.0/guxuvcpmykplbrr2e3af2yd7njqhau5e/mpi/2021.6.0
MPIBIN           = $(MPIDIR)/bin
MPI_INCLUDE      = $(MPIDIR)/include
MPILIB           = -L$(MPIDIR)/lib
MPIRUN           = $(MPIBIN)/mpirun
#
# NETCDF library
NETCDFC_INCLUDE  = /usr/local/software/spack/spack-rhel8-20210927/opt/spack/linux-rocky8-icelake/intel-2021.6.0/netcdf-c-4.8.1-sbasfxmz2csqk3tqjs24yty7rkrz75mn/include
NETCDFF_PREFIX   = /usr/local/software/spack/spack-rhel8-20210927/opt/spack/linux-rocky8-icelake/intel-2021.6.0/netcdf-fortran-4.5.4-lpmynf72aq7satyoh7nmkduiexoxgdth
NETCDFF_INCLUDE  = $(NETCDFF_PREFIX)/include
NETCDF_LIBRARY   = -L$(NETCDFF_PREFIX)/lib -lnetcdff -lnetcdf -lnetcdf -lm
#
# Compiling and other commands
MAKE        = gmake
F90         = $(MPIBIN)/mpiifort -I$(MPI_INCLUDE)
F           = $(F90)
f90         = $(F90)
f           = $(F90)
CC          = $(MPIBIN)/mpiicc -I$(MPI_INCLUDE)
LD          = $(MPIBIN)/mpiifort $(MPILIB)
# Static libraries compilation options
STATOPT     =
# Shared libraries options
DYNOPT      = -fPIC
LDDYNOPT    = -shared
AR          = ar
ARFLAGS     = -ruv
# Fortran libraries for C linking
F2C_LIBS    = -lifcore -lifcoremt -lifport -limf
#
# CPP keys and compiler options
#
CPPDEF      = -Duse_netCDF -Duse_comm_$(CHAN) -D__VERBOSE -DTREAT_OVERLAY
#
FCBASEFLAGS = -O2 -xAVX -I. -assume byterecl -mt_mpi -qopenmp
CCBASEFLAGS = -O2 -qopenmp
#
# INC_DIR : includes all *mod for each library
INC_DIR     = -I$(ARCHDIR)/include
# FLIBS : for toys when linking in local Makefile
FLIBS       = $(NETCDF_LIBRARY)
###################
#
F90FLAGS    = $(FCBASEFLAGS) $(INC_DIR) $(CPPDEF) -I$(NETCDFF_INCLUDE) -I$(NETCDFC_INCLUDE)
f90FLAGS    = $(FCBASEFLAGS) $(INC_DIR) $(CPPDEF) -I$(NETCDFF_INCLUDE) -I$(NETCDFC_INCLUDE)
FFLAGS      = $(FCBASEFLAGS) $(INC_DIR) $(CPPDEF) -I$(NETCDFF_INCLUDE) -I$(NETCDFC_INCLUDE)
fFLAGS      = $(FCBASEFLAGS) $(INC_DIR) $(CPPDEF) -I$(NETCDFF_INCLUDE) -I$(NETCDFC_INCLUDE)
CCFLAGS     = $(CCBASEFLAGS) $(INC_DIR) $(CPPDEF) -I$(NETCDFC_INCLUDE)
LDFLAGS     = $(FCBASEFLAGS)
F2C_LDFLAGS = $(F2C_LIBS)
#
#############################################################################
```

#### HALI (GNU + OpenMPI)

On HALI, NEMO is built with GNU Fortran 9.2.0 and OpenMPI 4.0.3 (see
`arch/arch-gcc-hali-oasis.fcm` and `tests/integration/run_hali.sh`). OASIS must
use the same toolchain. Load the same modules as `run_hali.sh` before building:

```bash
module purge
module add python/anaconda/2023.07/3.11.4 gcc/9.2.0 netcdf/4.7.4/parallel/gcc-openmpi hdf5/1.10.6/gcc-openmpi mpi/openmpi/4.0.3/gcc/ib
export OASIS_HOME=/your/path/to/oasis3-mct
```

Then use `make.hali` in place of `make.csd3`. A copy is in the repository at
`machines/hali/oasis/make.hali`. Copy it into `oasis3-mct/util/make_dir/`:

```make
#
# Include file for OASIS3-MCT on HALI (GNU 9.2.0 + OpenMPI 4.0.3 + NetCDF 4.7.4)
# Matches the toolchain in arch/arch-gcc-hali-oasis.fcm and run_hali.sh.
#
###############################################################################
#
# CHAN : communication technique used in OASIS3 (MPI1/MPI2)
CHAN            = MPI1
#
# Paths for libraries, object files and binaries
#
# COUPLE : path for oasis3-mct main directory (taken from $OASIS_HOME)
$(if $(OASIS_HOME),,$(error OASIS_HOME is not set; export it before running make))
COUPLE          := $(OASIS_HOME)
#
# ARCHDIR : directory created when compiling
ARCHDIR         := $(COUPLE)/BLD
#
# MPI library: OpenMPI from the mpi/openmpi/4.0.3/gcc/ib module, located via
# the mpif90 wrapper on PATH
MPIBIN          := $(shell dirname $$(which mpif90))
MPIDIR          := $(abspath $(MPIBIN)/..)
MPI_INCLUDE      = $(MPIDIR)/include
MPILIB           = -L$(MPIDIR)/lib
MPIRUN           = $(MPIBIN)/mpirun
#
# NETCDF library (same install as arch-gcc-hali*.fcm; C and Fortran share a prefix)
NETCDF_PREFIX    = /gpfs/software/hali/netcdf/4.7.4/openmpi/gcc
NETCDFC_INCLUDE  = $(NETCDF_PREFIX)/include
NETCDFF_INCLUDE  = $(NETCDF_PREFIX)/include
NETCDF_LIBRARY   = -L$(NETCDF_PREFIX)/lib -lnetcdff -lnetcdf -lm
#
# Compiling and other commands
MAKE        = gmake
F90         = $(MPIBIN)/mpif90 -I$(MPI_INCLUDE)
F           = $(F90)
f90         = $(F90)
f           = $(F90)
CC          = $(MPIBIN)/mpicc -I$(MPI_INCLUDE)
LD          = $(MPIBIN)/mpif90 $(MPILIB)
# Static libraries compilation options
STATOPT     =
# Shared libraries options (needed for the C bindings and pyoasis)
DYNOPT      = -fPIC
LDDYNOPT    = -shared
AR          = ar
ARFLAGS     = -ruv
# Fortran libraries for C linking
F2C_LIBS    = -lgfortran
#
# CPP keys and compiler options
#
CPPDEF      = -Duse_netCDF -Duse_comm_$(CHAN) -D__VERBOSE -DTREAT_OVERLAY
#
# No OpenMP: the NEMO HALI arch file does not link with -fopenmp, so an
# OpenMP-enabled OASIS would leave unresolved GOMP_* symbols at NEMO link time.
# Do not add -fdefault-real-8 here: OASIS uses explicit kinds.
FCBASEFLAGS = -O2 -I. -ffree-line-length-none
CCBASEFLAGS = -O2
#
# INC_DIR : includes all *mod for each library
INC_DIR     = -I$(ARCHDIR)/include
# FLIBS : for toys when linking in local Makefile
FLIBS       = $(NETCDF_LIBRARY)
###################
#
F90FLAGS    = $(FCBASEFLAGS) $(INC_DIR) $(CPPDEF) -I$(NETCDFF_INCLUDE) -I$(NETCDFC_INCLUDE)
f90FLAGS    = $(FCBASEFLAGS) $(INC_DIR) $(CPPDEF) -I$(NETCDFF_INCLUDE) -I$(NETCDFC_INCLUDE)
FFLAGS      = $(FCBASEFLAGS) $(INC_DIR) $(CPPDEF) -I$(NETCDFF_INCLUDE) -I$(NETCDFC_INCLUDE)
fFLAGS      = $(FCBASEFLAGS) $(INC_DIR) $(CPPDEF) -I$(NETCDFF_INCLUDE) -I$(NETCDFC_INCLUDE)
CCFLAGS     = $(CCBASEFLAGS) $(INC_DIR) $(CPPDEF) -I$(NETCDFC_INCLUDE)
LDFLAGS     = $(FCBASEFLAGS)
F2C_LDFLAGS = $(F2C_LIBS)
#
#############################################################################
```

Before building, check that:

- `which mpif90` points at the OpenMPI 4.0.3 module, and `mpif90 --version`
  reports GNU Fortran 9.2.0.
- `nf-config --version` reports netCDF-Fortran >= 4.5.2, and
  `ls /gpfs/software/hali/netcdf/4.7.4/openmpi/gcc/include/netcdf.mod` exists.
  If the Fortran library is installed under a separate prefix, set
  `NETCDFF_INCLUDE` and add a `-L` for it to `NETCDF_LIBRARY`.

`mpi4py` must be built against the same OpenMPI. The anaconda Python on HALI may
otherwise pull in a prebuilt `mpi4py` linked to a different MPI. With the modules
loaded and the venv active, build it from source:

```bash
MPICC=mpicc pip install --no-binary=mpi4py --no-cache-dir mpi4py
```

The `make.hali` file has not been tested on HALI yet.

Point `make.inc` at the header, then build OASIS with its Python interface:

```bash
echo "include /your/path/to/oasis3-mct/util/make_dir/make.csd3" > make.inc   # or make.hali
make -f TopMakefileOasis3 pyoasis
```

This produces `oasis3-mct/BLD/`, which holds the static libraries NEMO links
against, the shared libraries and C bindings, and `BLD/python/init.sh`. The NEMO
arch files expect `OASIS_HOME` to be the `oasis3-mct` directory, the one that
contains `BLD/`.

Before you use pyoasis or Eophis in any shell or job, source the OASIS Python
environment:

```bash
export OASIS_HOME=/your/path/to/oasis3-mct
source $OASIS_HOME/BLD/python/init.sh
```

(installing-xios-with-oasis)=
### Installing XIOS with OASIS

XIOS must be built against the same OASIS3-MCT build:

```bash
cd where/you/want/XIOS
git clone -b XIOS2 https://gitlab.in2p3.fr/ipsl/projets/xios-projects/xios.git XIOS_OASIS
cd XIOS_OASIS/
```

Create three arch files for your machine in `XIOS_OASIS/arch`. The CSD3 versions
are below.

`arch-CSD3.env`:

```
# Compile and runtime environment for CSD3 (Intel oneAPI + Intel MPI)
set +e

source /usr/share/Modules/init/bash
module purge

module use /usr/local/software/spack/spack-modules/icelake-20220710/linux-rocky8-icelake
module use /usr/local/software/spack/spack-modules/icelake-20211027/linux-centos8-icelake
module use /usr/local/software/spack/current/share/spack/tcl/linux-rhel7-x86_64

module load intel-oneapi-compilers/2022.1.0/gcc/b6zld2mz
module load intel-oneapi-mpi/2021.6.0/intel/guxuvcpm
module load netcdf-c/4.8.1/intel/intel-oneapi-mpi/sbasfxmz
module load netcdf-fortran/4.5.4/intel/intel-oneapi-mpi/lpmynf72
```

`arch-CSD3.fcm`:

```
################################################################################
####################                Projet XIOS               ###################
################################################################################

%CCOMPILER      mpicc
%FCOMPILER      mpif90
%LINKER         mpif90 -nofor-main

%BASE_CFLAGS    -std=c++11 -D__XIOS_EXCEPTION
%PROD_CFLAGS    -O3 -D BOOST_DISABLE_ASSERTS
%DEV_CFLAGS     -g -traceback
%DEBUG_CFLAGS   -DBZ_DEBUG -g -traceback -fno-inline

%BASE_FFLAGS    -D__NONE__
%PROD_FFLAGS    -O3
%DEV_FFLAGS     -g -O2 -traceback
%DEBUG_FFLAGS   -g -traceback

%BASE_INC       -D__NONE__
%BASE_LD        -lstdc++

%CPP            mpicc -EP
%FPP            cpp -P
%MAKE           gmake
```

`arch-CSD3.path`. Replace `/your/path/to/oasis3-mct` with your OASIS location:

```
NETCDFC_PREFIX="/usr/local/software/spack/spack-rhel8-20210927/opt/spack/linux-rocky8-icelake/intel-2021.6.0/netcdf-c-4.8.1-sbasfxmz2csqk3tqjs24yty7rkrz75mn"
NETCDFF_PREFIX="/usr/local/software/spack/spack-rhel8-20210927/opt/spack/linux-rocky8-icelake/intel-2021.6.0/netcdf-fortran-4.5.4-lpmynf72aq7satyoh7nmkduiexoxgdth"

NETCDF_INCDIR="-I${NETCDFC_PREFIX}/include -I${NETCDFF_PREFIX}/include"
NETCDF_LIBDIR="-L${NETCDFF_PREFIX}/lib -L${NETCDFC_PREFIX}/lib"
NETCDF_LIB="-lnetcdff -lnetcdf"

MPI_INCDIR=""
MPI_LIBDIR=""
MPI_LIB=""

HDF5_INCDIR=""
HDF5_LIBDIR=""
HDF5_LIB=""

BOOST_INCDIR=""
BOOST_LIBDIR=""
BOOST_LIB=""

BLITZ_INCDIR=""
BLITZ_LIBDIR=""
BLITZ_LIB=""

OASIS_INCDIR="-I/your/path/to/oasis3-mct/BLD/include -I/your/path/to/oasis3-mct/BLD/build-shared/lib/cbindings"
OASIS_LIBDIR="-L/your/path/to/oasis3-mct/BLD/lib"
OASIS_LIB="-loasis.cbind -lpsmile.MPI1 -lscrip -lmct -lmpeu"
```

:::{note}
**HALI:** ready-made `arch-HALI.env`, `arch-HALI.fcm` and `arch-HALI.path` files
for GNU 9.2.0 + OpenMPI 4.0.3 are in `machines/hali/xios/`. Copy them into
`XIOS_OASIS/arch/`, export `OASIS_HOME`, and build with `--arch HALI`.
`machines/hali/README.md` gives the full build order.
:::

Then compile, passing the arch name (the part after `arch-`) and enabling OASIS.
On HALI, `arch-HALI.path` takes the OASIS location from `OASIS_HOME`, so export
it first. Use the same `oasis3-mct` directory you built above:

```bash
cd /path/to/XIOS_OASIS
cp /path/to/PlankTOM-NEMO-V5/machines/hali/xios/arch-HALI.* arch/
export OASIS_HOME=/your/path/to/oasis3-mct   # the directory containing BLD/
./make_xios --full --prod --arch HALI --use_oasis oasis3_mct
export set XIOS_HOME="`pwd`/bin"
```

On CSD3, the OASIS paths are written directly into `arch-CSD3.path`, so build
with `--arch CSD3` instead.

#### Checking the XIOS build

A successful build creates these files under `XIOS_OASIS/`:

| Path | What it is | Used for |
|------|------------|----------|
| `bin/xios_server.exe` | standalone XIOS server | copied into the run directory |
| `lib/libxios.a` | XIOS library | linked into NEMO (`opa`) |
| `inc/*.mod` | Fortran module files (e.g. `xios.mod`) | compiling NEMO's I/O code |

Check that they exist, and that OASIS was compiled in:

```bash
cd /path/to/XIOS_OASIS
ls bin/xios_server.exe lib/libxios.a inc/xios.mod
nm bin/xios_server.exe | grep -i -m 5 oasis
```

The `nm` command should list some OASIS symbols. If it prints nothing, XIOS was
built without `--use_oasis oasis3_mct`. Rebuild it with `--full`.

#### Pointing NEMO and the test at this build

Two settings refer to this XIOS build. Both must point at the **same** build:

| Setting | Value | Read by | Purpose |
|---------|-------|---------|---------|
| `XIOS_HOME` environment variable | `/path/to/XIOS_OASIS` | `arch/arch-gcc-hali-oasis.fcm`, `arch/arch-gcc-csd3-oasis.fcm` | adds `-I$XIOS_HOME/inc` and `-L$XIOS_HOME/lib -lxios` when `makenemo` compiles and links NEMO |
| `--xios_path` argument to `integration_test.sh` | `/path/to/XIOS_OASIS/bin` | `run/create_setup_data.sh` | checks the directory exists, then lists `$XIOS_PATH/xios_server.exe` in the generated `setUpData_integration.dat` so it is copied into the run directory |

`XIOS_HOME` must be exported in the shell that runs `integration_test.sh`,
because that script calls `makenemo`. `--xios_path` is just a command-line
argument. For example:

```bash
export XIOS_HOME=/path/to/XIOS_OASIS
./integration_test.sh ... --xios_path $XIOS_HOME/bin ...
```

On HALI, `run_hali.sh --eophis` reads `XIOS_HOME`, exports it for the build, and
passes `--xios_path $XIOS_HOME/bin` for you.

:::{note}
The test configuration's `iodef.xml` sets `using_server` to `false`, so XIOS runs
in "attached" mode inside the NEMO processes. `xios_server.exe` is copied into the
run directory but is not launched. The XIOS code that actually runs is the
`libxios.a` linked into `opa` via `XIOS_HOME`. A wrong `XIOS_HOME` therefore
matters more than a wrong `--xios_path`.
:::

If you rebuild XIOS, rebuild NEMO as well so that it links the new `libxios.a`.
The integration test does a clean build by default, unless you pass
`--no-cleanup`.

(installing-eophis)=
### Installing Eophis

With the venv active:

```bash
cd where/you/want/eophis
git clone https://github.com/meom-group/eophis.git
cd eophis
pip install .
```

Then install the ENM hub dependencies from the PlankTOM repository:

```bash
pip install -r inference/requirements_enm_hub.txt
```

### Testing interactively

To try Eophis by hand, use an interactive compute node rather than a login node.
On CSD3:

```bash
sintr -A <your-account> -p icelake -N1 -n1 -t 1:0:0 --qos=INTR
```

## Building NEMO with OASIS

The test configuration `ORCA2_ICE_PlankTOM_test` enables `key_oasis3` in
`cfgs/ORCA2_ICE_PlankTOM_test/cpp_ORCA2_ICE_PlankTOM_test.fcm`, so the build must
link against OASIS. Use an arch file that defines `%OASIS_INC` and `%OASIS_LIB`
and adds them to `%USER_INC` / `%USER_LIB`. Two are provided:

| Machine | Arch file                      | `--arch` value    |
|---------|--------------------------------|-------------------|
| CSD3    | `arch/arch-gcc-csd3-oasis.fcm` | `gcc-csd3-oasis`  |
| HALI    | `arch/arch-gcc-hali-oasis.fcm` | `gcc-hali-oasis`  |

Both arch files take the library locations from environment variables, so export
these before building:

```bash
export OASIS_HOME=/your/path/to/oasis3-mct   # contains BLD/
export XIOS_HOME=/your/path/to/XIOS_OASIS     # XIOS built with --use_oasis
```

`makenemo` itself is called as usual (see [Building](../building.md)):

```bash
makenemo -n 'CONFIG' -m '<arch_my_machine>' -j 8 -e '<PlankTOM_DIR>'
```

The integration test script does this for you.

:::{warning}
Because `key_oasis3` is in the test config's cpp file, a non-OASIS arch file such
as `gcc-hali` will no longer build the test configuration, even without
`--eophis`.
:::

## Running the ENM integration test

Use the same `tests/integration/integration_test.sh` script as before, with two
extra arguments:

- `--eophis`: enables coupled mode. NEMO runs alongside `predict_cod.py` instead
    of on its own.
- `--enm_dir <path>`: the directory containing the trained ENM model
    (`rf_cod_orca2_toy.joblib`). This is passed to `predict_cod.py` as
    `--model-dir`.

Run the test from `tests/integration`, in a shell or job that has the modules,
the venv and the OASIS Python environment loaded. For example, on CSD3:

```bash
cd tests/integration
source /your/path/to/.eophis_venv/bin/activate
export OASIS_HOME=/your/path/to/oasis3-mct
export XIOS_HOME=/your/path/to/XIOS_OASIS
source $OASIS_HOME/BLD/python/init.sh

./integration_test.sh \
  --arch gcc-csd3-oasis \
  --ncpus 49 \
  --scratch /your/path/to/test_PlankTOM \
  --xios_path $XIOS_HOME/bin \
  --data_path /path/to/PlankTOM-input-files-V5 \
  --golden_data_dir /path/to/csd3_short_golden_eophis \
  --eophis \
  --enm_dir /path/to/enm-models
```

:::{warning}
`integration_test.sh` only accepts space-separated arguments (`--arch gcc-csd3-oasis`,
not `--arch=gcc-csd3-oasis`). The golden directory flag is `--golden_data_dir`.
:::

### What the script does in coupled mode

After the usual build and run-directory setup, the script:

1. Checks that `inference/enm_hub.py` exists, then copies `inference/*.py` into
   the run directory.
2. Deletes any stale `namcouple*` files from the run directory.
3. **Preproduction:** runs Eophis on its own on one rank:

   ```bash
   mpirun -np 1 python3 ./predict_cod.py --mode coupling --exec preprod \
       --model-dir $ENM_DIR --config-dir $modelDir
   ```

   This reads the run length from `namelist_ref` and writes the OASIS `namcouple`
   and the Eophis namelist (`eophis_nml`) that NEMO reads at startup. Its logs are
   saved as `eophis_preprod.out` / `eophis_preprod.err`.
4. **Production:** runs NEMO and the Python model together as one MPMD job:

   ```bash
   mpirun -np $((NCPUS-1)) ./opa : -np 1 python3 ./predict_cod.py \
       --mode coupling --exec prod --model-dir $ENM_DIR --config-dir $modelDir
   ```

5. Compares `ocean.output` and `*_ptrc_T.nc` against the golden directory, as in
   the standard test.

### Choosing `--ncpus`

In coupled mode `--ncpus` is the **total** number of MPI ranks, and one of them
runs Python. NEMO gets `NCPUS - 1` ranks. The test config sets `jpni = jpnj = 0`,
so NEMO picks its domain decomposition from the rank count. To keep the same
48-rank decomposition as the uncoupled test, pass `--ncpus 49` and request 49
tasks from the scheduler.

### Output files and golden outputs

By default the short run writes daily output (`file_def_nemo_daily.xml`), the same
as the uncoupled test. Pass `--instant-output` to write the ENM demo fields (`tos`,
`sos`, `O2`, `EXP`) at every time step instead (`file_def_nemo_instant.xml`). Use
this to check the ENM against a NetCDF replay, for example.

Which golden outputs to compare against:

- **Daily output:** compare against the uncoupled golden outputs. The coupling
  only sends fields from PlankTOM to Python, so the `*_ptrc_T.nc` files should
  match when NEMO runs on the same number of ranks (`--ncpus 49`). `ocean.output`
  will still differ because of the extra OASIS/Eophis start-up messages.
- **Per-time-step output:** the files have different names and contents, so they
  need their own golden directory (for example `golden-short-eophis`). Create it
  as described in "Creating new golden outputs" in
  [Integration testing](integration.md).

## HALI example

For a command-by-command setup on HALI, see
[ENM coupled test on HALI: step by step](enm_hali.md).

`tests/integration/run_hali.sh` supports coupled runs through an `--eophis` flag.
When the flag is given, the script:

- switches the arch to `gcc-hali-oasis`
- sets `--ncpus 49` (48 NEMO ranks and 1 Python rank)
- passes `--instant-output` and uses the golden directory `golden-short-eophis`
  (or `golden-long-eophis` with `--long-run`) under
  `/gpfs/data/greenocean/planktom-golden/`. With `--daily-output` it keeps the
  daily output and compares against the uncoupled `golden-short` instead.
- exports `XIOS_HOME` for the OASIS-enabled XIOS and sets `--xios_path` to its
  `bin` directory
- exports `OASIS_HOME` and sources `$OASIS_HOME/BLD/python/init.sh`
- activates the Python venv at `$VENV`
- passes `--eophis --enm_dir $ENM_DIR` to `integration_test.sh`

`OASIS_HOME`, `XIOS_HOME` and the Python venv (`VENV`) default to the shared
install under `/gpfs/data/greenocean/software`. Export any of them before
submitting to use your own builds. The ENM model is taken from the repository's
`inference/` directory unless `ENM_DIR` is set. The script header requests 48
tasks, so override it on the `sbatch` command line:

```bash
cd tests/integration
sbatch --ntasks=49 run_hali.sh --eophis
```

The script stops before building if fewer than 49 tasks are allocated, if
`OASIS_HOME` has no `BLD/`, if there is no `xios_server.exe` under
`XIOS_HOME/bin`, or if the ENM directory or its `rf_cod_orca2_toy.joblib` is
missing. Because the header also
sets `--ntasks-per-node=48`, SLURM spreads the 49 tasks over two nodes.

The script activates `venv/` in `tests/integration`. That venv must contain
Eophis, `mpi4py` and `inference/requirements_enm_hub.txt`.

## Troubleshooting

All of these files are in the run directory (`$SCRATCH/integration`):

- `eophis_preprod.out`, `eophis_preprod.err`: preproduction logs. If `namcouple`
  or `eophis_nml` is missing, look here first.
- `eophis.out`, `eophis.err`: Python-side logs from the production run.
- `ocean.output`: NEMO log. Look for the `init_python_coupling` section, which
  lists the exchanged fields.
- `nout.000000`, `debug.*`: OASIS logs.

Common failures:

- **Link errors for `mod_oasis` or `oasis_*` symbols at build time:** `OASIS_HOME`
  is unset or wrong, or OASIS was built with a different compiler or MPI. Fortran
  `.mod` files are compiler-specific, so an OASIS built with `mpiifort` cannot be
  used from a NEMO build that uses gfortran.
- **`ModuleNotFoundError: pyoasis` (or Eophis failing to import OASIS):**
  `$OASIS_HOME/BLD/python/init.sh` was not sourced in the job, or OASIS was built
  without the `pyoasis` target.
- **`mpi4py was built with MPICH` followed by `PMI_Get_appnum returned -1`, and
  `mpirun` reports the last rank exiting with code 15:** the Python rank failed
  in `MPI_Init`. The venv's `mpi4py` uses a different MPI library from the
  `mpirun` launching the job. This usually happens with a prebuilt `mpi4py`
  from pip or conda that comes with its own MPICH. Rebuild it against the
  machine's MPI, with the same modules loaded:

  ```bash
  pip uninstall -y mpi4py mpich impi_rt
  MPICC=$(which mpicc) pip install --no-binary=mpi4py --no-cache-dir mpi4py
  python -c "from mpi4py import MPI; print(MPI.Get_library_version())"
  ```

  The last command should report the same MPI as `mpirun --version` (for
  example Open MPI 4.0.3 on HALI).

  **Anaconda Python (all Python modules on HALI):** anaconda ships its own
  MPICH in its `lib/` directory and puts that directory first on the link line
  when building extensions. `mpi4py` then links against anaconda's
  `libmpi.so.12` even when `MPICC` is OpenMPI's, and fails at import with
  `undefined symbol: ompi_mpi_logical8`. Use a small wrapper so that OpenMPI's
  library directory is searched first:

  ```bash
  MPI_PREFIX=$(dirname $(dirname $(which mpicc)))   # e.g. /gpfs/software/hali/openmpi/4.0.3/gcc-ib
  cat > ~/mpicc-ompi-first <<EOF
  #!/bin/bash
  exec $MPI_PREFIX/bin/mpicc -L$MPI_PREFIX/lib "\$@"
  EOF
  chmod +x ~/mpicc-ompi-first
  MPICC=~/mpicc-ompi-first python -m pip install --no-binary=mpi4py --no-cache-dir --force-reinstall mpi4py
  ```

  Check with `ldd` on `mpi4py`'s `MPI.*.so`. It should list `libmpi.so.40`
  from the OpenMPI install, not anaconda's `libmpi.so.12`. Also make sure there
  is no stray copy in `~/.local/lib/python3.*/site-packages/mpi4py`, which can
  shadow the venv's copy.

  On HALI, the plain `python` command is blocked on login nodes ("Please start
  an interactive session"). Either activate the venv first, or build from an
  interactive session, for example
  `srun -p ib --qos=ib -n 1 -t 1:00:00 --mem=8G --pty bash`.
- **`init_python_coupling : key_oasis3 disabled`:** the build did not include
  `key_oasis3`.
- **`send_to_python : unrecognized variable name`:** PlankTOM sends a field that
  the ENM does not request. Every `send_to_python` call in `bgcbio.F90` must match
  an input `Variable` in `predict_cod.py`.
- **The run hangs at startup:** NEMO is usually blocked in OASIS waiting for the
  Python rank. Check `eophis.err` for a Python exception (for example a bad
  `--enm_dir`, which makes loading the model fail), and check that `namcouple` was
  regenerated by preproduction for this run length. Also check that the XIOS in
  `--xios_path` was built with `--use_oasis`.
- **`integration_test.sh` hangs before doing anything:** an argument was not
  recognised, for example `--arch=...` or `--golden_dir`. Use the exact
  space-separated flag names listed above.

## Testing an ENM without NEMO

`predict_cod.py` can also replay the same ENM against PlankTOM NetCDF output that
already exists, using `NetCDFHub`. This needs no OASIS or MPI coupling, so it is a
quick way to check ENM changes before running a coupled job:

```bash
cd inference
python3 predict_cod.py --mode netcdf --model-dir /path/to/enm-models \
    --data-dir /path/to/planktom/output
```

This writes `cod_prediction_NetCDFHub.nc` to the data directory. See the
[enm_hub API reference](../api/enm_hub.rst) for the hub and ENM classes.
