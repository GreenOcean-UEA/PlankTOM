# ENM coupled test on HALI: step by step

This page lists the commands needed to run the ENM integration test on HALI.
See [ENM coupled integration testing](enm_integration.md) for background and
troubleshooting.

The coupling stack (OASIS3-MCT, an OASIS-enabled XIOS, Eophis), a Python
environment for it, the ENM models and the golden outputs are installed once,
in shared directories:

```
/gpfs/data/greenocean/
├── software/
│   ├── source/
│   │   ├── oasis3-mct/      # OASIS3-MCT 5.0 with pyoasis          (OASIS_HOME)
│   │   ├── XIOS_OASIS/      # XIOS2 built with --use_oasis         (XIOS_HOME)
│   │   └── eophis/          # Eophis source
│   └── venv-eophis/         # Python venv: mpi4py, eophis, ENM deps (VENV)
└── planktom-golden/
    ├── run_hali.sh          # the HALI job script
    ├── enm-models/          # trained ENMs, e.g. rf_cod_orca2_toy.joblib
    └── golden-*/            # reference outputs
```

`run_hali.sh` uses these by default, so you don't need to build anything. How
they were installed is in
[Shared ENM coupling install on HALI](../admin/hali_enm_install.md), for
whoever maintains them.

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
