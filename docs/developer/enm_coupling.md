# How the ENM coupling works

This page explains how PlankTOM-NEMO passes fields to the Python ENMs at runtime.
To write an ENM, you only need [Writing an ENM](../writing_enms.md).

## Overview

```
PlankTOM (bgcbio.F90: send_to_python)
   └── pycpl.F90 / eophis_def.F90 / cpl_oasis3.F90   (Fortran side, key_oasis3)
         └── OASIS3-MCT
               └── Eophis                              (Python side)
                     └── enm_hub.CouplingHub
                           └── ENM(s), e.g. random_forest.RandomForest
```

NEMO and Python run as one MPMD MPI job: NEMO on N ranks and one Python rank.
OASIS3-MCT moves the fields between them. Eophis is a Python library that
configures OASIS from the Python side, so the exchanges are defined once, by the
ENMs, rather than in both codes.

The coupling is one-way: PlankTOM sends fields to Python and receives nothing
back.

## Two phases

Eophis runs in two phases. The integration test runs both (see
[What the script does in coupled mode](../testing/enm_integration.md)).

1. **Preproduction** (`--exec preprod`, Python only, one rank).
   `CouplingHub.preproduction` reads the run length from `namelist_ref`, builds
   the exchanges from the registered ENMs' input variables, and writes:
   - `namcouple`: the OASIS configuration (fields, grid, exchange frequencies);
   - `eophis_nml`: the list of fields, which NEMO reads at startup.
2. **Production** (`--exec prod`, NEMO and Python together).
   `mpirun -np N ./opa : -np 1 python3 predict_cod.py --exec prod ...`.

## Fortran side

Files under `src/` are PlankTOM's own modules. Files under `ext/nemo-5/` are
modified copies of NEMO source files: `makenemo -e ext/nemo-5` uses them in place
of NEMO's own. Besides the two below, `sbccpl.F90`, `sbcmod.F90`, `sbc_oce.F90`
and `step_oce.F90` there carry the coupling changes.

| File | Role |
|------|------|
| `ext/nemo-5/nemogcm.F90` | Calls `init_python_fields` at startup (only when `lk_oasis`, i.e. built with `key_oasis3`). |
| `src/pyfld.F90` | `init_python_fields` / `finalize_python_fields`: thin wrappers around `pycpl`. |
| `src/pycpl.F90` | `init_python_coupling` reads `eophis_nml` and declares each field to OASIS. `send_to_python` / `receive_from_python` (2D and 3D) do the exchanges. |
| `src/eophis_def.F90` | Reads `eophis_nml` into a list of fields (name, OASIS alias, levels, direction). |
| `ext/nemo-5/cpl_oasis3.F90` | NEMO's OASIS interface, extended with a second coupling module, `nmodext`, for the Python fields alongside the usual surface coupling (`nmodsbc`). |
| `src/bgcbio.F90` | The `send_to_python` calls at the end of `calculate_ecosystem`. |

`send_to_python` is called every time step. OASIS only transfers a field at the
frequency set in `namcouple`; at other steps the call does nothing.

### Building with and without coupling

Coupling needs the cpp key `key_oasis3` and an arch file that links OASIS (for
example `gcc-hali-oasis`). The key is not in the test configuration's cpp file;
the integration test adds it with `makenemo --add_key key_oasis3` when given
`--eophis`. Without the key, `lk_oasis` is false, `init_python_fields` is not
called and `send_to_python` / `receive_from_python` return immediately, so the
same PlankTOM code builds and runs without OASIS.

## Python side

`enm_hub.CouplingHub`:

- **`register`** checks each ENM's variables: one input frequency per ENM, the
  same frequency and levels for a field shared between ENMs, and outputs at a
  multiple of the input frequency.
- **`setup_tunnel_config`** groups the input variables of all ENMs into Eophis
  exchanges: one per `(frequency, levels)` for dynamic fields (tunnel
  `TO_NEMO_DYNAMIC`), and one per `levels` for static fields (`TO_NEMO_STATIC`).
- **`production`** opens the tunnels, receives the static fields once, then runs
  a loop (`eophis.all_in_all_out`) over the model time steps. Each time new
  dynamic fields arrive for an ENM, it calls `preprocess` → `inference` →
  `postprocess` and passes the results to `write_output`, which averages them up
  to each output variable's frequency and writes them to NetCDF.

`NetCDFHub` has the same `preproduction` / `production` structure but reads the
fields from existing NetCDF output instead of OASIS, so ENMs can be tested
without NEMO.

The grid is fixed to ORCA2 (`enm_hub.Grid`), with no halos.

## Adding a field

The steps are in "Adding a new field" in [Writing an ENM](../writing_enms.md).
Underneath, the new `send_to_python` call only works if `eophis_nml` lists a
field of that name, which it does once an ENM requests it: `find_eophis_var` in
`pycpl.F90` looks the name up there and stops NEMO if it is missing.

## Related pages

- [ENM coupled integration testing](../testing/enm_integration.md): installing
  OASIS3-MCT, XIOS with OASIS and Eophis, and running the coupled test.
- [enm_hub API reference](../api/enm_hub.rst).
