# ENM coupling example: Atlantic cod

PlankTOM-NEMO can pass fields at runtime to one or more Python Ecological Niche
Models (ENMs), which predict where species live from the ocean state. This page
describes the example used to develop and test that coupling: a model of Atlantic
cod presence. The coupling stack is:

```
PlankTOM (bgcbio.F90: send_to_python)
   └── pycpl.F90 / cpl_oasis3.F90   (Fortran side, needs key_oasis3)
         └── OASIS3-MCT
               └── Eophis           (Python side)
                     └── enm_hub.CouplingHub
                           └── ENM(s), e.g. random_forest.RandomForest
```

The ENM is in `inference/predict_cod.py`: a random forest, wrapped in
`enm_hub.CouplingHub`, that predicts Atlantic cod presence. PlankTOM sends it:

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
receive anything back, so the ENM does not change PlankTOM's tracers.
:::

## Running the example

The example runs as a mode of the integration test:

- [ENM coupled integration testing](testing/enm_integration.md): what the coupled
  test needs and how to set it up on any machine (OASIS3-MCT, XIOS with OASIS,
  Eophis, the Python environment).
- [ENM coupled test on HALI](testing/enm_hali.md): step-by-step commands for HALI,
  using the shared install.

The trained model, `rf_cod_orca2_toy.joblib`, is not in the repository. On HALI
there is a copy in `/gpfs/data/greenocean/planktom-golden/enm-models/`.

## Code

| Part | Where |
|------|-------|
| Fields sent from PlankTOM | `send_to_python` calls at the end of `calculate_ecosystem` in `PlankTOM/bgcbio.F90` |
| Fortran coupling layer | `PlankTOM/pycpl.F90`, `PlankTOM/pyfld.F90`, `PlankTOM/cpl_oasis3.F90` |
| Python coupling hub | `inference/enm_hub.py` (see the [API docs](api/enm_hub.rst)) |
| Random forest ENM | `inference/random_forest.py` |
| Cod example driver | `inference/predict_cod.py` |
