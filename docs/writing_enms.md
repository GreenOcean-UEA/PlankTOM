# Writing an ENM

PlankTOM has the ability for one-way coupling with Ecological Niche Models (ENM).
For example, one could use this to predicts where a species can live from the state
of the ocean. PlankTOM can run one or more ENMs alongside a simulation,
passing them fields as the model runs.

This page provides documentation for people who wish to develop new
ENM models for PlankTOM, in Python. We use the Atlantic cod model
in `inference/` as a worked example.

You do not need to know how the coupling works underneath (OASIS3-MCT and
Eophis) to write an ENM. For developer documentation on the ENM process
see: [How the ENM coupling works](developer/enm_coupling.md).

## The ENM Hub

The key part of implementing a new ENM is to leverage the 
ENM hub (see the [API reference](api/enm_hub.rst)),
which is defined in `inference/enm_hub.py` and provides
the `ENM` base class, the `Variable` and `Grid` classes
and two methods of running ENMs.

An ENM is a class with three methods. A *hub* calls them for you and feeds the
ENM data:

- **`CouplingHub`** runs ENMs alongside a live PlankTOM-NEMO simulation.
- **`NetCDFHub`** replays the same ENMs against PlankTOM output that already
  exists. It needs no coupling, so it is how you develop and test an ENM.

(writing-enms-cod)=
## Reference example: Atlantic cod

We'll use this running example, defined in two files:

- `inference/predict_cod.py` predicts the probability that Atlantic cod is present
in the North Atlantic. It is an ENM that is then coupled into
[integration test runs](testing/enm_integration.md), and the example used throughout this page.

- `inference/random_forest.py` is a `RandomForest` ENM using a trained scikit-learn model. 

The key ideas are:

| | |
|---|---|
| ENM class | `RandomForest` (`inference/random_forest.py`), a scikit-learn random forest loaded from `rf_cod_orca2_toy.joblib` |
| Inputs | `tos`, `sos`, `O2`, `EXP` every 3 hours (10800 s); `tmask`, `gphit`, `glamt` once at the start |
| Preprocessing | takes the surface level of each field; keeps ocean points in the box 80°W–20°E, 0–70°N; one row per grid point |
| Inference | `predict_proba`, using the predictor names stored with the trained model |
| Postprocessing | puts the probability of presence back on the full ORCA2 grid, NaN outside the box |
| Output | `p_cod_presence` (1 level), the mean over every 6 hours (21600 s) |
| Output file | `cod_prediction_CouplingHub.nc` in the run directory (coupled), or `cod_prediction_NetCDFHub.nc` in the data directory (offline) |

To start a new ENM, a quick approach would be to copy `predict_cod.py` and change the variables, the pre- and postprocessing and the model class.

## Fields available from PlankTOM, and making more available

PlankTOM currently sends these fields, on the ORCA2 grid (180 × 148, 31 levels):

| Name    | Kind    | Levels | What it is                               |
|---------|---------|--------|------------------------------------------|
| `tos`   | dynamic | 1      | sea surface temperature                  |
| `sos`   | dynamic | 1      | sea surface salinity                     |
| `O2`    | dynamic | 31     | oxygen                                   |
| `EXP`   | dynamic | 31     | export: POC + GOC + HOC sinking flux     |
| `tmask` | static  | 1      | land/sea mask (1 = ocean)                |
| `gphit` | static  | 1      | latitude                                 |
| `glamt` | static  | 1      | longitude                                |

*Dynamic* fields change during the run; *static* ones are sent once at the start.

:::{important}
In a coupled run, the ENMs registered with the hub must, between them, request
**every** field in this table, with the levels shown. PlankTOM sends all of them
and stops with `send_to_python : unrecognized variable name` if no ENM asked for
one. Requesting a field that is not in the table does not work either. Your ENM
can simply ignore fields it does not use.
:::

### Where the fields are sent from

Currently, all the fields are sent from the end of `calculate_ecosystem` in
`src/bgcbio.F90`, which runs every time step:

```fortran
call send_to_python('tos', ts(:,:,1,jp_tem,Kmm), kt)
call send_to_python('sos', ts(:,:,1,jp_sal,Kmm), kt)
call send_to_python('O2', tr(:,:,:,jpoxy,Kbb), kt)
call send_to_python('EXP', (snkpoc+snkgoc+snkhoc)*1e3*rfactr, kt)

call send_to_python('tmask', tmask, kt)
call send_to_python('gphit', gphit, kt)
call send_to_python('glamt', glamt, kt)
```

The first argument is the name your ENM uses for the field. Calling
`send_to_python` every step is fine: data is only actually transferred at the
frequency your ENM asks for, and static fields only once.

### Adding a new field

1. **Send it from PlankTOM.** Add a `send_to_python` call next to the others in
   `calculate_ecosystem`, with a new name. Any 2D `(x, y)` or 3D `(x, y, depth)`
   array available there will do, for example a tracer:

   ```fortran
   call send_to_python('DIC', tr(:,:,:,jpdic,Kbb), kt)   ! dissolved inorganic carbon
   ```

   Tracer indices such as `jpdic` and `jpoxy` are defined in
   `src/par_planktom.F90`. A 3D array can be sent as a 1-level field: only
   the first levels, as many as the ENM's `vertical_levels`, are transferred
   (this is how `tmask` is sent as a surface mask).
2. **Request it in Python.** Add a matching `Variable` to your ENM's
   `input_variables` (see {ref}`writing-enms-declaring`), with the same name:

   ```python
   Variable(name="DIC", vertical_levels=31, freq=10800)
   ```
3. **Request it in every coupled driver.** Because PlankTOM sends every field it
   has a `send_to_python` call for, every driver used in coupled runs (including
   `inference/predict_cod.py`, which the integration test runs) must request the
   new field, or NEMO stops with `send_to_python : unrecognized variable name`.

Note that changes to Fortran require a rebuild to NEMO.

**For testing without NEMO**: `NetCDFHub` looks the field up by name in the
PlankTOM output files. If the new name is not already an output variable,
either add it to the output or test with a name that is.

[How the ENM coupling works](developer/enm_coupling.md) provides further documentation
on the underlying implementation (not usually needed by ENM developers,
but useful for PlankTOM developers).

## Writing the ENM class

To make a new ENM class, e.g., called `MyENM` you need it to
be a subclass of `enm_hub.ENM`, and then to implement three methods.
Here is a template:

```python
from enm_hub import ENM

class MyENM(ENM):
    def initialise(self):
        """Called once before the first step, e.g. load a trained model."""

    def inference(self, inputs):
        """Called every time new inputs arrive. Return the model's outputs."""

    def finalise(self):
        """Called once at the end, e.g. release resources."""
```

`RandomForest` in `inference/random_forest.py` is a complete example: it loads a
joblib file in `initialise` and calls `predict_proba` in `inference`.

Each step, the hub calls `preprocess`, then `inference`, then `postprocess`.
`preprocess` and `postprocess` default to doing nothing; pass your own functions
as `preprocess_fn` and `postprocess_fn` when you create the ENM, or override the
methods.

- **Inputs** arrive as a dict from variable name to a numpy array laid out as
  `(x, y)` for 1-level fields or `(x, y, depth)` for multi-level ones, on the
  full ORCA2 grid. `preprocess` turns this into whatever `inference` needs. In
  the cod example it takes the surface level, transposes to `(y, x)`, keeps only
  North Atlantic ocean points, and flattens them into one row per grid point.
- **Outputs** from `postprocess` must be a dict from output variable name to an
  array of shape `(y, x)` (1 level) or `(z, y, x)` (31 levels). The cod example
  puts its predictions back onto the full grid, with NaN outside the region.

(writing-enms-declaring)=
## Declaring inputs and outputs

Each input and output is a `Variable`:

```python
from enm_hub import Variable

input_variables = [
    Variable(name="tos", vertical_levels=1,  freq=10800),   # every 3 hours
    Variable(name="O2",  vertical_levels=31, freq=10800),
    Variable(name="tmask", vertical_levels=1, freq=None),   # static: sent once
    ...
]
output_variables = [
    Variable(name="p_cod_presence", vertical_levels=1, freq=21600),  # every 6 hours
]
```

- `freq` is in seconds of model time. `None` means a static field.
- All dynamic inputs of one ENM must have the **same** `freq`.
- Each output's `freq` must be a multiple of the ENM's input `freq`. When it is
  larger, the hub writes the mean of the outputs over that period.
- If two ENMs ask for the same input, they must ask for it with the same `freq`
  and levels.
- Outputs must have 1 or 31 levels, and output names must be unique across ENMs.

The hub checks these rules when you register the ENM and raises an error that
says which one was broken.

## The driver script

The driver creates a hub, registers the ENM(s) and runs it. Following
`predict_cod.py`:

```python
from enm_hub import CouplingHub, Grid, NetCDFHub

grid = Grid()   # ORCA2

if args.mode == "coupling":
    hub = CouplingHub(experiment_name="cod_prediction",
                      config_dir=args.config_dir, output_dir=args.config_dir, grid=grid)
else:
    hub = NetCDFHub(experiment_name="cod_prediction",
                    data_dir=args.data_dir, output_dir=args.data_dir, grid=grid)

hub.register(RandomForest(name="Cod", model_path=MODEL_PATH,
                          preprocess_fn=preprocess, postprocess_fn=postprocess,
                          input_variables=input_variables,
                          output_variables=output_variables, grid=hub.grid))

hub.run(exec_mode=args.exec)   # "preprod" or "prod"
```

Keep the command-line options of `predict_cod.py` (`--mode`, `--exec`,
`--model-dir`, `--data-dir`, `--config-dir`): the integration test calls the
driver with them. Outputs go to `<experiment_name>_<hub class>.nc` in
`output_dir`, for example `cod_prediction_CouplingHub.nc`.

## Testing without NEMO

Run your ENM with `NetCDFHub` against output from an existing PlankTOM run. The
data directory must contain NetCDF files in which each input variable appears in
exactly one file:

```bash
cd inference
python3 predict_cod.py --mode netcdf --exec preprod --model-dir /path/to/models --data-dir /path/to/planktom/output
python3 predict_cod.py --mode netcdf --exec prod    --model-dir /path/to/models --data-dir /path/to/planktom/output
```

`preprod` finds which file holds each variable; `prod` runs the ENM and writes
`cod_prediction_NetCDFHub.nc` to the data directory. This needs no OASIS, MPI or
Eophis, so it is the quickest way to check changes.

## Running coupled to PlankTOM

You can perform a coupled run via the integration test setup.
For users of HALI, see [ENM coupled test on HALI](testing/enm_hali.md).

For other users, you can find out what is needed to configure
this [here](testing/enm_integration.md).

The integration test currently runs `predict_cod.py` and expects the model file
`rf_cod_orca2_toy.joblib`. That file is not in the repository; on HALI there is a
copy in `/gpfs/data/greenocean/planktom-golden/enm-models/`.

The coupling is one-way: your ENM's outputs are written to its own file and do
not affect PlankTOM's tracers.
