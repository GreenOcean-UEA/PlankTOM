from __future__ import annotations

import argparse
from abc import ABC, abstractmethod
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import eophis  ## This can only be imported with MPI setup
import joblib
import netCDF4
import numpy as np
import pandas as pd
import xarray as xr
from sklearn.neighbors import BallTree

@dataclass(frozen=True)
class Grid:
    """Shared horizontal grid geometry for tunnel setup.
    
    Defaults to the ORCA2 grid."""
    name: str = "ORCA2"
    nx: int = 180
    ny: int = 148
    nz: int = 31
    halos: int = 0
    boundary: tuple[str, str] = ("cyclic", "NFold")
    folding: tuple[str, str] = ("T", "T")
    
@dataclass(frozen=True)
class Variable:
    """Metadata for coupled input/output variable.

    Eophis needs this metadata during preproduction (namcouple/tunnel setup).
    """

    name: str
    vertical_levels: int = 31   # = 1 --> 2D variable
    freq: int | None = 5400     # seconds, or None = eophis.Freqs.STATIC

    @property
    def dims(self) -> tuple[str, ...]:
        if self.vertical_levels == 1:
            return ("y", "x")
        elif self.vertical_levels > 1:
            return ("z", "y", "x")
        else:
            raise ValueError(f"Invalid vertical_levels {self.vertical_levels} for variable {self.name}")


class ENM(ABC):
    """Abstract interface for any PlankTOM ENM model.

    The ENM defines the model lifecycle and the names of the inputs it expects.
    ``preprocess`` and ``postprocess`` are optional input functions that can 
    be supplied through the constructor or overridden by concrete implementations.
    """

    def __init__(
        self,
        name: str | None = None,
        preprocess_fn: Callable[[Mapping[str, Any]], Mapping[str, Any]] | None = None,
        postprocess_fn: Callable[[Mapping[str, Any]], Mapping[str, Any]] | None = None,
        input_variables: list[Variable] | None = None,
        output_variables: list[Variable] | None = None,
        grid: Grid | None = None
        
    ):
        self.preprocess_fn = preprocess_fn or (lambda x: x)
        self.postprocess_fn = postprocess_fn or (lambda x: x)
        self.input_variables = input_variables or []
        self.output_variables = output_variables or []
        self.name = name or self.__class__.__name__
        self.grid = grid

    @abstractmethod
    def initialise(self):
        """Initialise the model."""

    @abstractmethod
    def inference(self, inputs: Mapping[str, Any]) -> Mapping[str, Any]:
        """Run one inference step."""

    @abstractmethod
    def finalise(self):
        """Clean up or persist any output."""

    def preprocess(self, raw_inputs: Mapping[str, Any]) -> Mapping[str, Any]:
        """Preprocess the raw inputs before inference."""
        return self.preprocess_fn(raw_inputs)

    def postprocess(self, raw_outputs: Mapping[str, Any]) -> Mapping[str, Any]:
        """Postprocess the raw outputs after inference."""
        return self.postprocess_fn(raw_outputs)

class PlankTOMENMHub:
    """Coupling hub for eophis orchestration."""

    def __init__(self, config_dir: str | Path, grid: Grid | None = None):
        self.config_dir = Path(config_dir)
        self.grid = grid or Grid()
        self.enm_models = []

    def register(self, enm: ENM):
        if not isinstance(enm, ENM):
            raise TypeError(f'{enm!r} is not an ENM implementation')
        if enm.grid is not None and enm.grid != self.grid:
            raise ValueError(f"{enm.name} was built with a different grid than {self!r}")
        enm.grid = self.grid
        self.enm_models.append(enm)

    def setup_tunnel_config(self) -> list[dict[str, Any]]:
        # group requested input variables by (frequency, vertical levels)
        grouped: dict[tuple[int, int], set[str]] = {}
        for enm in self.enm_models:
            for var in enm.input_variables:
                freq = var.freq if var.freq is not None else eophis.Freqs.STATIC
                grouped.setdefault((freq, var.vertical_levels), set()).add(var.name)

        exchs = [
            {'freq': freq, 'grd': self.grid.name, 'lvl': vertical_levels, 'in': sorted(names), 'out': []}
            for (freq, vertical_levels), names in grouped.items()
        ]

        # coupling config, 
        tunnel_config = [
            {
                'label': 'TO_NEMO_FIELDS',
                'grids': {
                    self.grid.name: {
                        'npts': (self.grid.nx, self.grid.ny),
                        'halos': self.grid.halos,
                        'bnd': self.grid.boundary,
                        'folding': self.grid.folding,
                    }
                },
                'exchs': exchs,
            }
        ]

        return tunnel_config

    def preproduction(self):
        """Preproduction phase of the eophis coupling.
        
        Generates a namcouple file to be used by the eophis coupling to
        tunnel the required input variables from NEMO to the ENM models.
        At the current stage, the coupling is hardcoded for the ORCA2 grid.
        """
        eophis.info('========= MORAYS : Pre-Production =========')

        # ocean namelist and timing parameters
        nemo_nml = eophis.FortranNamelist(self.config_dir / 'namelist_ref')
        step, start, stop = nemo_nml.get('rn_Dt','nn_it000','nn_itend')
        total_time = (stop - start + 1) * step

        # setup tunnels
        tunnel_config = self.setup_tunnel_config()

        # tunnel registration (lazy) compulsory to update namelist
        eophis.register_tunnels( tunnel_config )

        # write updated namelist
        eophis.write_coupling_namelist( simulation_time=total_time )


    def production(self):
        """Production phase of the eophis coupling.
        Tunnels the required input variables from NEMO to the ENM models and runs inference."""

        nemo_nml = eophis.FortranNamelist(self.config_dir / 'namelist_ref')
        step, start, stop = nemo_nml.get('rn_Dt','nn_it000','nn_itend')
        iterations = stop - start + 1
        tunnel_config = self.setup_tunnel_config()
        
        # tunnel registration (lazy)
        nemo, = eophis.register_tunnels(tunnel_config)

        # link all tunnels (beware, dormant errors will likely appear here)
        eophis.open_tunnels()

        # run inference for each registered ENM model
        for enm in self.enm_models:
            # initialize the model
            enm.initialise()

        @eophis.all_in_all_out(geo_model=nemo, step=step, niter=iterations)
        def loop_core(**inputs):
            for enm in self.enm_models:
                # get the input variables for this ENM model
                enm_inputs = {var.name: inputs[var.name] for var in enm.input_variables}
                # preprocess the inputs
                preprocessed_inputs = enm.preprocess(enm_inputs)
                # run inference
                output = enm.inference(preprocessed_inputs)
                # postprocess the outputs
                enm.postprocess(output)
            return {}
    
        #  Run
        # +++++
        eophis.starter(loop_core)

        for enm in self.enm_models:
            enm.finalise()
            eophis.info(f'Finalised {enm.name}')
        
    def run(self):
        parser = argparse.ArgumentParser()
        parser.add_argument('--exec', dest='exec', type=str, default='prod', help='Execution type: preprod or prod')
        # parser.add_argument('--config-dir', dest='config_dir', type=str, default=str(Path.cwd()), help='Directory containing the configuration files')
        # parser.add_argument('--data-dir', dest='data_dir', type=str, default=str(Path.cwd()), help='Directory containing the NetCDF test data')
        args = parser.parse_args()

        # self.config_dir = Path(args.config_dir)

        eophis.set_mode(args.exec)

        if args.exec == 'preprod':
            self.preproduction()
        elif args.exec == 'prod':
            self.production()
        else:
            raise ValueError(f'Unknown execution mode {args.exec}, use "preprod" or "prod"')

class PlankTOMOutputENMHub:
    """Test hub that reads required fields from precomputed NetCDF data."""

    def __init__(self, data_dir: str | Path, grid: Grid | None = None):
        self.data_dir = Path(data_dir)
        self.enm_models = []
        self.grid = grid or Grid()

    def register(self, enm: ENM):
        if not isinstance(enm, ENM):
            raise TypeError(f'{enm!r} is not an ENM implementation')
        if enm.grid is not None and enm.grid != self.grid:
            raise ValueError(f"{enm.name} was built with a different grid than {self!r}")
        enm.grid = self.grid
        self.enm_models.append(enm)

    def preproduction(self):
        '''Mimics the preproduction phase of the eophis coupling. 
        
        Instead of generating a namcouple file, it generates a
        text file with the paths to the NetCDF files containing
        the required input variables for the registered ENM models.'''
 
        # list of all input variables without duplicates
        input_variable_names = list({
            var.name
            for enm in self.enm_models
            for var in enm.input_variables
        })

        # find the unique paths to the NetCDF files containing the required variables
        data_paths = self._get_data_paths(input_variable_names, self.data_dir)

        # this file corresponds to "namcouple" in eophis coupling
        output_path = self.data_dir / "input_variables.txt"

        with output_path.open("w") as f:
            for var, path in data_paths.items():
                f.write(f"{var}={path}\n")

    def production(self):
        '''Mimics the production phase of the eophis coupling.

        Instead of tunneling the input variables from NEMO via eophis coupling,
        it reads them from the NetCDF files specified in the "input_variables.txt"
        file generated during preproduction. The NetCDF files are expected to be
        the output from a PlankTOM simulation.'''

        # read input variable paths from the text file
        input_variable_paths = {}
        input_variables_file = self.data_dir / "input_variables.txt"
        with input_variables_file.open("r") as f:
            for line in f:
                var, path = line.strip().split("=")
                input_variable_paths[var] = Path(path)

        # read the input variables from the NetCDF files, tracking the time dimension
        inputs = {}
        n_steps = None
        for var, path in input_variable_paths.items():
            with xr.open_dataset(path) as ds:
                if 'time_counter' not in ds[var].dims:
                    raise ValueError(f"Variable {var!r} does not have a 'time_counter' dimension")
                inputs[var] = ds[var].values
                var_steps = ds.sizes['time_counter']
                if n_steps is None:
                    n_steps = var_steps
                elif var_steps != n_steps:
                    raise ValueError(f"Inconsistent time_counter length for variable {var!r}")

        if n_steps is None:
            raise ValueError("No time-varying input variables found to drive the production loop")

        for enm in self.enm_models:
            enm.initialise()

        # run inference for each registered ENM model, one time step at a time
        # to mimic eophis' loop_core being called once per coupling step
        for step in range(n_steps):
            step_inputs = {var: arr[step] for var, arr in inputs.items()}
            for enm in self.enm_models:
                enm_inputs = {var.name: step_inputs[var.name] for var in enm.input_variables}
                preprocessed_inputs = enm.preprocess(enm_inputs)
                output = enm.inference(preprocessed_inputs)
                enm.postprocess(output)

        for enm in self.enm_models:
            enm.finalise()
            print(f"Finalised output for {enm.name}")
        

    def _get_data_paths(self, variables: list[str], data_dir: Path) -> dict[str, Path]:
        matches = {}

        # Find all NetCDF files containing the required variables
        for path in data_dir.glob("*.nc"):
            with xr.open_dataset(path) as ds:
                for var in variables:
                    if var in ds:
                        matches.setdefault(var, []).append(path)
        
        data_paths = {}

        for var in set(variables):
            paths = matches.get(var, [])
            # return matches if they are found exactly once
            if len(paths) == 0:
                raise FileNotFoundError(f"Could not find variable: {var}")
            if len(paths) > 1:
                raise ValueError(
                    f"Variable {var!r} found in multiple NetCDF files: {paths}"
                )

            data_paths[var] = paths[0]

        return data_paths

    def run(self):
        parser = argparse.ArgumentParser()
        parser.add_argument('--exec', dest='exec', type=str, default='prod', help='Execution type: preprod or prod')
        parser.add_argument('--data-dir', dest='data_dir', type=str, default=str(Path.cwd()), help='Directory containing the NetCDF test data')
        args = parser.parse_args()

        self.data_dir = Path(args.data_dir)

        if args.exec == 'preprod':
            self.preproduction()
        elif args.exec == 'prod':
            self.production()
        else:
            raise ValueError(f'Unknown execution mode {args.exec}, use "preprod" or "prod"')


class RandomForest(ENM):
    def __init__(
        self,
        name: str,
        model_path: str | Path,
        preprocess_fn: Callable[[Mapping[str, Any]], Mapping[str, Any]] | None = None,
        postprocess_fn: Callable[[Mapping[str, Any]], Mapping[str, Any]] | None = None,
        input_variables: list[Variable] | None = [],
        output_variables: list[Variable] | None = [],
        grid: Grid | None = None
    ):
        super().__init__(
            name=name,
            preprocess_fn=preprocess_fn,
            postprocess_fn=postprocess_fn,
            input_variables=input_variables,
            output_variables=output_variables,
            grid=grid,
        )
        self.model_path = Path(model_path)
        self.model = None
        self.predictor_names = None

    def initialise(self):
        bundle = joblib.load(self.model_path)
        self.model = bundle["model"]
        self.predictor_names = bundle["predictors"]

        self.iter_counter = 0
        output_path = self.model_path.parent / f"{self.name}{self.__class__.__name__}.nc"
        self.output_ds = netCDF4.Dataset(output_path, mode="w")
        self.output_ds.createDimension("time_counter", None)  # unlimited
        self.output_ds.createDimension("y", self.grid.ny)
        self.output_ds.createDimension("x", self.grid.nx)
        self.output_ds.createDimension("z", self.grid.nz)

        self.outputs = {}
        for output in self.output_variables:
            if output.vertical_levels not in (1, self.grid.nz):
                raise ValueError(f"Output variable {output.name} must be 2D or 3D with {output.vertical_levels} vertical_levels")
            var = self.output_ds.createVariable(output.name, "f4", ("time_counter", *output.dims))
            var.long_name = output.name
            self.outputs[output.name] = var

    def inference(self, inputs):
            feature_dict = { name: np.asarray(inputs[name]).ravel() for name in self.predictor_names }
            X_df = pd.DataFrame(feature_dict)
            predictor_names = self.predictor_names
            X_df = X_df[predictor_names]

            outputs = self.model.predict_proba(X_df)

            return outputs
    
    def postprocess(self, raw_outputs):
        result = super().postprocess(raw_outputs)
        for output_name, output in self.outputs.items():
            output[self.iter_counter, ...] = result[output_name]
        self.iter_counter += 1
        return result

    def finalise(self):
        self.output_ds.close()

if __name__ == '__main__':

    MODEL_PATH  = Path("/home/dk789/TiMBER/ENMs/rf_cod_orca2_toy.joblib")
    DATA_DIR    = Path("/home/dk789/TiMBER/ENMs/")
    CONFIG_DIR  = Path("/home/dk789/TiMBER/PlankTOM-NEMO-V5/cfgs/ORCA2_ICE_PlankTOM_test/EXP00")

    GRID_NC     = Path(DATA_DIR / "ORCA2_1m_20100101_20101231_grid_T.nc")
    PTRC_NC     = Path(DATA_DIR / "ORCA2_1m_20100101_20101231_ptrc_T.nc")
    DIAD_NC     = Path(DATA_DIR / "ORCA2_1m_20100101_20101231_diad_T.nc")

    OUTDIR = Path("/home/dk789/TiMBER/SCRATCH/ENM_output")
    OUTDIR.mkdir(exist_ok=True)

    OUT_NC = OUTDIR / "cod_rf_predictions_2010_jan.nc"

    # ---- prediction config ----
    MASK_MONTH_INDEX = 0    # month used to build the (time-invariant) region/ocean mask
    DEPTH_INDEX = 0         # surface

    # Variables MUST match those used in training
    GRID_VARS = ["tos", "sos"]
    PTRC_VARS = ["O2"]
    DIAD_VARS = ["EXP"]


    # Example North Atlantic bounding box
    LON_MIN, LON_MAX = -80, 20
    LAT_MIN, LAT_MAX = 0, 70

    ds_grid = xr.open_dataset(GRID_NC).isel(time_counter=MASK_MONTH_INDEX, y=slice(0, 148), x=slice(1, -1))
    ds_ptrc = xr.open_dataset(PTRC_NC).isel(time_counter=MASK_MONTH_INDEX, y=slice(0, 148), x=slice(1, -1))
    ds_diad = xr.open_dataset(DIAD_NC).isel(time_counter=MASK_MONTH_INDEX, y=slice(0, 148), x=slice(1, -1))

    lon2d = ds_grid["nav_lon"]
    lat2d = ds_grid["nav_lat"]
    
    # Bounding-box mask
    mask_region = (
    (lon2d >= LON_MIN) & (lon2d <= LON_MAX) &
    (lat2d >= LAT_MIN) & (lat2d <= LAT_MAX)
    )
    
    # Ocean mask: use tos being finite as a simple proxy
    
    mask_ocean = (
    np.isfinite(ds_grid["tos"]) &
    np.isfinite(ds_ptrc["O2"].isel(deptht=DEPTH_INDEX)) &
    np.isfinite(ds_diad["EXP"].isel(deptht=DEPTH_INDEX))
    )

    # Combined mask
    mask = mask_region & mask_ocean

    # Flatten mask
    mask_flat = mask.values.ravel()

    def preprocess(raw_inputs):
        def _to_2d(arr):
            # raw_inputs are single time-step slices (time dim already consumed by the hub's loop)
            a = np.asarray(arr)
            if a.ndim == 3:
                return a[DEPTH_INDEX, :, :]
            if a.ndim == 2:
                return a
            raise ValueError(f"Unsupported rank {a.ndim} for predictor input")

        predictors = xr.Dataset(
            {
                "tos": (("y", "x"), _to_2d(raw_inputs["tos"])),
                "sos": (("y", "x"), _to_2d(raw_inputs["sos"])),
                "O2": (("y", "x"), _to_2d(raw_inputs["O2"])),
                "EXP": (("y", "x"), _to_2d(raw_inputs["EXP"])),
            }
        )

        # Convert to array with shape (y, x, n_predictors)
        X_grid = predictors.to_array().transpose("y", "x", "variable")

        # Flatten
        X_flat = X_grid.values.reshape(-1, X_grid.shape[-1])

        # Keep only valid North Atlantic ocean cells
        X_na = X_flat[mask_flat]

        return {
            "tos": X_na[:, 0],
            "sos": X_na[:, 1],
            "O2": X_na[:, 2],
            "EXP": X_na[:, 3],
        }
        

    def postprocess(raw_outputs):
        p_na = raw_outputs[:, 1]
        
        # Create full-grid array filled with NaNs
        p_full = np.full(mask_flat.shape[0], np.nan)

        # Insert predictions where mask is True
        p_full[mask_flat] = p_na

        # Reshape back to (y, x)
        p_map = p_full.reshape(mask.shape)
        out_ds = xr.Dataset(
                {
                    "p_cod_presence": (("y", "x"), p_map)
                },
                coords={
                    "nav_lon": lon2d,
                    "nav_lat": lat2d,
                }
                )
        return out_ds

    test_hub = PlankTOMENMHub(
        config_dir=CONFIG_DIR,
    )
    test_hub.register(CodRandomForest(
        model_path=MODEL_PATH,
        preprocess_fn=preprocess,
        postprocess_fn=postprocess,
        )
    )
    test_hub.run()
