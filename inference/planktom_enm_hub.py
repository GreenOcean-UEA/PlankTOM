from __future__ import annotations

import argparse
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, Mapping, Optional
import xarray as xr
import numpy as np
import joblib
import pandas as pd
from sklearn.neighbors import BallTree

class ENM(ABC):
    """Abstract interface for any PlankTOM ENM model.

    The ENM defines the model lifecycle and the names of the inputs it expects.
    ``preprocess`` and ``postprocess`` are optional input functions that can 
    be supplied through the constructor or overridden by concrete implementations.
    """

    def __init__(
        self,
        preprocess_fn: Optional[Callable[[Mapping[str, Any]], Mapping[str, Any]]] = None,
        postprocess_fn: Optional[Callable[[Mapping[str, Any]], Mapping[str, Any]]] = None,
    ):
        self.preprocess_fn = preprocess_fn or (lambda x: x)
        self.postprocess_fn = postprocess_fn or (lambda x: x)

    @abstractmethod
    def initialise(self):
        """Initialise the model."""

    @abstractmethod
    def inference(self, inputs: Mapping[str, Any]) -> Mapping[str, Any]:
        """Run one inference step."""

    @abstractmethod
    def finalise(self, outputs: Optional[Mapping[str, Any]]):
        """Clean up or persist any output."""

    @abstractmethod
    def input_vars(self) -> list[str]:
        """Return the input variable names the model expects.

        Example: ['tos', 'sos', 'O2', 'Exp']
        """

    def preprocess(self, raw_inputs: Mapping[str, Any]) -> Mapping[str, Any]:
        """Preprocess the raw inputs before inference."""
        return self.preprocess_fn(raw_inputs)

    def postprocess(self, raw_outputs: Mapping[str, Any]) -> Mapping[str, Any]:
        """Postprocess the raw outputs after inference."""
        return self.postprocess_fn(raw_outputs)

class PlankTOMENMHub:
    """Coupling hub for eophis orchestration."""

    def __init__(self):
        self.enm_models = []

    def register(self, enm: ENM):
        if not isinstance(enm, ENM):
            raise TypeError(f'{enm!r} is not an ENM implementation')
        self.enm_models.append(enm)

    def preproduction(self):
        for enm in self.enm_models:
            enm.initialise()

    def production(self):
        raise NotImplementedError('Eophis coupling is not implemented yet')

    def go(self):
        parser = argparse.ArgumentParser()
        parser.add_argument('--exec', dest='exec', type=str, default='prod', help='Execution type: preprod or prod')
        args = parser.parse_args()

        if args.exec == 'preprod':
            self.preproduction()
        elif args.exec == 'prod':
            self.production()
        else:
            raise ValueError(f'Unknown execution mode {args.exec}, use "preprod" or "prod"')


class PlankTOMOutputENMHub:
    """Test hub that reads required fields from precomputed NetCDF data."""

    def __init__(self, data_dir: str | Path):
        self.data_dir = Path(data_dir)
        self.enm_models = []

    def register(self, enm: ENM):
        if not isinstance(enm, ENM):
            raise TypeError(f'{enm!r} is not an ENM implementation')
        self.enm_models.append(enm)

    def preproduction(self):
        '''Mimics the preproduction phase of the eophis coupling. 
        
        Instead of generating a namcouple file, it generates a
        text file with the paths to the NetCDF files containing
        the required input variables for the registered ENM models.'''
 
        # list of all input variables without duplicates
        input_variables = list(set(
            var
            for enm in self.enm_models
            for var in enm.input_vars()
        ))

        # find the unique paths to the NetCDF files containing the required variables
        data_paths = self._get_data_paths(input_variables, self.data_dir)

        # this file corresponds to "namcouple" in eophis coupling
        output_path = self.data_dir / "input_variables.txt"

        with output_path.open("w") as f:
            for var, path in data_paths.items():
                f.write(f"{var}={path}\n")

    def production(self):
        '''Mimics the production phase of the eophis coupling.

        Instead of tunneling the input variables from NEMO via eophis coupling,
        it reads them from the NetCDF files specified in the "input_variables.txt"
        file generated during preproduction.'''

        # read the input variable paths from the text file
        input_variable_paths = {}
        input_variables_file = self.data_dir / "input_variables.txt"
        with input_variables_file.open("r") as f:
            for line in f:
                var, path = line.strip().split("=")
                input_variable_paths[var] = Path(path)

        # read the input variables from the NetCDF files
        inputs = {}
        for var, path in input_variable_paths.items():
            with xr.open_dataset(path) as ds:
                inputs[var] = ds[var].values

        # run inference for each registered ENM model
        for enm in self.enm_models:
            # initialize the model
            enm.initialise()
            # preprocess the inputs
            preprocessed_inputs = enm.preprocess(inputs)
            # run inference
            output = enm.inference(preprocessed_inputs)
            # postprocess the outputså
            postprocessed_output = enm.postprocess(output)
            # finalize the model
            enm.finalise(postprocessed_output)
            print(f"Output from {enm.__class__.__name__}: {postprocessed_output}")
        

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


class CodRandomForest(ENM):
    def __init__(
        self,
        model_path,
        preprocess_fn: Optional[Callable[[Mapping[str, Any]], Mapping[str, Any]]] = None,
        postprocess_fn: Optional[Callable[[Mapping[str, Any]], Mapping[str, Any]]] = None,
    ):
        super().__init__(
            preprocess_fn=preprocess_fn,
            postprocess_fn=postprocess_fn,
        )
        self.model_path = model_path
        self.model = None
        self.predictor_names = None

    def initialise(self):
        bundle = joblib.load(self.model_path)
        self.model = bundle["model"]
        self.predictor_names = bundle["predictors"]

    def input_vars(self):
        return ["tos", "sos", "O2", "EXP"]

    def inference(self, inputs):
            feature_dict = {
                    "tos": np.asarray(inputs["tos"]).ravel(),
                    "sos": np.asarray(inputs["sos"]).ravel(),
                    "O2": np.asarray(inputs["O2"]).ravel(),
                    "EXP": np.asarray(inputs["EXP"]).ravel(),
            }

            X_df = pd.DataFrame(feature_dict)
            predictor_names = self.predictor_names
            X_df = X_df[predictor_names]

            output = self.model.predict_proba(X_df)

            return output

    def finalise(self, outputs):
        outputs.to_netcdf(
            OUTDIR / "cod_rf_prediction_NorthAtlantic_2010_Jan.nc"
        )
        pass

if __name__ == '__main__':

    MODEL_PATH  = Path("/YOUR/PATH/TO/ENM-input/rf_cod_orca2_toy.joblib")
    DATA_DIR    = Path("/YOUR/PATH/TO/ENM-input")

    GRID_NC     = Path(DATA_DIR / "ORCA2_1m_20100101_20101231_grid_T.nc")
    PTRC_NC     = Path(DATA_DIR / "ORCA2_1m_20100101_20101231_ptrc_T.nc")
    DIAD_NC     = Path(DATA_DIR / "ORCA2_1m_20100101_20101231_diad_T.nc")

    OUTDIR = Path("/YOUR/PATH/TO/ENM_python_tests-main/output")
    OUTDIR.mkdir(exist_ok=True)

    OUT_NC = OUTDIR / "cod_rf_predictions_2010_jan.nc"

    # ---- prediction config ----
    MONTH_INDEX = 0        # 0 = Jan, 1 = Feb, ...
    DEPTH_INDEX = 0        # surface

    # Variables MUST match those used in training
    GRID_VARS = ["tos", "sos"]
    PTRC_VARS = ["O2"]
    DIAD_VARS = ["EXP"]


    # Example North Atlantic bounding box
    LON_MIN, LON_MAX = -80, 20
    LAT_MIN, LAT_MAX = 0, 70

    ds_grid = xr.open_dataset(GRID_NC).isel(time_counter=MONTH_INDEX)
    ds_ptrc = xr.open_dataset(PTRC_NC).isel(time_counter=MONTH_INDEX)
    ds_diad = xr.open_dataset(DIAD_NC).isel(time_counter=MONTH_INDEX)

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
            a = np.asarray(arr)
            if a.ndim == 4:
                return a[MONTH_INDEX, DEPTH_INDEX, :, :]
            if a.ndim == 3:
                return a[MONTH_INDEX, :, :]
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

    test_hub = PlankTOMOutputENMHub(
        data_dir=DATA_DIR,
    )
    test_hub.register(CodRandomForest(
        model_path=MODEL_PATH,
        preprocess_fn=preprocess,
        postprocess_fn=postprocess,
        )
    )
    test_hub.run()
