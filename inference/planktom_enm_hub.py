from __future__ import annotations

import argparse
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping, Optional
import xarray as xr
import numpy as np
import joblib

class ENM(ABC):
    """Abstract interface for any PlankTOM ENM model.

    The ENM only defines the model logic (initialise, inference, finalise) and the
    names of the inputs it expects.
    """

    @abstractmethod
    def init(self):
        """Initialise the model."""

    @abstractmethod
    def inference(self, inputs: Mapping[str, Any]):
        """Run one inference step."""

    @abstractmethod
    def finalise(self):
        """Clean up or persist any output."""

    @abstractmethod
    def input_vars(self) -> list[str]:
        """Return the input names the model expects.

        Example: ['tos', 'sos', 'O2', 'Exp']
        """


class PlanktomENMHub:
    """Coupling hub for eophis orchestration."""

    def __init__(self):
        self.enm_models = []

    def register(self, enm: ENM):
        if not isinstance(enm, ENM):
            raise TypeError(f'{enm!r} is not an ENM implementation')
        self.enm_models.append(enm)

    def preproduction(self):
        for enm in self.enm_models:
            enm.init()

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


class PlanktomOutputENMHub:
    """Test hub that reads required fields from precomputed NetCDF data."""

    def __init__(self, data_dir: str | Path):
        self.data_dir = Path(data_dir)
        self.enm_models = []

    def register(self, enm: ENM):
        if not isinstance(enm, ENM):
            raise TypeError(f'{enm!r} is not an ENM implementation')
        self.enm_models.append(enm)

    def preproduction(self):
      # list of all input variables without duplicates
      input_variables = list(set(
          var
          for enm in self.enm_models
          for var in enm.input_vars()
      ))

      data_paths = self._get_data_paths(input_variables, self.data_dir)

      output_path = self.data_dir / "input_variables.txt"

      with output_path.open("w") as f:
          for var, path in data_paths.items():
              f.write(f"{var}={path}\n")
        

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

    def preproduction(self):
        for enm in self.enm_models:
            enm.init()

    def go(self):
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
    def __init__(self, model_path):
        self.model_path = model_path
        self.model = None
        self.predictor_names = None
        self.predictions = []

    def init(self):
        bundle = joblib.load(self.model_path)
        self.model = bundle["model"]
        self.predictor_names = bundle["predictors"]

    def inference(self, inputs):
      sst     = inputs["temperature"]
      sss     = inputs["sos"]
      oxygen  = inputs["O2"]
      export  = inputs["Exp"]

      # flatten each 2D field to a vector, same order as training
      X = np.column_stack([
          sst.ravel(),
          sss.ravel(),
          oxygen.ravel(),
          export.ravel(),
      ])

      # if your model expects a DataFrame with exact column names:
      # X = pd.DataFrame(X, columns=self.predictor_names)[self.predictor_names]

      probs = self.model.predict_proba(X)[:, 1]
      p_map = probs.reshape(temp.shape)

      self.predictions.append(p_map)
      return {"p_cod_presence": p_map}


if __name__ == '__main__':
    test_hub = PlanktomOutputENMHub(
        '/Users/dk789/ICCS/TiMBER/golden_short',
        input_map={
            'temperature': {'file': 'ORCA2_1d_19400101_19400101_grid_T.nc', 'var': 'tos'},
            'salinity': {'file': 'ORCA2_1d_19400101_19400101_grid_T.nc', 'var': 'sos'},
        },
    )
    test_hub.register(CodRandomForest())
    test_hub.go()
