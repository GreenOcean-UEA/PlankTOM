from collections.abc import Callable, Mapping
from typing import Any
from pathlib import Path

import joblib
import netCDF4
import numpy as np
import pandas as pd
from sklearn.neighbors import BallTree

from enm_hub import ENM, Variable, Grid 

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
                raise ValueError(f"Output variable {output.name} must be 2D or 3D with {self.grid.nz} vertical_levels")
            var = self.output_ds.createVariable(output.name, "f4", ("time_counter", *output.dims))
            var.long_name = output.name
            self.outputs[output.name] = var

    def inference(self, inputs):
            feature_dict = { name: np.asarray(inputs[name]).ravel() for name in self.predictor_names }
            X_df = pd.DataFrame(feature_dict)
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