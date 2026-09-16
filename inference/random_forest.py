from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

import joblib
import netCDF4
import numpy as np
import pandas as pd
from sklearn.neighbors import BallTree  # noqa: F401

from enm_hub import ENM, Grid, Variable


class RandomForest(ENM):
    def __init__(
        self,
        name: str,
        model_path: str | Path,
        preprocess_fn: Callable[[Mapping[str, Any]], Mapping[str, Any]] | None = None,
        postprocess_fn: Callable[[Mapping[str, Any]], Mapping[str, Any]] | None = None,
        input_variables: list[Variable] | None = None,
        output_variables: list[Variable] | None = None,
        grid: Grid | None = None
    ):
        if output_variables is None:
            output_variables = []
        if input_variables is None:
            input_variables = []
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

        if self.grid is None:
            raise ValueError("Grid must be provided for the RandomForest model.")

    def initialise(self):
        bundle = joblib.load(self.model_path)
        self.model = bundle["model"]
        # Model may have been trained with n_jobs=-1; forking workers under MPI hangs silently
        # TODO: other solution rather than force single-threaded inference?
        if hasattr(self.model, "n_jobs"):
            self.model.n_jobs = 1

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
        features = np.column_stack(
            [np.asarray(inputs[name]).ravel() for name in self.predictor_names]
        )
        outputs = self.model.predict_proba(features)
        return outputs
    
    def postprocess(self, raw_outputs):
        result = super().postprocess(raw_outputs)
        for output_name, output in self.outputs.items():
            output[self.iter_counter, ...] = result[output_name]
        self.iter_counter += 1
        self.output_ds.sync()
        return result

    def finalise(self):
        self.output_ds.close()