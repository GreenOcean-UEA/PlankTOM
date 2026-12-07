from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

import joblib
import numpy as np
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

    def inference(self, inputs):
        features = np.column_stack(
            [np.asarray(inputs[name]).ravel() for name in self.predictor_names]
        )
        outputs = self.model.predict_proba(features)
        return outputs

    def finalise(self):
        pass