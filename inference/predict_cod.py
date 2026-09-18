import argparse
from pathlib import Path

import numpy as np

from enm_hub import CouplingHub, Grid, NetCDFHub, Variable
from random_forest import RandomForest

if __name__ == '__main__':
    parser = argparse.ArgumentParser()

    parser.add_argument(
        '--mode',
        choices=['netcdf', 'coupling'],
        default='netcdf',
        help='Run using precomputed data via NetCDFHub or using PlankTOM data at runtime via CouplingHub.',
    )

    parser.add_argument(
    '--exec',
    choices=['preprod', 'prod'],
    default='prod',
    help='Execution type.',
    )

    parser.add_argument(
        '--model-dir',
        type=Path,
        help='Directory containing the RandomForest model',
    )

    parser.add_argument(
        '--data-dir',
        type=Path,
        help='Directory containing the NetCDF test data (netcdf mode).',
    )

    parser.add_argument(
        '--config-dir',
        type=Path,
        help='NEMO configuration directory (coupling mode).',
    )

    args = parser.parse_args()

    MODEL_PATH  = Path(args.model_dir / "rf_cod_orca2_toy.joblib")
    DATA_DIR    = args.data_dir
    CONFIG_DIR  = args.config_dir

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

    grid = Grid()

    if args.mode == 'coupling':
        if args.config_dir is None:
            parser.error('--config-dir is required for coupling mode.')
        hub = CouplingHub(
            experiment_name="cod_prediction",
            config_dir=CONFIG_DIR,
            output_dir=CONFIG_DIR,
            grid=grid,
        )
    elif args.mode == 'netcdf':
        hub = NetCDFHub(
            experiment_name="cod_prediction",
            data_dir=DATA_DIR,
            output_dir=DATA_DIR,
            grid=grid,
        )

    # Inout variables must match the fields used in training the model and must be available from PlankTOM
    input_variables = [
        Variable(name="tos", vertical_levels=1, freq=5400),
        Variable(name="sos", vertical_levels=1, freq=5400),
        Variable(name="O2", vertical_levels=31, freq=5400),
        Variable(name="EXP", vertical_levels=31, freq=5400),
        Variable(name="gphit", vertical_levels=1, freq=None),
        Variable(name="glamt", vertical_levels=1, freq=None),
        Variable(name="tmask", vertical_levels=1, freq=None),
    ]

    output_variables = [
        Variable(name="p_cod_presence", vertical_levels=1, freq=5400),
    ]

    # mask needed for preprocessing and postprocessing
    mask_shape = (grid.ny, grid.nx)
    mask_flat = None

    def preprocess(raw_inputs):
        global mask_flat
        def _to_2d(arr, name):
            a = np.asarray(arr)
            if args.mode == "coupling":
                if a.ndim == 3:
                    # Coupling layout: (x, y, depth)
                    result = a[:, :, DEPTH_INDEX].T
                elif a.ndim == 2:
                    # Coupling layout: (x, y)
                    result = a.T
                else:
                    raise ValueError(
                        f"{name}: expected 2-D or 3-D coupling data, "
                        f"got shape {a.shape}"
                    )
            else:
                if a.ndim == 3:
                    # Output layout: (depth, y, x)
                    result = a[DEPTH_INDEX, :, :]
                elif a.ndim == 2:
                    result = a
                else:
                    raise ValueError(
                        f"{name}: expected 2-D or 3-D output data, "
                        f"got shape {a.shape}"
                    )

            if result.shape != mask_shape:
                raise ValueError(
                    f"{name}: canonical shape is {result.shape}, "
                    f"expected {mask_shape}; raw shape was {a.shape}"
                )

            return result

        if mask_flat is None:
            glamt = _to_2d(raw_inputs["glamt"], "glamt")
            gphit = _to_2d(raw_inputs["gphit"], "gphit")
            tmask = _to_2d(raw_inputs["tmask"], "tmask")

            mask_region = (
                (glamt >= LON_MIN)
                & (glamt <= LON_MAX)
                & (gphit >= LAT_MIN)
                & (gphit <= LAT_MAX)
            )

            mask_flat = (mask_region & (tmask > 0)).ravel()

        X_grid = np.stack(
            [_to_2d(raw_inputs[v.name], v.name) for v in input_variables],
            axis=-1,
        )

        X_na = X_grid.reshape(-1, X_grid.shape[-1])[mask_flat]

        return {
            v.name: X_na[:, i]
            for i, v in enumerate(input_variables)
        }
        
    # TODO: currently there is no coordinates added anywhere. Do we want this? If yes, from where?
    def postprocess(raw_outputs):
        if mask_flat is None:
            raise RuntimeError("preprocess must run before postprocess")
        p_na = raw_outputs[:, 1]
        
        # Create full-grid array filled with NaNs
        p_full = np.full(mask_flat.shape[0], np.nan)

        # Insert predictions where mask is True
        p_full[mask_flat] = p_na

        # Reshape back to (y, x)
        p_map = p_full.reshape(mask_shape)
        return {
            v.name : p_map for v in output_variables
        }

    hub.register(RandomForest(
        name="Cod",
        model_path=MODEL_PATH,
        preprocess_fn=preprocess,
        postprocess_fn=postprocess,
        input_variables=input_variables,
        output_variables=output_variables,
        grid=hub.grid
        )
    )

    hub.run(exec_mode=args.exec)