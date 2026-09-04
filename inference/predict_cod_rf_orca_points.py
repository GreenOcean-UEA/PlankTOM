import argparse
from pathlib import Path

import numpy as np
import xarray as xr

from enm_hub import CouplingHub, Grid, OutputHub, Variable
from random_forest import RandomForest

if __name__ == '__main__':
    parser = argparse.ArgumentParser()

    parser.add_argument(
        '--mode',
        choices=['output', 'coupling'],
        default='output',
        help='Run using precomputed data via OutputHub or using PlankTOM data at runtime via CouplingHub.',
    )

    parser.add_argument(
    '--exec',
    choices=['preprod', 'prod'],
    default='prod',
    help='Execution type.',
    )

    parser.add_argument(
        '--data-dir',
        type=Path,
        help='Directory containing the NetCDF test data (output mode).',
    )

    parser.add_argument(
        '--config-dir',
        type=Path,
        help='NEMO configuration directory (coupling mode).',
    )

    args = parser.parse_args()

    if args.data_dir is None:
            parser.error('--data-dir is required for both modes and should contain the Cod Random Forest model.')

    MODEL_PATH  = Path(args.data_dir / "rf_cod_orca2_toy.joblib")
    DATA_DIR    = args.data_dir
    CONFIG_DIR  = args.config_dir

    GRID_NC     = Path(DATA_DIR / "ORCA2_1m_20100101_20101231_grid_T.nc")
    PTRC_NC     = Path(DATA_DIR / "ORCA2_1m_20100101_20101231_ptrc_T.nc")
    DIAD_NC     = Path(DATA_DIR / "ORCA2_1m_20100101_20101231_diad_T.nc")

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

    # Removing the first and last columns of the grid due to discrepancy between netcdf and NEMO grid
    # Not needed for OutputHub mode.
    # TODO: Mask should be explicit input to the model and should be tunneled from NEMO grid.
    if args.mode == 'coupling':
        if args.config_dir is None:
            parser.error('--config-dir is required for coupling mode.')

        ds_grid = xr.open_dataset(GRID_NC).isel(time_counter=MASK_MONTH_INDEX, y=slice(0, -1), x=slice(1, -1))
        ds_ptrc = xr.open_dataset(PTRC_NC).isel(time_counter=MASK_MONTH_INDEX, y=slice(0, -1), x=slice(1, -1))
        ds_diad = xr.open_dataset(DIAD_NC).isel(time_counter=MASK_MONTH_INDEX, y=slice(0, -1), x=slice(1, -1))
        grid = Grid(
                    nx=ds_grid.sizes["x"],
                    ny=ds_grid.sizes["y"],
        )
        hub = CouplingHub(
            config_dir=CONFIG_DIR,
            grid=grid,
        )
    elif args.mode == 'output':
        ds_grid = xr.open_dataset(GRID_NC).isel(time_counter=MASK_MONTH_INDEX)
        ds_ptrc = xr.open_dataset(PTRC_NC).isel(time_counter=MASK_MONTH_INDEX)
        ds_diad = xr.open_dataset(DIAD_NC).isel(time_counter=MASK_MONTH_INDEX)
        grid = Grid(
            nx=ds_grid.sizes["x"],
            ny=ds_grid.sizes["y"],
        )
        hub = OutputHub(
            data_dir=DATA_DIR,
            grid=grid,
        )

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

    # Inout variables must match the fields used in training the model and must be available from PlankTOM
    input_variables = [
        Variable(name="tos", vertical_levels=1, freq=5400),
        Variable(name="sos", vertical_levels=1, freq=5400),
        Variable(name="O2", vertical_levels=31, freq=5400),
        Variable(name="EXP", vertical_levels=31, freq=5400),
    ]

    output_variables = [
        Variable(name="p_cod_presence", vertical_levels=1, freq=5400),
    ]

    def preprocess(raw_inputs):
        def _to_2d(arr):
            a = np.asarray(arr)
            if a.ndim == 3:
                return a[:, :, DEPTH_INDEX]
            if a.ndim == 2:
                return a
            raise ValueError(f"Unsupported rank {a.ndim} for predictor input")

        X_grid = np.stack(
            [_to_2d(raw_inputs[v.name]) for v in input_variables],
            axis=-1,
        )

        X_na = X_grid.reshape(-1, X_grid.shape[-1])[mask_flat]

        return {
            v.name: X_na[:, i]
            for i, v in enumerate(input_variables)
        }
        
    # TODO: currently there is no coordinates added anywhere. Do we want this? If yes, from where?
    def postprocess(raw_outputs):
        p_na = raw_outputs[:, 1]
        
        # Create full-grid array filled with NaNs
        p_full = np.full(mask_flat.shape[0], np.nan)

        # Insert predictions where mask is True
        p_full[mask_flat] = p_na

        # Reshape back to (y, x)
        p_map = p_full.reshape(mask.shape)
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