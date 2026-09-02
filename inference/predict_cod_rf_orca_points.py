import argparse
from pathlib import Path
import xarray as xr
import numpy as np
from random_forest import RandomForest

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