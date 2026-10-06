"""Hub for coupling Ecological Niche Models to PlankTOM-NEMO.

Provides the :class:`ENM` interface that ENMs will implement,
along with two hubs that drive the overall workflow:

- :class:`CouplingHub` couples ENMs to a live PlankTOM-NEMO run via ``eophis``.
- :class:`NetCDFHub` replays the same workflow against precomputed NetCDF
  output, for testing and validation without running PlankTOM-NEMO.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import netCDF4
import numpy as np
import xarray as xr


def _load_eophis():
    import eophis

    return eophis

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
        """Dimension names for this variable, based on ``vertical_levels``."""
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

    Args:
        name: Model name, used in logging. Defaults to the class name.
        preprocess_fn: Optional function applied to raw inputs before inference.
        postprocess_fn: Optional function applied to raw outputs after inference.
        input_variables: Variables this model expects as input.
        output_variables: Variables this model produces as output.
        grid: Horizontal grid geometry. Overwritten with the owning hub's grid
            on :meth:`CouplingHub.register` / :meth:`NetCDFHub.register`.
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

class ENMhub:
    """Hub for orchestrating ENM models."""

    def __init__(self, experiment_name: str, output_dir: str | Path, grid: Grid | None = None):
        self.experiment_name = experiment_name
        self.output_dir = Path(output_dir)
        self.grid = grid or Grid()
        self.enm_models = []

    def register(self, enm: ENM):
        """Register an ENM model with this hub.
        
                Args:
                    enm: The model to register. Its grid is set to the hub's grid.
        
                Raises:
                    TypeError: If ``enm`` is not a :class:`ENM`.
                    ValueError: If ``enm`` was built with a different grid.
                """
        if not isinstance(enm, ENM):
            raise TypeError(f'{enm!r} is not an ENM implementation')
        if enm.grid is not None and enm.grid != self.grid:
            raise ValueError(f"{enm.name} was built with a different grid than {self!r}")

        # all dynamic input variables of one ENM must share a single frequency,
        # since eophis only delivers fresh data for each variable at its own freq
        dynamic_freqs = {var.freq for var in enm.input_variables if var.freq is not None}
        if len(dynamic_freqs) > 1:
            raise ValueError(
                f"{enm.name} has inconsistent input frequencies {sorted(dynamic_freqs)}; "
                "all dynamic input variables of one ENM must share the same frequency"
            )
        elif len(dynamic_freqs) == 1:
            enm.input_freq = dynamic_freqs.pop()
        else:
            enm.input_freq = None

        enm.grid = self.grid

        # the same variable name must have the same (freq, vertical_levels) across ENMs,
        # since eophis keys aliases and receive variables by name
        requested = {
            var.name: (var.freq, var.vertical_levels, other.name)
            for other in self.enm_models
            for var in other.input_variables
        }

        for var in enm.input_variables:
            if var.name in requested:
                freq, levels, other_name = requested[var.name]
                if (freq, levels) != (var.freq, var.vertical_levels):
                    raise ValueError(
                        f"Input variable {var.name} requested by {enm.name} with "
                        f"(freq={var.freq}, vertical_levels={var.vertical_levels}) conflicts with "
                        f"{other_name} (freq={freq}, vertical_levels={levels}); "
                        "eophis cannot deliver one variable at different frequencies or levels"
                    )

        self.enm_models.append(enm)

    def list_ENMs(self) -> list[str]:
        """List the names of all registered ENM models."""
        return [enm.name for enm in self.enm_models]

    def initialise_output(self):
        """Initialise an output file for all registered ENM models.

        Args:
            None
        """
        output_path = self.output_dir / f"{self.experiment_name}_{self.__class__.__name__}.nc"
        self.output_ds = netCDF4.Dataset(output_path, mode="w")
        self.output_ds.createDimension("time_counter", None)  # unlimited
        self.output_ds.createDimension("y", self.grid.ny)
        self.output_ds.createDimension("x", self.grid.nx)
        self.output_ds.createDimension("z", self.grid.nz)

        self.outputs = {}
        self._output_ratio = {}
        self._output_accum = {}
        self._output_count = {}

        for enm in self.enm_models:
            for var in enm.output_variables:
                #TODO: If we want this, we need to create new coordinate variables for missmatched variables
                if var.vertical_levels not in (1, self.grid.nz):
                    raise ValueError(
                        f"Output variable {var.name} must be 2D or 3D "
                        f"with {self.grid.nz} vertical_levels"
                    )
                if var.name in self.outputs:
                    raise ValueError(f"Duplicate output variable: {var.name}")

                # output freq must be a multiple of its ENM's own input freq, since
                # that's how often a new value is available to aggregate/write
                if var.freq is not None and enm.input_freq is not None:
                    if var.freq % enm.input_freq != 0:
                        raise ValueError(
                            f"Output variable {var.name} freq ({var.freq}s) must be a "
                            f"multiple of {enm.name}'s input freq ({enm.input_freq}s)"
                        )
                    ratio = var.freq // enm.input_freq
                else:
                    ratio = 1
                self._output_ratio[var.name] = ratio
                self._output_accum[var.name] = None
                self._output_count[var.name] = 0

                output_var = self.output_ds.createVariable(
                    var.name, "f4", ("time_counter", *var.dims)
                )
                if var.freq is not None:
                    output_var.freq_seconds = var.freq
                    output_var.cell_methods = "time: mean" if ratio > 1 else "time: point"
                self.outputs[var.name] = output_var

        # each output variable advances its own time_counter index, since ENMs
        # (and therefore their outputs) can run at different frequencies
        self._output_write_index = {name: 0 for name in self.outputs}

    def write_output(self, results: Mapping[str, Any]):
        """Write given output results to the output NetCDF dataset.

        Results are accumulated as a running mean until enough calls have
        gathered to match each output variable's own frequency, then the mean
        is written as one time step. Output variables absent from ``results``
        are left untouched.

        Args:
            results: Result after postprocessing.
        """
        for output_name, output in self.outputs.items():
            if output_name not in results:
                continue
            value = np.asarray(results[output_name])
            count = self._output_count[output_name] + 1
            mean = self._output_accum[output_name]
            self._output_accum[output_name] = value.copy() if mean is None else mean + (value - mean) / count
            self._output_count[output_name] = count

            if count < self._output_ratio[output_name]:
                continue

            index = self._output_write_index[output_name]
            output[index, ...] = self._output_accum[output_name]
            self._output_write_index[output_name] = index + 1
            self._output_accum[output_name] = None
            self._output_count[output_name] = 0
        self.output_ds.sync()

class CouplingHub(ENMhub):
    """Coupling hub for eophis orchestration."""

    def __init__(self, experiment_name: str, config_dir: str | Path, output_dir:str | Path, grid: Grid | None = None):
        super().__init__(experiment_name=experiment_name, output_dir=output_dir, grid=grid)
        self.config_dir = Path(config_dir)

    def setup_tunnel_config(self) -> list[dict[str, Any]]:
        """Build eophis tunnel configuration(s) for the registered models' inputs.

        Input variables are grouped by ``(frequency, vertical_levels)``, with
        static variables (``freq is None``) grouped separately, so that each
        distinct group becomes one eophis exchange.

        Returns:
            A list of eophis tunnel configuration dicts, one per label
            (``TO_NEMO_DYNAMIC`` and/or ``TO_NEMO_STATIC``).

        Raises:
            RuntimeError: If no registered model requested any input variables.
        """
        eophis = _load_eophis()

        # group requested input variables by (frequency, vertical levels)
        # done separately for static variables
        dynamic_grouped: dict[tuple[int, int], set[str]] = {}
        static_grouped: dict[int, set[str]] = {}

        for enm in self.enm_models:
            for var in enm.input_variables:
                if var.freq is None:
                    static_grouped.setdefault(var.vertical_levels, set()).add(var.name)
                else:
                    dynamic_grouped.setdefault((var.freq, var.vertical_levels), set()).add(var.name)

        grid = {
            self.grid.name: {
                'npts': (self.grid.nx, self.grid.ny),
                'halos': self.grid.halos,
                'bnd': self.grid.boundary,
                'folding': self.grid.folding,
            }
        }

        tunnel_configs = []

        if dynamic_grouped:
            tunnel_configs.append({
                'label': 'TO_NEMO_DYNAMIC',
                'grids': grid,
                'exchs': [
                    {
                        'freq': freq,
                        'grd': self.grid.name,
                        'lvl': vertical_levels,
                        'in': sorted(names),
                        'out': [],
                    }
                    for (freq, vertical_levels), names in dynamic_grouped.items()
                ],
            })

        if static_grouped:
            tunnel_configs.append({
                'label': 'TO_NEMO_STATIC',
                'grids': grid,
                'exchs': [
                    {
                        'freq': eophis.Freqs.STATIC,
                        'grd': self.grid.name,
                        'lvl': vertical_levels,
                        'in': sorted(names),
                        'out': [],
                    }
                    for vertical_levels, names in static_grouped.items()
                ],
            })

        if not tunnel_configs:
            raise RuntimeError('No input variables were requested by the ENM models')

        return tunnel_configs

    def preproduction(self):
        """Preproduction phase of the eophis coupling.
        
        Generates a namcouple file to be used by the eophis coupling to
        tunnel the required input variables from NEMO to the ENM models.
        At the current stage, the coupling is hardcoded for the ORCA2 grid.
        """
        eophis = _load_eophis()
        eophis.info('========= MORAYS : Pre-Production =========')

        # ocean namelist and timing parameters
        nemo_nml = eophis.FortranNamelist(self.config_dir / 'namelist_ref')
        step, start, stop = nemo_nml.get('rn_Dt','nn_it000','nn_itend')
        total_time = (stop - start + 1) * step

        # setup tunnels
        tunnel_configs = self.setup_tunnel_config()

        # tunnel registration (lazy) compulsory to update namelist
        eophis.register_tunnels( tunnel_configs )

        # write updated namelist
        eophis.write_coupling_namelist( simulation_time=total_time )


    def production(self):
        """Production phase of the eophis coupling.
        Tunnels the required input variables from NEMO to the ENM models and runs inference."""
        # initialize the models
        for enm in self.enm_models:
            enm.initialise()

        # setup the tunnels
        eophis = _load_eophis()
        nemo_nml = eophis.FortranNamelist(self.config_dir / 'namelist_ref')
        step, start, stop = nemo_nml.get('rn_Dt','nn_it000','nn_itend')
        iterations = stop - start + 1
        tunnel_configs = self.setup_tunnel_config()
        
        # tunnel registration (lazy)
        tunnels = eophis.register_tunnels(tunnel_configs)

        if len(tunnels) != len(tunnel_configs):
            raise RuntimeError(
                "Eophis returned a different number of tunnels "
                "than requested tunnel configurations"
            )

        tunnels_by_label = {}

        for index, config in enumerate(tunnel_configs):
            label = config['label']
            tunnel = tunnels[index]

            eophis.info(f"Registered tunnel: {label}")
            tunnels_by_label[label] = tunnel

        dynamic_tunnel = tunnels_by_label.get('TO_NEMO_DYNAMIC')
        static_tunnel = tunnels_by_label.get('TO_NEMO_STATIC')

        # link all tunnels (beware, dormant errors will likely appear here)
        eophis.open_tunnels()

        static_inputs = {}

        # Receive all static inputs
        if static_tunnel is not None:
            for enm in self.enm_models:
                for var in enm.input_variables:
                    if var.freq is None and var.name not in static_inputs:
                        static_inputs[var.name] = static_tunnel.receive(var.name)

        # initialise the output dataset for writing results
        self.initialise_output()

        # run inference for each registered ENM model
        @eophis.all_in_all_out(geo_model=dynamic_tunnel, step=step, niter=iterations)
        def loop_core(**inputs):
            results = {}
            for enm in self.enm_models:
                # eophis returns None for variables not due yet at this ENM's own frequency
                dynamic_values = {
                    var.name: inputs[var.name] for var in enm.input_variables if var.freq is not None
                }
                if any(value is None for value in dynamic_values.values()):
                    continue
                # get the input variables for this ENM model
                enm_inputs = {
                    var.name: (
                        static_inputs[var.name]
                        if var.freq is None
                        else dynamic_values[var.name]
                    )
                    for var in enm.input_variables
                }
                # preprocess the inputs
                preprocessed_inputs = enm.preprocess(enm_inputs)
                # run inference
                outputs = enm.inference(preprocessed_inputs)
                # postprocess the outputs
                enm_results = enm.postprocess(outputs)
                results.update(enm_results)
            self.write_output(results)
            return {}
    
        #  Run
        # +++++
        eophis.starter(loop_core)

        # close the output dataset after finishing the inference loop
        self.output_ds.close()

        for enm in self.enm_models:
            enm.finalise()
            eophis.info(f'Finalised {enm.name}')

    def run(self, exec_mode='prod'):
        """Run the coupling hub in the given eophis execution mode.

        Args:
            exec_mode: Either ``"preprod"`` to run :meth:`preproduction`, or
                ``"prod"`` to run :meth:`production`.

        Raises:
            ValueError: If ``exec_mode`` is neither ``"preprod"`` nor ``"prod"``.
        """
        eophis = _load_eophis()
        eophis.set_mode(exec_mode)

        if exec_mode == 'preprod':
            self.preproduction()
        elif exec_mode == 'prod':
            self.production()
        else:
            raise ValueError(
                f'Unknown execution mode {exec_mode}, use "preprod" or "prod"'
            )

class NetCDFHub(ENMhub):
    """Testing hub that reads required fields from precomputed NetCDF data.
    
    It mimics the preproduction and production phases of the eophis coupling."""

    def __init__(self, experiment_name: str, output_dir: str | Path, data_dir: str | Path, grid: Grid | None = None):
        super().__init__(experiment_name=experiment_name, output_dir=output_dir, grid=grid)
        self.data_dir = Path(data_dir)

    def _to_canonical(self, da: xr.DataArray) -> xr.DataArray:
        """Reorder a NetCDF DataArray to ``([time_counter,] x, y, ...)``.

        Only ``x``, ``y`` and ``time_counter`` are named explicitly. Any possible depth-like
        dimension (``deptht``, ``depthw``, ``nav_lev``, ...) is left as last dimension,
        so ENM ``preprocess``/``inference`` methods see the same ``(x, y[, depth])`` layout 
        eophis delivers through the CouplingHub.
        """
        leading = ("time_counter",) if "time_counter" in da.dims else ()
        return da.transpose(*leading, "x", "y", ...)

    @staticmethod
    def _infer_time_step_seconds(ds: xr.Dataset) -> float:
        """Infer the time step (seconds) from a dataset's ``time_counter`` coordinate."""
        if "time_counter" not in ds.dims:
            raise ValueError("Dataset must have a 'time_counter' dimension to infer the time step.")
        if ds.time_counter.size < 2:
            raise ValueError("Dataset must have at least two time steps to infer the time step.")
        delta = ds.time_counter.isel(time_counter=1).values - ds.time_counter.isel(time_counter=0).values
        return int(delta / np.timedelta64(1, "s"))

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
        dynamic_inputs = {}
        dynamic_freqs = {}
        static_inputs = {}

        n_steps = None
        time_step_seconds = None
        for enm in self.enm_models:
            for var in enm.input_variables:
                with xr.open_dataset(input_variable_paths[var.name]) as ds:
                    da = self._to_canonical(ds[var.name])
                    # some variables in e.g. mesh_mask have time dimension size 1, others don't
                    if var.freq is None:
                        if "time_counter" in da.dims:
                            static_inputs[var.name] = da.isel(time_counter=0).values
                        else:
                            static_inputs[var.name] = da.values
                    else:
                        dynamic_inputs[var.name] = da.values
                        dynamic_freqs[var.name] = var.freq
                        var_steps = ds.sizes['time_counter']
                        if n_steps is None:
                            n_steps = var_steps
                        elif var_steps != n_steps:
                            raise ValueError(f"Inconsistent time_counter length for variable {var!r}")
                        if time_step_seconds is None and var_steps > 1:
                            time_step_seconds = self._infer_time_step_seconds(ds)

        if n_steps is None:
            raise ValueError("No time-varying input variables found to drive the production loop")
        if n_steps > 1 and time_step_seconds is None:
            raise ValueError("Could not infer a time step from any variable's time_counter")

        self.initialise_output()

        for enm in self.enm_models:
            enm.initialise()

        # run inference for each registered ENM model, one time step at a time
        # to mimic eophis' loop_core being called once per coupling step
        for step in range(n_steps):
            it_sec = step * (time_step_seconds or 0)
            step_inputs = {
                **static_inputs,
                **{
                    name: values[step]
                    for name, values in dynamic_inputs.items()
                    if it_sec % dynamic_freqs[name] == 0
                },
            }
            results = {}
            for enm in self.enm_models:
                dynamic_names = [var.name for var in enm.input_variables if var.freq is not None]
                # a variable not in step_inputs this iteration means it will not be read
                if any(name not in step_inputs for name in dynamic_names):
                    continue
                enm_inputs = {var.name: step_inputs[var.name] for var in enm.input_variables}
                preprocessed_inputs = enm.preprocess(enm_inputs)
                outputs = enm.inference(preprocessed_inputs)
                results.update(enm.postprocess(outputs))
            self.write_output(results)

        self.output_ds.close()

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

    def run(self, exec_mode='prod'):
        """Run the NetCDF hub in the given execution mode.

        Args:
            exec_mode: Either ``"preprod"`` to run :meth:`preproduction`, or
                ``"prod"`` to run :meth:`production`.

        Raises:
            ValueError: If ``exec_mode`` is neither ``"preprod"`` nor ``"prod"``.
        """
        if exec_mode == 'preprod':
            self.preproduction()
        elif exec_mode == 'prod':
            self.production()
        else:
            raise ValueError(
                f'Unknown execution mode {exec_mode}, use "preprod" or "prod"'
            )