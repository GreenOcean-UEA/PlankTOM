enm_hub
=======

Python interface for coupling Ecological Niche Models (ENMs) to PlankTOM-NEMO.
See :doc:`../writing_enms` for how to write an ENM with it,
:doc:`../developer/enm_coupling` for how the coupling works, and
:doc:`../testing/enm_integration` for the coupled integration test.

..
   Static copy of the autodoc output for inference/enm_hub.py (on the
   29-with-eophis branch), so this page builds without that code. Update it
   when the docstrings there change.

.. py:module:: enm_hub

Hub for coupling Ecological Niche Models to PlankTOM-NEMO.

Provides the :class:`ENM` interface that ENMs will implement,
along with two hubs that drive the overall workflow:

- :class:`CouplingHub` couples ENMs to a live PlankTOM-NEMO run via ``eophis``.
- :class:`NetCDFHub` replays the same workflow against precomputed NetCDF
  output, for testing and validation without running PlankTOM-NEMO.

.. py:class:: Grid(name: str = 'ORCA2', nx: int = 180, ny: int = 148, nz: int = 31, halos: int = 0, boundary: tuple[str, str] = ('cyclic', 'NFold'), folding: tuple[str, str] = ('T', 'T'))

   Shared horizontal grid geometry for tunnel setup.

   Defaults to the ORCA2 grid.

.. py:class:: Variable(name: str, vertical_levels: int = 31, freq: int | None = 5400)

   Metadata for coupled input/output variable.

   Eophis needs this metadata during preproduction (namcouple/tunnel setup).

   .. py:property:: dims

      Dimension names for this variable, based on ``vertical_levels``.

.. py:class:: ENM(name: str | None = None, preprocess_fn: Callable[[Mapping[str, Any]], Mapping[str, Any]] | None = None, postprocess_fn: Callable[[Mapping[str, Any]], Mapping[str, Any]] | None = None, input_variables: list[Variable] | None = None, output_variables: list[Variable] | None = None, grid: Grid | None = None)

   Bases: :py:class:`abc.ABC`

   Abstract interface for any PlankTOM ENM model.

   The ENM defines the model lifecycle and the names of the inputs it expects.
   ``preprocess`` and ``postprocess`` are optional input functions that can
   be supplied through the constructor or overridden by concrete implementations.

   :param name: Model name, used in logging. Defaults to the class name.
   :param preprocess_fn: Optional function applied to raw inputs before inference.
   :param postprocess_fn: Optional function applied to raw outputs after inference.
   :param input_variables: Variables this model expects as input.
   :param output_variables: Variables this model produces as output.
   :param grid: Horizontal grid geometry. Overwritten with the owning hub's grid
                on :meth:`CouplingHub.register` / :meth:`NetCDFHub.register`.


   .. py:method:: initialise()
      :abstractmethod:

      Initialise the model.

   .. py:method:: inference(inputs: Mapping[str, Any]) -> Mapping[str, Any]
      :abstractmethod:

      Run one inference step.

   .. py:method:: finalise()
      :abstractmethod:

      Clean up or persist any output.

   .. py:method:: preprocess(raw_inputs: Mapping[str, Any]) -> Mapping[str, Any]

      Preprocess the raw inputs before inference.

   .. py:method:: postprocess(raw_outputs: Mapping[str, Any]) -> Mapping[str, Any]

      Postprocess the raw outputs after inference.

.. py:class:: ENMhub(experiment_name: str, output_dir: str | Path, grid: Grid | None = None)

   Hub for orchestrating ENM models.

   .. py:method:: register(enm: ENM)

      Register an ENM model with this hub.

      :param enm: The model to register. Its grid is set to the hub's grid.

      :raises TypeError: If ``enm`` is not a :class:`ENM`.
      :raises ValueError: If ``enm`` was built with a different grid.


   .. py:method:: list_ENMs() -> list[str]

      List the names of all registered ENM models.

   .. py:method:: initialise_output()

      Initialise an output file for all registered ENM models.

      :param None:


   .. py:method:: write_output(results: Mapping[str, Any])

      Write given output results to the output NetCDF dataset.

      Results are accumulated as a running mean until enough calls have
      gathered to match each output variable's own frequency, then the mean
      is written as one time step. Output variables absent from ``results``
      are left untouched.

      :param results: Result after postprocessing.


.. py:class:: CouplingHub(experiment_name: str, config_dir: str | Path, output_dir: str | Path, grid: Grid | None = None)

   Bases: :py:class:`ENMhub`

   Coupling hub for eophis orchestration.

   .. py:method:: setup_tunnel_config() -> list[dict[str, Any]]

      Build eophis tunnel configuration(s) for the registered models' inputs.

      Input variables are grouped by ``(frequency, vertical_levels)``, with
      static variables (``freq is None``) grouped separately, so that each
      distinct group becomes one eophis exchange.

      :returns: A list of eophis tunnel configuration dicts, one per label
                (``TO_NEMO_DYNAMIC`` and/or ``TO_NEMO_STATIC``).

      :raises RuntimeError: If no registered model requested any input variables.


   .. py:method:: preproduction()

      Preproduction phase of the eophis coupling.

      Generates a namcouple file to be used by the eophis coupling to
      tunnel the required input variables from NEMO to the ENM models.
      At the current stage, the coupling is hardcoded for the ORCA2 grid.

   .. py:method:: production()

      Production phase of the eophis coupling.
      Tunnels the required input variables from NEMO to the ENM models and runs inference.

   .. py:method:: run(exec_mode='prod')

      Run the coupling hub in the given eophis execution mode.

      :param exec_mode: Either ``"preprod"`` to run :meth:`preproduction`, or
                        ``"prod"`` to run :meth:`production`.

      :raises ValueError: If ``exec_mode`` is neither ``"preprod"`` nor ``"prod"``.


.. py:class:: NetCDFHub(experiment_name: str, output_dir: str | Path, data_dir: str | Path, grid: Grid | None = None)

   Bases: :py:class:`ENMhub`

   Testing hub that reads required fields from precomputed NetCDF data.

   It mimics the preproduction and production phases of the eophis coupling.

   .. py:method:: preproduction()

      Mimics the preproduction phase of the eophis coupling.

      Instead of generating a namcouple file, it generates a
      text file with the paths to the NetCDF files containing
      the required input variables for the registered ENM models.

   .. py:method:: production()

      Mimics the production phase of the eophis coupling.

      Instead of tunneling the input variables from NEMO via eophis coupling,
      it reads them from the NetCDF files specified in the "input_variables.txt"
      file generated during preproduction. The NetCDF files are expected to be
      the output from a PlankTOM simulation.

   .. py:method:: run(exec_mode='prod')

      Run the NetCDF hub in the given execution mode.

      :param exec_mode: Either ``"preprod"`` to run :meth:`preproduction`, or
                        ``"prod"`` to run :meth:`production`.

      :raises ValueError: If ``exec_mode`` is neither ``"preprod"`` nor ``"prod"``.
