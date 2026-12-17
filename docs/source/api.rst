API Reference
=============

This page documents the public Python API of FuseFlow.

Workflow class
--------------

.. autoclass:: fuseflow.FUSEWorkflow
   :members:
   :show-inheritance:

Workflow attributes
-------------------

After construction, a :class:`~fuseflow.FUSEWorkflow` instance exposes the
following attributes:

``name``
   Domain or workflow name used as the prefix for output files.

``cat``
   Catchment geometry as a :class:`geopandas.GeoDataFrame`.

``forcing_vars``
   Mapping from canonical forcing names (``precipitation``, ``temperature``)
   to source variable names in the forcing NetCDF files.

``forcing_units``
   Mapping from canonical forcing names to the units of the user-supplied
   input forcing data.

``forcing_files``
   Sorted list of forcing NetCDF file paths.

``pet_method``
   Potential evapotranspiration method. Currently only ``"hamon"`` is
   supported.

``model_number``
   List of FUSE model numbers for which TOML control files are generated.

``forcing_time_zone`` / ``model_time_zone``
   Time zones used to normalize forcing timestamps and model-local time.
   Forcing timestamps are converted to ``model_time_zone`` before daily
   resampling; streamflow is expected to already be in ``model_time_zone``.

``streamflow``
   Observed streamflow as an :class:`xarray.DataArray` or NetCDF path, or
   ``None`` when a placeholder streamflow series is used. Streamflow must be
   in ``model_time_zone``; no timezone conversion is applied. Timezone-aware
   data has its timezone stripped to local wall-clock time, and observations
   are reindexed onto the daily model-local forcing time axis (missing dates
   are filled with zero). Values are assumed to be in m³/s and converted to
   mm/day.

``settings``
   Workflow settings dictionary. ``start_date`` and ``end_date`` are
   mandatory. Optional keys include ``start_evaluation``, ``end_evaluation``,
   ``output_variables``, ``calibration``, and ``sce``.

``forcing``
   Processed forcing dataset created by :meth:`~fuseflow.FUSEWorkflow.run`.
   It contains ``pr``, ``temp``, ``pet``, ``q_obs``, coordinates, and
   ``cell_area_in_basin`` in FUSE2 layout.

``elev_bands``
   Elevation-band dataset created by :meth:`~fuseflow.FUSEWorkflow.run`.

Constants and defaults
----------------------

The package uses the following canonical definitions in
``fuseflow._default_dicts``:

- Canonical forcing keys: ``precipitation`` and ``temperature``.
- Canonical FUSE2 internal forcing units: ``millimeter / day`` for
  precipitation and ``celsius`` for temperature.
- Canonical internal forcing variable names: ``pr`` and ``temp``.
- Default output variables: ``q_instnt``, ``q_routed``, and ``q_obs``.
- Default models: all 78 FUSE model configurations.

Templating API
--------------

.. autofunction:: fuseflow.templating.render_control_file

Command-line interface
----------------------

.. autofunction:: fuseflow.cli.main.cli

See :doc:`cli` for CLI configuration and usage details.
