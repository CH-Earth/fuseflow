Examples
========

Creating a workflow
-------------------

A minimal Python workflow requires a catchment, forcing variables, forcing
files, forcing units, and simulation start/end dates:

.. code-block:: python

   from fuseflow import FUSEWorkflow

   workflow = FUSEWorkflow(
       name="my_workflow",
       cat="/path/to/catchment.geojson",
       forcing_vars={
           "precipitation": "pr",
           "temperature": "temp",
       },
       forcing_files="/path/to/forcing/",
       forcing_units={
           "precipitation": "mm/day",
           "temperature": "degC",
       },
       model_number=[10],
       forcing_time_zone="UTC",
       model_time_zone="UTC",
       settings={
           "start_date": "2000-01-01",
           "end_date": "2010-12-31",
           "start_evaluation": "2005-01-01",
           "end_evaluation": "2010-12-31",
           "output_variables": ["q_instnt", "q_routed", "q_obs"],
           "calibration": {"metric": "KGE", "transfo": "1"},
           "sce": {"maxn": 100, "kstop": 2, "pcento": 0.01},
       },
   )

   result = workflow.run()
   print(result)

   workflow.save("/path/to/output/")

Input requirements
------------------

Forcing data
~~~~~~~~~~~~

- Forcing files must be NetCDF files with a standard ``datetime64`` time
  coordinate.
- The time axis can span multiple files; timestamps are sorted ascending and
  must be unique, daily, and contiguous over the simulation period.
- Each forcing file must have exactly one non-time spatial dimension containing
  integer HRU IDs. The catchment data must contain matching IDs.
- ``forcing_vars`` must define both ``precipitation`` and ``temperature``.
  Their values are the source variable names in the forcing NetCDF files.
- ``forcing_units`` is mandatory and must define valid Pint units for both
  ``precipitation`` and ``temperature``. Units must be dimensionally compatible
  with FUSE2's internal units (``millimeter / day`` and ``celsius``).

Catchment data
~~~~~~~~~~~~~~

- ``cat`` must be a GeoPandas ``GeoDataFrame`` or a path to a vector file
  readable by GeoPandas.
- The catchment must contain an ID field matching the forcing spatial
  dimension.
- If no CRS is defined, EPSG:4326 is assumed with a warning.

Streamflow and elevation bands
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- ``streamflow`` can be an ``xarray.DataArray`` along ``time`` or a NetCDF
  path containing a ``q_obs`` variable. If omitted, a placeholder series of
  ones is used.
- Streamflow must be in the model time zone (``model_time_zone``). No timezone
  conversion is applied: timezone-aware timestamps are stripped to their local
  wall-clock time, and observations are reindexed directly onto the daily
  model-local forcing time axis. Timestamps must align with the forcing daily
  dates; missing dates are filled with zero.
- Streamflow values are assumed to be in m³/s and are converted to mm/day
  using catchment area.
- ``elev_bands`` can be a CSV path, a numeric elevation in meters, or omitted
  to use the default 1000 m single elevation band.

Loading from dictionaries or JSON
---------------------------------

Use :meth:`~fuseflow.FUSEWorkflow.from_dict`,
:meth:`~fuseflow.FUSEWorkflow.from_json`, or
:meth:`~fuseflow.FUSEWorkflow.from_json_file` to construct a workflow from
configuration data:

.. code-block:: python

   config = {
       "name": "my_workflow",
       "cat": "/path/to/catchment.geojson",
       "forcing_vars": {"precipitation": "pr", "temperature": "temp"},
       "forcing_files": "/path/to/forcing/",
       "forcing_units": {"precipitation": "mm/day", "temperature": "degC"},
       "settings": {
           "start_date": "2000-01-01",
           "end_date": "2010-12-31",
       },
   }

   workflow = FUSEWorkflow.from_dict(config)

Generated FUSE2 instance
------------------------

.. code-block:: text

   <output-path>/
   ├── settings/
   │   ├── fuse_zConstraints_snow.txt
   │   ├── fuse_zNumerix.txt
   │   ├── fuse_zDecisions/
   │   └── readme.md
   ├── input/
   │   ├── <name>_input.nc
   │   └── <name>_elev_bands.nc
   ├── output/
   └── <name>_<model>.toml

Run FUSE2 with the generated control file:

.. code-block:: bash

   /path/to/fuse/bin/fuse.exe \
       -d <name> \
       -c <output-path>/<name>_<model>.toml \
       -m def
