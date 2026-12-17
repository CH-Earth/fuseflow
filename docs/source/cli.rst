Command-Line Interface
======================

FuseFlow provides a command-line interface for generating a FUSE2 model
instance from a JSON configuration file.

Usage
-----

.. code-block:: bash

   fuseflow --json CONFIG_FILE --output-path OUTPUT_DIR [OPTIONS]

Options
-------

``--json``, ``-j``
   Path to the JSON configuration file containing workflow parameters
   (required).

``--output-path``, ``-o``
   Output directory where the workflow results are saved (required).

``--verbose``, ``-v``
   Enable verbose output.

``--version``
   Show the package version and exit.

``--help``
   Show the help message and exit.

Configuration file
------------------

The JSON configuration file uses the same keys as the
:class:`~fuseflow.FUSEWorkflow` constructor:

.. code-block:: json

   {
     "name": "example_workflow",
     "cat": "/path/to/catchment.geojson",
     "forcing_vars": {
       "precipitation": "precipitation",
       "temperature": "temperature"
     },
     "forcing_files": "/path/to/forcing/files/",
     "forcing_units": {
       "precipitation": "mm/day",
       "temperature": "degC"
     },
     "pet_method": "hamon",
     "model_number": [10],
     "forcing_time_zone": "UTC",
     "model_time_zone": "America/Edmonton",
     "streamflow": "/path/to/streamflow.nc",
     "settings": {
       "start_date": "2000-01-01",
       "end_date": "2010-12-31",
       "start_evaluation": "2005-01-01",
       "end_evaluation": "2010-12-31"
     }
   }

Required fields
~~~~~~~~~~~~~~~

- ``cat``: Path to catchment vector data.
- ``forcing_vars``: Mapping with ``precipitation`` and ``temperature`` source
  variable names.
- ``forcing_files``: Forcing files directory or list of file paths.
- ``forcing_units``: Mapping with units for both ``precipitation`` and
  ``temperature``.
- ``settings.start_date``: Simulation start date.
- ``settings.end_date``: Simulation end date.

Optional fields
~~~~~~~~~~~~~~~

- ``name``: Workflow/domain name (default: ``"fuse_models"``).
- ``pet_method``: PET method (default: ``"hamon"``).
- ``model_number``: Model number(s) to generate (default: all 78 FUSE
  configurations).
- ``forcing_time_zone``: Forcing data time zone (default: ``"UTC"``).
- ``model_time_zone``: Model time zone (auto-detected if omitted).
- ``streamflow``: Path to streamflow observation file. Observations must be in
  ``model_time_zone``; no timezone conversion is applied. They are reindexed
  onto the daily model-local forcing time axis (missing dates are filled with
  zero), and values are assumed to be in m³/s and converted to mm/day.
- ``elev_bands``: Path to elevation bands CSV or a numeric elevation.
- ``settings.start_evaluation`` / ``settings.end_evaluation``: Evaluation
  period (defaults to the simulation period).
- ``settings.output_variables``: FUSE2 output variables (default:
  ``["q_instnt", "q_routed", "q_obs"]``).
- ``settings.calibration``: Dictionary with ``metric`` and ``transfo``.
- ``settings.sce``: Dictionary with ``maxn``, ``kstop``, and ``pcento``.

Example
-------

.. code-block:: bash

   fuseflow --json config.json --output-path ./results --verbose

The command creates the FUSE2 instance described in :doc:`examples` and prints
the saved output path. Successful output includes:

.. code-block:: text

   ✓ Outputs saved to /path/to/results
