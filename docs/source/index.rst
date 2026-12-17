FuseFlow
========

FuseFlow is a Python package for building FUSE2 hydrological model instances.
It prepares FUSE2-compatible hydromet input data, elevation bands, settings,
and TOML control files.

Features
--------

- Builds FUSE2 HRU/point-list NetCDF hydromet input files
  (``time``, ``hru``, ``nobs``, ``nbnds`` dimensions).
- Converts user-supplied forcing data to FUSE2 units using Pint.
- Calculates potential evapotranspiration (Hamon method) and prepares
  observed streamflow.
- Writes FUSE2 rank-2 elevation-band files and one TOML control file per model.
- Supports configuration through the Python API, dictionaries/JSON files, and
  a command-line interface.

Installation
------------

Install from source:

.. code-block:: bash

   git clone https://github.com/CH-Earth/fuseflow.git
   cd fuseflow
   pip install -e .

To install documentation dependencies or development dependencies:

.. code-block:: bash

   pip install -e ".[docs]"
   pip install -e ".[dev]"

Quick start
-----------

.. code-block:: python

   from fuseflow import FUSEWorkflow

   workflow = FUSEWorkflow(
       name="my_workflow",
       cat="/path/to/catchment.geojson",
       forcing_vars={
           "precipitation": "precipitation",
           "temperature": "temperature",
       },
       forcing_files="/path/to/forcing/files/",
       forcing_units={
           "precipitation": "mm/day",
           "temperature": "degC",
       },
       settings={
           "start_date": "2000-01-01",
           "end_date": "2010-12-31",
       },
   )

   workflow.run()
   workflow.save("/path/to/output/")

The forcing keys ``precipitation`` and ``temperature`` are mandatory and
case-sensitive in both ``forcing_vars`` and ``forcing_units``.
``forcing_units`` describes the units of the input forcing data and must be
provided explicitly.

Documentation
-------------

.. toctree::
   :maxdepth: 2
   :caption: Contents

   api
   examples
   cli

Indices and tables
------------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
