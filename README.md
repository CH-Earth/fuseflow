# FuseFlow

A Python package for building FUSE2 hydrological model instances.

FuseFlow generates FUSE2-compatible inputs and settings:

- HRU/point-list NetCDF hydromet input (`time`, `hru`, `nobs`, `nbnds` dimensions)
- NetCDF elevation bands in FUSE2 rank-2 (`elevation_band`, `hru`) layout
- FUSE2 TOML control files (`<name>_<model>.toml`)
- FUSE2-compatible default constraints and 78 decision files (including `INTRC`)

## Installation

### From Source
```bash
git clone https://github.com/kasra-keshavarz/fuseflow.git
cd fuseflow
pip install -e .
```

### Development Installation
```bash
git clone https://github.com/kasra-keshavarz/fuseflow.git
cd fuseflow
pip install -e ".[dev]"
```

## Quick Start

### Python API

```python
from fuseflow import FUSEWorkflow

# Create a workflow instance
workflow = FUSEWorkflow(
    name="my_workflow",
    cat="/path/to/catchment.geojson",
    forcing_vars={"precipitation": "precipitation", "temperature": "temperature"},
    forcing_files="/path/to/forcing/files/",
    forcing_units={"precipitation": "mm/day", "temperature": "degC"},
    settings={"start_date": "2000-01-01", "end_date": "2010-12-31"}
)

# Run the workflow
result = workflow.run()
print(result)

# Save the FUSE2 model instance
workflow.save("/path/to/output/")
```

The only accepted forcing variable/unit keys are `precipitation` and
`temperature` (case-sensitive). The values in `forcing_vars` are the source
variable names in your forcing NetCDF files (for example,
`{"precipitation": "pr", "temperature": "temp"}`). `forcing_units` is mandatory
and must provide the units of the input forcing data for both keys (for
example, `{"precipitation": "mm/day", "temperature": "degC"}`). Model numbers
default to all 78 FUSE configurations; pass e.g. `model_number=[10]` to
generate a single TOML file.

### Command Line Interface

The package also provides a CLI for running workflows from JSON configuration files:

```bash
# Run a workflow from a configuration file
fuseflow --json config.json --output-path ./results

# Run with verbose output
fuseflow --json config.json --output-path ./results --verbose

# Show help
fuseflow --help

# Show version
fuseflow --version
```

See [CLI_USAGE.md](CLI_USAGE.md) for detailed CLI documentation and examples.

## Running the generated instance with FUSE2

FuseFlow writes one TOML control file per model at the output root:

```text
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
```

Run FUSE2 with:

```bash
/path/to/fuse/bin/fuse.exe \
    -d <name> \
    -c <output-path>/<name>_<model>.toml \
    -m def
```

FUSE2 writes output to `<output-path>/output/`. The `[filepaths]` entries in
the generated TOML are absolute paths ending with `/`, as required by FUSE2.

## Documentation

Package API documentation and usage guides are in the [`docs/`](docs/)
directory and can be built with Sphinx:

```bash
pip install -e ".[docs]"
cd docs
make html
```

FUSE2 documentation is available at:
https://ch-earth-fuse.readthedocs.io/en/latest/

## Development

### Setting up the development environment

1. Clone the repository:
   ```bash
   git clone https://github.com/kasra-keshavarz/fuseflow.git
   cd fuseflow
   ```

2. Install in development mode with dev dependencies:
   ```bash
   pip install -e ".[dev]"
   ```

3. Install pre-commit hooks:
   ```bash
   pre-commit install
   ```

### Running Tests

```bash
# Run all tests
pytest

# Run tests with coverage
pytest --cov=fuseflow --cov-report=html
```

Tests that invoke the FUSE2 executable are skipped unless the binary is
available at `~/github-repos/fuse/bin/fuse.exe` or specified via the
`FUSE_EXE` environment variable.

### Code Quality

```bash
# Format code
black src tests

# Lint code
flake8 src tests

# Type checking
mypy src
```

### Building the Package

```bash
# Build source and wheel distributions
python -m build
```

## Contributing

1. Fork the repository
2. Create a feature branch (`git checkout -b feature/amazing-feature`)
3. Make your changes
4. Add tests for your changes
5. Ensure all tests pass and code is properly formatted
6. Commit your changes and push to the branch
7. Open a Pull Request

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Changelog

See [CHANGELOG.md](CHANGELOG.md) for a list of changes.
