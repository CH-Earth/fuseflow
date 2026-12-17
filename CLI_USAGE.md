# FuseFlow CLI Usage

The FuseFlow package includes a command-line interface (CLI) that allows you to
run workflows from JSON configuration files and generate FUSE2 model instances.

## Installation

After installing the package, the CLI will be available as the `fuseflow` command.

## Basic Usage

```bash
fuseflow --json CONFIG_FILE --output-path OUTPUT_DIR [OPTIONS]
```

### Options

- `--json`, `-j`: Path to the JSON configuration file containing workflow parameters (required)
- `--output-path`, `-o`: Output directory path where the workflow results will be saved (required)
- `--verbose`, `-v`: Enable verbose output
- `--version`: Show the version and exit
- `--help`: Show help message and exit

## Configuration File Format

The configuration file should be a JSON file with the following structure:

```json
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
```

The only accepted forcing keys are `precipitation` and `temperature`
(case-sensitive). In `forcing_vars`, values are the source variable names in
the forcing NetCDF files (for example,
`{"precipitation": "pr", "temperature": "temp"}`). `forcing_units` is
mandatory and must define units for both keys.

### Required Fields

- `cat`: Path to catchment GeoJSON/Shapefile or GeoDataFrame
- `forcing_vars`: Mapping with precipitation and temperature source variable names
- `forcing_files`: Path to forcing files directory or list of file paths
- `forcing_units`: Mapping with units for both precipitation and temperature
- `settings.start_date`: Start date for the simulation
- `settings.end_date`: End date for the simulation

### Optional Fields

- `name`: Name of the workflow/domain (default: "fuse_models")
- `pet_method`: Method for PET calculation (default: "hamon")
- `model_number`: Model number(s) to use (default: all 78 FUSE model structures)
- `forcing_time_zone`: Time zone for forcing data (default: "UTC")
- `model_time_zone`: Time zone for model (auto-detected if not provided)
- `streamflow`: Path to streamflow observation file. Observations must be in the model time zone (`model_time_zone`); no timezone conversion is applied. They are reindexed onto the daily model-local forcing time axis (missing dates are filled with zero), and values are assumed to be in m³/s and converted to mm/day
- `elev_bands`: Path to elevation bands CSV file (optional; defaults to 1000 m)
- `settings.start_evaluation` / `settings.end_evaluation`: Evaluation period
  (default to the simulation period if omitted)
- `settings.output_variables`: List of FUSE2 output variables (default:
  `["q_instnt", "q_routed", "q_obs"]`)
- `settings.calibration`: Optional dictionary with `metric` (default `"KGE"`)
  and `transfo` (default `"1"`)
- `settings.sce`: Optional dictionary with `maxn` (default 20), `kstop`
  (default 3), and `pcento` (default 0.001)

## Examples

### Basic usage:
```bash
fuseflow --json config.json --output-path ./results
```

### With verbose output:
```bash
fuseflow --json config.json --output-path ./results --verbose
```

### Show help:
```bash
fuseflow --help
```

### Show version:
```bash
fuseflow --version
```

## Output Structure

The CLI creates a FUSE2 model instance in the output path:

```text
output_path/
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

The generated TOML control files contain absolute paths with trailing `/`
required by FUSE2. Run the model with:

```bash
/path/to/fuse/bin/fuse.exe \
    -d <name> \
    -c <output_path>/<name>_<model>.toml \
    -m def
```

## Error Handling

The CLI provides informative error messages for common issues:

- Missing or invalid configuration file
- Invalid JSON syntax
- Missing required configuration parameters
- Invalid parameter values
- File system errors

Use the `--verbose` flag to get detailed error information and stack traces for debugging.
