# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- Forcing time-axis validation: timestamps are sorted ascending, and duplicate
  timestamps, missing days, or uncovered simulation-period days raise errors.

### Changed
- Forcing variable/unit keys are now strictly `precipitation` and
  `temperature`; aliases `precip`, `temp`, `pr`, and `tas` are rejected with a
  clear error. Keys are case-sensitive.
- `forcing_units` is now a mandatory keyword-only argument requiring units for
  both input forcing variables; missing or invalid units raise clear errors
  instead of falling back to package defaults.

### Fixed
- Timezone conversion to the model time zone no longer triggers false
  duplicate-timestamp errors during DST fall-back; local-day validation and
  coverage checks now use timezone-aware timestamps.

## [0.2.0] - 2026-12-16

### Added
- FUSE2-compatible TOML control file generation (`<name>_<model>.toml`).
- FUSE2 HRU/point-list hydromet input layout with `time_bnds`, `cell_area_in_basin`,
  and rank-2 `q_obs` (`time`, `nobs`).
- FUSE2 rank-2 elevation-band output layout (`elevation_band`, `hru`).
- FUSE2-compatible default settings: `REFSINT_0` constraint parameter and
  `no_intrcep INTRC` decision in all 78 decision files.
- Configurable output variables, calibration settings, and SCE parameters.
- Test suite covering schema, defaults, and optional FUSE2 integration run.

### Changed
- Migrated generated inputs, settings, and control files from FUSE1 to FUSE2 format.
- Removed obsolete `input_info.txt` default setting and FUSE1 control template.
- Forcing variable/unit keys now accept both `precip`/`temp` and
  `precipitation`/`temperature`.
- Fixed total catchment area calculation to sum across all HRUs.
- Fixed elevation band CSV parsing and per-HRU PET calculation.
- Added missing `jinja2` runtime dependency.

### Fixed
- Fixed streamflow alignment to the forcing time axis.

## [0.1.0] - 2025-07-16

### Added
- Initial release
- Package structure and configuration
