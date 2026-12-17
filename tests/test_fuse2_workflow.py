"""Tests for FUSE2-compatible FuseFlow model instance generation."""

import os
import re
import subprocess
import tomllib

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from shapely.geometry import box

from fuseflow import FUSEWorkflow


def _build_workflow(tmp_path, **overrides):
    """Create a small synthetic two-HRU workflow for testing."""
    time = pd.date_range("2000-01-01", "2000-01-12", freq="D")
    cat = gpd.GeoDataFrame(
        {"COMID": [101, 102]},
        geometry=[
            box(-114.2, 50.9, -114.1, 51.0),
            box(-114.1, 50.9, -114.0, 51.0),
        ],
        crs="EPSG:4326",
    )
    nx_time = len(time)
    ds = xr.Dataset(
        {
            "precip": (
                ("time", "COMID"),
                np.tile(np.linspace(0.0, 5.0, nx_time)[:, None], (1, 2)),
                {"units": "mm/day"},
            ),
            "temp": (
                ("time", "COMID"),
                np.tile(np.linspace(-5.0, 10.0, nx_time)[:, None], (1, 2)),
                {"units": "degC"},
            ),
        },
        coords={"time": time, "COMID": [101, 102]},
    )
    forcing_file = tmp_path / "forcing.nc"
    ds.to_netcdf(forcing_file)

    streamflow = xr.DataArray(
        np.linspace(1.0, 3.0, nx_time),
        dims="time",
        coords={"time": time},
    )

    kwargs = dict(
        name="TEST",
        cat=cat,
        forcing_vars={"precipitation": "precip", "temperature": "temp"},
        forcing_files=str(forcing_file),
        forcing_units={"precipitation": "mm/day", "temperature": "degC"},
        streamflow=streamflow,
        model_number=[10],
        forcing_time_zone="UTC",
        model_time_zone="UTC",
        settings={
            "start_date": "2000-01-01",
            "end_date": "2000-01-12",
            "start_evaluation": "2000-01-03",
            "end_evaluation": "2000-01-12",
            "output_variables": ["q_instnt", "q_routed", "q_obs"],
            "calibration": {"metric": "KGE", "transfo": "1"},
            "sce": {"maxn": 100, "kstop": 2, "pcento": 0.01},
        },
    )
    kwargs.update(overrides)
    return FUSEWorkflow(**kwargs)


def _write_forcing_file(path, time, hru_ids=(101, 102)):
    """Write a minimal forcing NetCDF file for time-axis tests."""
    nx_time = len(time)
    ds = xr.Dataset(
        {
            "precip": (
                ("time", "COMID"),
                np.tile(
                    np.linspace(0.0, 5.0, nx_time)[:, None],
                    (1, len(hru_ids)),
                ),
                {"units": "mm/day"},
            ),
            "temp": (
                ("time", "COMID"),
                np.tile(
                    np.linspace(-5.0, 10.0, nx_time)[:, None],
                    (1, len(hru_ids)),
                ),
                {"units": "degC"},
            ),
        },
        coords={"time": time, "COMID": list(hru_ids)},
    )
    ds.to_netcdf(path)
    return path


def test_save_generates_fuse2_instance(tmp_path):
    workflow = _build_workflow(tmp_path)
    workflow.run()
    save_path = tmp_path / "instance"
    workflow.save(save_path)

    # FUSE2 TOML control file replaces FUSE1 txt control files
    toml_path = save_path / "TEST_10.toml"
    assert toml_path.exists()
    assert not (save_path / "TEST_10.txt").exists()

    cfg = tomllib.loads(toml_path.read_text())
    assert cfg["filepaths"]["settings_dir"].endswith("/")
    assert cfg["filepaths"]["input_dir"].endswith("/")
    assert cfg["filepaths"]["output_dir"].endswith("/")
    assert os.path.isabs(cfg["filepaths"]["settings_dir"])
    assert cfg["input"]["hydromet_suffix"] == "_input.nc"
    assert cfg["input"]["elevbands_suffix"] == "_elev_bands.nc"
    assert cfg["model"]["constraints_file"] == "fuse_zConstraints_snow.txt"
    assert cfg["model"]["numerics_file"] == "fuse_zNumerix.txt"
    assert cfg["model"]["decisions_file"] == "fuse_zDecisions/fuse_zDecisions_10.txt"
    assert cfg["hydromet_vars"] == {
        "precip": "pr",
        "temp": "temp",
        "pet": "pet",
        "qobs": "q_obs",
    }
    assert cfg["output"]["model_id"] == "10"
    assert cfg["output"]["variables"] == ["q_instnt", "q_routed", "q_obs"]
    assert cfg["run_periods"]["date_start_sim"] == "2000-01-01 00:00:00"
    assert cfg["run_periods"]["date_end_sim"] == "2000-01-12 00:00:00"
    assert cfg["run_periods"]["date_start_eval"] == "2000-01-03 00:00:00"
    assert cfg["run_periods"]["date_end_eval"] == "2000-01-12 00:00:00"
    assert cfg["run_periods"]["numtim_sub_str"] == "-9999"
    assert cfg["calibration"] == {"metric": "KGE", "transfo": "1"}
    assert cfg["sce"] == {"maxn": 100, "kstop": 2, "pcento": 0.01}

    # Updated default settings are copied
    settings_dir = save_path / "settings"
    assert (settings_dir / cfg["model"]["decisions_file"]).exists()
    constraints = (settings_dir / "fuse_zConstraints_snow.txt").read_text()
    assert "REFSINT_0" in constraints
    decision_files = sorted((settings_dir / "fuse_zDecisions").glob("*.txt"))
    assert len(decision_files) == 78
    for decision_file in decision_files:
        text = decision_file.read_text()
        assert "no_intrcep INTRC" in text
        assert "naming convention" in text
    assert not (settings_dir / "input_info.txt").exists()

    # Forcing dataset layout for FUSE2 HRU/point-list mode
    input_path = save_path / "input" / "TEST_input.nc"
    with xr.open_dataset(input_path, decode_cf=False) as raw:
        assert raw.sizes["time"] == 12
        assert raw.sizes["hru"] == 2
        assert raw.sizes["nobs"] == 1
        assert raw.sizes["nbnds"] == 2
        assert list(raw["hru"].values) == [101, 102]
        expected_units = {
            "pr": "millimeter / day",
            "temp": "degree_Celsius",
            "pet": "millimeter / day",
        }
        for var in ("pr", "temp", "pet"):
            assert raw[var].dims == ("time", "hru")
            assert raw[var].attrs["units"] == expected_units[var]
        assert raw["q_obs"].dims == ("time", "nobs")
        assert raw["q_obs"].attrs["units"] == "millimeter / day"
        for coord in ("latitude", "longitude", "cell_area_in_basin"):
            assert raw[coord].dims == ("hru",)
        assert np.all(np.asarray(raw["cell_area_in_basin"].values) > 0)
        assert raw["time"].attrs["bounds"] == "time_bnds"
        assert re.search(
            r"since \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}",
            raw["time"].attrs["units"],
        )
        assert raw["time_bnds"].dims == ("time", "nbnds")
        widths = raw["time_bnds"].values[:, 1] - raw["time_bnds"].values[:, 0]
        assert np.allclose(widths, 1.0)
        for var in ("pr", "temp", "pet", "q_obs"):
            assert np.isfinite(raw[var].values).all()

    with xr.open_dataset(input_path) as ds:
        assert ds["time"].dims == ("time",)
        assert ds["time_bnds"].dims == ("time", "nbnds")

    # Elevation bands layout for FUSE2 HRU/point-list mode
    elev_path = save_path / "input" / "TEST_elev_bands.nc"
    with xr.open_dataset(elev_path) as elev:
        assert elev.sizes["elevation_band"] == 1
        assert elev.sizes["hru"] == 2
        assert elev["mean_elev"].dims == ("elevation_band", "hru")
        assert elev["area_frac"].dims == ("elevation_band", "hru")
        assert np.issubdtype(elev["mean_elev"].dtype, np.floating)
        assert np.allclose(elev["area_frac"].sum("elevation_band").values, 1.0)
        assert not np.any(elev["mean_elev"].values == -9999)


def test_forcing_time_is_sorted_before_use(tmp_path):
    time = pd.date_range("2000-01-01", "2000-01-12", freq="D")
    # Lexicographic file order places the later dates first.
    later = _write_forcing_file(tmp_path / "part_a.nc", time[6:])
    earlier = _write_forcing_file(tmp_path / "part_b.nc", time[:6])
    workflow = _build_workflow(
        tmp_path,
        forcing_files=[str(later), str(earlier)],
    )
    workflow.run()

    resulting_time = pd.DatetimeIndex(workflow.forcing.indexes["time"])
    assert resulting_time.is_monotonic_increasing
    assert list(resulting_time) == list(time)

    save_path = tmp_path / "sorted_instance"
    workflow.save(save_path)
    with xr.open_dataset(save_path / "input" / "TEST_input.nc") as ds:
        assert ds.indexes["time"].is_monotonic_increasing
        assert len(ds.indexes["time"]) == len(time)


def test_forcing_duplicate_timestamps_raise(tmp_path):
    time = pd.date_range("2000-01-01", "2000-01-12", freq="D")
    first = _write_forcing_file(tmp_path / "dup_a.nc", time[:6])
    second = _write_forcing_file(tmp_path / "dup_b.nc", time[5:])
    workflow = _build_workflow(
        tmp_path,
        forcing_files=[str(first), str(second)],
    )
    with pytest.raises(ValueError, match="duplicate timestamps") as exc_info:
        workflow.run()
    assert "2000-01-06" in str(exc_info.value)


def test_forcing_missing_day_raises(tmp_path):
    time = pd.date_range("2000-01-01", "2000-01-12", freq="D")
    gap_file = _write_forcing_file(tmp_path / "gap.nc", time.delete(4))
    workflow = _build_workflow(tmp_path, forcing_files=str(gap_file))
    with pytest.raises(ValueError, match="missing day") as exc_info:
        workflow.run()
    assert "2000-01-05" in str(exc_info.value)


def test_forcing_must_cover_simulation_period(tmp_path):
    workflow = _build_workflow(
        tmp_path,
        settings={"start_date": "2000-01-01", "end_date": "2000-01-20"},
    )
    with pytest.raises(
        ValueError, match="does not cover the simulation period"
    ) as exc_info:
        workflow.run()
    assert "2000-01-13" in str(exc_info.value)


def test_forcing_standard_keys_and_elevation_bands_csv(tmp_path):
    elev_csv = tmp_path / "elev_bands.csv"
    pd.DataFrame({"elev": [1500.0]}).to_csv(elev_csv)
    workflow = _build_workflow(
        tmp_path,
        forcing_vars={"precipitation": "precip", "temperature": "temp"},
        forcing_units={"precipitation": "mm/day", "temperature": "degC"},
        elev_bands=str(elev_csv),
        streamflow=None,
    )
    workflow.run()
    save_path = tmp_path / "instance_standard"
    workflow.save(save_path)

    with xr.open_dataset(save_path / "input" / "TEST_input.nc") as ds:
        assert np.all(np.isfinite(ds["q_obs"].values))
        assert ds["q_obs"].dims == ("time", "nobs")
    with xr.open_dataset(save_path / "input" / "TEST_elev_bands.nc") as elev:
        assert np.allclose(elev["mean_elev"].values, 1500.0)


@pytest.mark.parametrize("bad_key", ["precip", "temp", "pr", "tas", "Precipitation"])
def test_forcing_aliases_are_rejected(tmp_path, bad_key):
    with pytest.raises(ValueError, match="Unsupported forcing key") as exc_info:
        _build_workflow(
            tmp_path,
            forcing_vars={bad_key: "precip", "temperature": "temp"},
        )
    message = str(exc_info.value)
    assert "'precipitation'" in message
    assert "'temperature'" in message


def test_forcing_units_aliases_are_rejected(tmp_path):
    with pytest.raises(ValueError, match="Unsupported forcing key") as exc_info:
        _build_workflow(
            tmp_path,
            forcing_units={"precip": "mm/day", "temp": "degC"},
        )
    message = str(exc_info.value)
    assert "'precipitation'" in message
    assert "'temperature'" in message


def test_forcing_units_is_required():
    with pytest.raises(TypeError, match="forcing_units"):
        FUSEWorkflow()


@pytest.mark.parametrize(
    "partial_units, missing_key",
    [
        ({"precipitation": "mm/day"}, "temperature"),
        ({"temperature": "degC"}, "precipitation"),
    ],
)
def test_forcing_units_require_both_canonical_keys(
    tmp_path, partial_units, missing_key
):
    with pytest.raises(
        ValueError,
        match="forcing_units must define both precipitation and temperature",
    ) as exc_info:
        _build_workflow(tmp_path, forcing_units=partial_units)
    assert f"missing: {missing_key}" in str(exc_info.value)


@pytest.mark.parametrize(
    "invalid_units",
    [
        {"precipitation": "not_a_unit", "temperature": "degC"},
        {"precipitation": "degC", "temperature": "degC"},
    ],
)
def test_forcing_units_must_be_valid_pint_units(tmp_path, invalid_units):
    with pytest.raises(ValueError, match="Invalid unit"):
        _build_workflow(tmp_path, forcing_units=invalid_units)


def test_forcing_vars_require_both_canonical_keys(tmp_path):
    with pytest.raises(
        ValueError, match="must define both precipitation and temperature"
    ) as exc_info:
        _build_workflow(
            tmp_path,
            forcing_vars={"precipitation": "precip"},
        )
    assert "missing: temperature" in str(exc_info.value)


def test_multiple_models_and_custom_output_variables(tmp_path):
    workflow = _build_workflow(
        tmp_path,
        model_number=[2, 10],
        settings={
            "start_date": "2000-01-01",
            "end_date": "2000-01-12",
            "output_variables": ["q_routed"],
        },
    )
    workflow.run()
    save_path = tmp_path / "instance_multi"
    workflow.save(save_path)

    for model in (2, 10):
        toml_path = save_path / f"TEST_{model}.toml"
        assert toml_path.exists()
        cfg = tomllib.loads(toml_path.read_text())
        assert cfg["output"]["model_id"] == str(model)
        assert cfg["output"]["variables"] == ["q_routed"]
        # evaluation defaults to simulation period
        assert cfg["run_periods"]["date_start_eval"] == "2000-01-01 00:00:00"
        assert cfg["run_periods"]["date_end_eval"] == "2000-01-12 00:00:00"
        assert (
            save_path
            / "settings"
            / cfg["model"]["decisions_file"]
        ).exists()


def _find_fuse_executable():
    candidates = [
        os.environ.get("FUSE_EXE"),
        os.path.expanduser("~/github-repos/fuse/bin/fuse.exe"),
    ]
    for candidate in candidates:
        if candidate and os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            return candidate
    return None


@pytest.mark.skipif(
    _find_fuse_executable() is None,
    reason="FUSE2 executable not available (set FUSE_EXE or install ~/github-repos/fuse)",
)
def test_fuse2_run_integration(tmp_path):
    fuse_exe = _find_fuse_executable()
    workflow = _build_workflow(tmp_path)
    workflow.run()
    save_path = tmp_path / "instance_run"
    workflow.save(save_path)

    toml_path = save_path / "TEST_10.toml"
    result = subprocess.run(
        [fuse_exe, "-d", "TEST", "-c", str(toml_path), "-m", "def"],
        cwd=save_path,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + "\n" + result.stderr

    runs_files = list((save_path / "output").glob("TEST_10*_runs_def.nc"))
    para_files = list((save_path / "output").glob("TEST_10*_para_def.nc"))
    assert len(runs_files) == 1
    assert len(para_files) == 1
    with xr.open_dataset(runs_files[0]) as runs:
        assert "q_routed" in runs
        assert np.isfinite(runs["q_routed"].values).all()
