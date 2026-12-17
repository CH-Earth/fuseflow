"""Core functionality for FuseFlow package (FUSE2)."""
# internal imports
from ._default_dicts import (
    default_forcing_keys,
    default_forcing_units,
    default_forcing_vars,
    default_models,
    default_output_variables,
)

from .utils import _calculate_polygon_areas

from .templating import render_control_file

# built-in imports
import glob
import os
import warnings
import json
import shutil
import sys
import re

from typing import (
    Dict,
    Sequence,
    Union
)
from dateutil import parser


# third-party imports
import xarray as xr
import cdo
import geopandas as gpd
import pandas as pd
import pint_xarray
import pint_pandas
import pint
import pyet
import numpy as np
import timezonefinder

# define types
try:
    from os import PathLike
except ImportError:
    PathLike = str
else:
    PathLike = Union[str, PathLike]

# global variables
pkgdir = sys.modules['fuseflow'].__path__[0]
setting_path = os.path.join(pkgdir, 'default_settings')

def _validate_forcing_keys(mapping: Dict[str, str]) -> Dict[str, str]:
    """Validate that forcing variable/unit keys use canonical names."""
    validated = {}
    valid_keys = ", ".join(f"'{key}'" for key in default_forcing_keys)
    for key, value in (mapping or {}).items():
        if key not in default_forcing_keys:
            raise ValueError(
                f"Unsupported forcing key '{key}'. Use only: {valid_keys}."
            )
        validated[key] = value
    return validated


def _validate_forcing_units(mapping: Dict[str, str]) -> Dict[str, str]:
    """Validate that mandatory forcing units are provided and convertible."""
    if not isinstance(mapping, dict):
        raise TypeError(
            "forcing_units must be a dictionary mapping 'precipitation' and "
            "'temperature' to unit strings."
        )
    validated = _validate_forcing_keys(mapping)
    missing_keys = [
        key for key in default_forcing_keys
        if key not in validated
    ]
    if missing_keys:
        raise ValueError(
            "forcing_units must define both precipitation and temperature "
            f"(missing: {', '.join(missing_keys)})"
        )

    ureg = pint.UnitRegistry(force_ndarray_like=True)
    for canonical, unit in validated.items():
        if not isinstance(unit, str):
            raise TypeError(
                f"Unit for forcing variable '{canonical}' must be a string."
            )
        try:
            ureg.Quantity(1.0, unit).to(default_forcing_units[canonical])
        except (pint.UndefinedUnitError, pint.DimensionalityError, ValueError):
            raise ValueError(
                f"Invalid unit '{unit}' for forcing variable '{canonical}'. "
                "Provide a valid pint unit compatible with "
                f"'{default_forcing_units[canonical]}'."
            )
    return validated


def _preview_values(values, limit: int = 10) -> str:
    """Format a truncated, comma-separated preview of values for error messages."""
    values = [str(v) for v in values]
    preview = ", ".join(values[:limit])
    if len(values) > limit:
        preview += f", ... ({len(values) - limit} more)"
    return preview


def _validate_forcing_time_index(
    time_index: pd.DatetimeIndex,
    start_date: str = None,
    end_date: str = None,
) -> None:
    """Validate a time index is unique, contiguous daily, and covers the run period."""
    if len(time_index) == 0:
        raise ValueError("Forcing data has an empty time dimension.")
    if time_index.isna().any():
        raise ValueError("Forcing time coordinate contains NaT values.")

    # Duplicate detection uses absolute timestamps. For timezone-aware indexes,
    # repeated local wall-clock times during a DST fall-back are distinct
    # timestamps with different UTC offsets and are not duplicates.
    if time_index.has_duplicates:
        duplicates = (
            time_index[time_index.duplicated(keep=False)]
            .unique()
            .sort_values()
        )
        rendered = [ts.strftime('%Y-%m-%d %H:%M:%S') for ts in duplicates]
        raise ValueError(
            "Forcing data contains duplicate timestamps: "
            f"{_preview_values(rendered)}"
        )

    # Missing-day and coverage checks operate on local calendar dates.
    wall_time = (
        time_index.tz_localize(None)
        if time_index.tz is not None
        else time_index
    )
    days = pd.DatetimeIndex(wall_time.normalize()).unique().sort_values()
    expected_days = pd.date_range(start=days.min(), end=days.max(), freq='D')
    missing_days = expected_days.difference(days)
    if len(missing_days) > 0:
        rendered = [d.strftime('%Y-%m-%d') for d in missing_days]
        raise ValueError(
            "Forcing data has missing day(s) in its time series: "
            f"{_preview_values(rendered)}"
        )

    if start_date is not None and end_date is not None:
        start_day = pd.Timestamp(parser.parse(str(start_date)).date())
        end_day = pd.Timestamp(parser.parse(str(end_date)).date())
        if end_day < start_day:
            raise ValueError(
                f"Invalid simulation period: end_date ({end_day.date()}) is before "
                f"start_date ({start_day.date()})."
            )
        required_days = pd.date_range(start=start_day, end=end_day, freq='D')
        missing_required = required_days.difference(days)
        if len(missing_required) > 0:
            rendered = [d.strftime('%Y-%m-%d') for d in missing_required]
            raise ValueError(
                "Forcing data does not cover the simulation period "
                f"({start_day.date()} to {end_day.date()}); missing day(s): "
                f"{_preview_values(rendered)}"
            )


def _validate_forcing_time(
    ds: xr.Dataset,
    start_date: str = None,
    end_date: str = None,
) -> xr.Dataset:
    """Sort the forcing time axis and validate it is unique, contiguous daily, and covers the run period."""
    if ds.sizes.get('time', 0) == 0:
        raise ValueError("Forcing data has an empty time dimension.")
    if not np.issubdtype(ds['time'].dtype, np.datetime64):
        raise ValueError(
            "Forcing time coordinate must be a standard datetime64 coordinate "
            f"(found dtype {ds['time'].dtype})."
        )

    ds = ds.sortby('time')
    time_index = pd.DatetimeIndex(ds.indexes['time'])
    _validate_forcing_time_index(
        time_index,
        start_date=start_date,
        end_date=end_date,
    )
    return ds


class FUSEWorkflow:
    """A class representing a FUSE workflow."""

    def __init__(
        self,
        name: str = "fuse_models",
        cat: gpd.GeoDataFrame | PathLike = None, # type: ignore
        forcing_vars: Dict[str, str] = {},
        forcing_files: Sequence[PathLike] | PathLike = None, # type: ignore
        pet_method: str = "hamon",
        model_number: Sequence[int] | int = default_models, # HBV-96 and GR4J as default models
        forcing_time_zone: str = None,
        model_time_zone: str = None,
        streamflow: xr.DataArray | PathLike = None, # type: ignore
        elev_bands: PathLike | str = None, # type: ignore
        settings: Dict = {},
        *,
        forcing_units: Dict[str, str],
    ) -> 'FUSEWorkflow':
        """
        Initialize the FUSE workflow with forcing variables, files, units, PET method, and model number.

        Parameters
        ----------
        forcing_vars : Dict[str, str], optional
            Dictionary mapping canonical forcing names to variable names in the
            forcing files. Valid keys are exactly `precipitation` and
            `temperature` (case-sensitive); both are mandatory. Values are the
            source variable names in the forcing files.
        forcing_files : Sequence[PathLike] | PathLike, optional
            Sequence of paths to forcing files or a single path, by default None
        forcing_units : Dict[str, str]
            Mandatory dictionary of units for the input forcing variables,
            keyed by exactly `precipitation` and `temperature` (case-sensitive);
            both are required. Values must be valid pint units compatible with
            the internal FUSE2 units (`millimeter / day` for precipitation and
            `celsius` for temperature).
        pet_method : str, optional
            Method for calculating potential evapotranspiration, by default "hamon"
        model_number : Sequence[int] | int, optional
            Model number(s) to be used in the workflow, by default [7, 37] (HBV-96 and GR4J)
        forcing_time_zone : str, optional
            Time zone for the forcing data, by default None.
            If None, it will default to 'UTC'.
        model_time_zone : str, optional
            Time zone for the model, by default None.
            If None, it will be autodetected based on the catchment's centroid coordinates.
        cat : gpd.GeoDataFrame | PathLike, optional
            Catchment data as a GeoDataFrame or a path to a GeoJSON file, by default None.
            If None, it raises a ValueError.
        streamflow : xr.DataArray | PathLike, optional
            Streamflow data as an xarray.DataArray or path to a NetCDF file
            containing a 'q_obs' variable, by default None. Streamflow
            timestamps must be in the model time zone (`model_time_zone`); no
            timezone conversion is applied. Timezone-aware timestamps are
            stripped to their local wall-clock time, and observations are
            reindexed onto the daily model-local forcing timeline (missing
            dates are filled with zero). Values are assumed to be in m ** 3 / s
            and converted to mm/day using catchment area.

        Raises
        ------
        ValueError
            If forcing files are not provided or are not in the correct format.
        TypeError
            If forcing files are not a sequence or a PathLike object.

        Notes
        -----
        - `pet_method` only accepts "hamon" as a valid method. Other methods
           will be added in the future.
        """
        # assing the name of the workflow
        self.name = name

        # assign the catchment (cat) as a GeoDataFrame or PathLike
        if cat is None:
            raise ValueError("Catchment (cat) must be provided as a GeoDataFrame or PathLike.")
        if isinstance(cat, gpd.GeoDataFrame):
            self.cat = cat
        elif isinstance(cat, PathLike):
            self.cat = gpd.read_file(cat)
        else:
            raise TypeError("cat must be a GeoDataFrame or a PathLike object.")
        
        # validate and assign forcing variables using canonical keys
        self.forcing_vars = _validate_forcing_keys(forcing_vars)
        missing_forcing_vars = [
            key for key in default_forcing_keys
            if key not in self.forcing_vars
        ]
        if missing_forcing_vars:
            raise ValueError(
                "forcing_vars must define both precipitation and temperature "
                f"(missing: {', '.join(missing_forcing_vars)})"
            )

        # if not a list of forcing files and is a PathLike, read the files using glob.glob
        if isinstance(forcing_files, (str, PathLike)):
            forcing_files_path = os.fspath(forcing_files)
            if os.path.isfile(forcing_files_path):
                forcing_files = [forcing_files_path]
            else:
                forcing_files = glob.glob(
                    os.path.join(forcing_files_path, "**/*.nc*"), recursive=True
                )

        # if not, then the user must provide a list of forcing files in NetCDF format
        # assigning a class attribute
        self.forcing_files = forcing_files

        # validate mandatory forcing units using canonical keys
        self.forcing_units = _validate_forcing_units(forcing_units)

        # assign pet method
        self.pet_method = pet_method

        # assign model number
        if isinstance(model_number, int):
            model_number = [model_number]
        self.model_number = model_number

        # assign time zones
        self.forcing_time_zone = forcing_time_zone
        self.model_time_zone = model_time_zone

        # streamflow data
        if isinstance(streamflow, PathLike):
            # if streamflow is a PathLike, read it as a DataArray
            ds = xr.open_dataset(streamflow, engine='netcdf4')
            self.streamflow = ds['q_obs']
        elif isinstance(streamflow, xr.DataArray):
            # if streamflow is a DataArray, assign it directly
            self.streamflow = streamflow
        else:
            self.streamflow = None

        # settings for the workflow
        if not isinstance(settings, dict):
            raise TypeError("settings must be a dictionary.")
        self.settings = settings
        # check if mandatory values are provided
        mandatory_settings = ['start_date', 'end_date']
        for key in mandatory_settings:
            if key not in self.settings:
                raise ValueError(f"Missing mandatory setting: {key}")
            
        # assign elevation bands
        self.elev_bands = elev_bands

        # assign an output object
        self.output_mat = None  # Placeholder for output matrix

    @classmethod
    def from_dict(
        cls: 'FUSEWorkflow',
        init_dict: Dict = {},
    ) -> 'FUSEWorkflow':
        """
        Constructor to use a dictionary to instantiate
        """
        if len(init_dict) == 0:
            raise KeyError("`init_dict` cannot be empty")
        assert isinstance(init_dict, dict), "`init_dict` must be a `dict`"

        return cls(**init_dict)

    @classmethod
    def from_json(
        cls: 'FUSEWorkflow',
        json_str: str,
    ) -> 'FUSEWorkflow':
        """
        Constructor to use a loaded JSON string
        """
        # building customized FUSEWorkflow's JSON string decoder object
        decoder = json.JSONDecoder(object_hook=FUSEWorkflow._json_decoder)
        json_dict = decoder.decode(json_str)
        # return class instance
        return cls.from_dict(json_dict)

    @classmethod
    def from_json_file(
        cls: 'FUSEWorkflow',
        json_file: 'str',
    ) -> 'FUSEWorkflow':
        """
        Constructor to use a JSON file path
        """
        with open(json_file) as f:
            json_dict = json.load(f, object_hook=FUSEWorkflow._json_decoder)

        return cls.from_dict(json_dict)

    @staticmethod
    def _env_var_decoder(s):
        """
        OS environmental variable decoder
        """
        # RE patterns
        env_pat = r'\$(.*?)/'
        bef_pat = r'(.*?)\$.*?/?'
        aft_pat = r'\$.*?(/.*)'
        # strings after re matches
        e = re.search(env_pat, s).group(1)
        b = re.search(bef_pat, s).group(1)
        a = re.search(aft_pat, s).group(1)
        # extract environmental variable
        v = os.getenv(e)
        # return full: before+env_var+after
        if v:
            return b+v+a
        return s

    @staticmethod
    def _is_valid_integer(obj):
        """
        Check if a string can be converted to an integer
        """
        try:
            int(obj)
            return True
        except (ValueError, TypeError):
            return False

    @staticmethod
    def _json_decoder(obj):
        """
        Decoding typical JSON strings returned into valid Python objects
        """
        if obj in ["true", "True", "TRUE"]:
            return True
        elif obj in ["false", "False", "FALSE"]:
            return False
        elif isinstance(obj, str):
            if '$' in obj:
                return FUSEWorkflow._env_var_decoder(obj)
            if FUSEWorkflow._is_valid_integer(obj):
                return int(obj)
        elif isinstance(obj, dict):
            return {FUSEWorkflow._json_decoder(k): FUSEWorkflow._json_decoder(v) for k, v in obj.items()}
        return obj

    def _get_cat_areas(self) -> np.ndarray:
        """Calculate polygon areas in square meters for each HRU."""
        areas = _calculate_polygon_areas(
            gdf=self.cat,
            target_area_unit='m ** 2',  # default unit is square meters
        )
        return np.asarray(areas['area'].pint.magnitude.values, dtype=float)

    def _get_cat_wgs84(self) -> gpd.GeoDataFrame:
        """Return a copy of the catchment GeoDataFrame in EPSG:4326."""
        cat = self.cat.copy()
        if cat.crs is None:
            warnings.warn(
                "Catchment (cat) does not have a CRS. A default of "
                "EPSG:4326 will be used for latitude/longitude calculation.",
                UserWarning,
            )
            cat = cat.set_crs(epsg=4326)
        elif cat.crs.to_epsg() != 4326:
            cat = cat.to_crs(epsg=4326)
        return cat

    @property
    def area(self) -> float:
        """
        Calculate the total catchment area in square meters (sum across HRUs).
        If the catchment does not have a CRS, EPSG:4326 will be assumed.
        """
        return float(np.sum(self._get_cat_areas()))

    # class methods
    def run(self):
        """Run the workflow."""
        self.init_forcing_files() # defines self.df
        self.init_pet() # defines self.pet
        self.init_streamflow() # defines self.forcing['q_obs']
        self.init_elev_bands() # defines self.elev_bands

        # print a message about the timezones
        print(f"Using forcing time zone: {self.forcing_time_zone}")
        print(f"Using model time zone: {self.model_time_zone}")

        return f"Workflow executed successfully with {len(self.forcing_files)} forcing files."

    def save(self, save_path: PathLike): # type: ignore
        """Save the workflow output as a FUSE2 model instance."""
        if not hasattr(self, 'forcing') or self.forcing is None:
            raise ValueError("No output matrix to save. Run the workflow first.")
        if not hasattr(self, 'elev_bands') or self.elev_bands is None:
            raise ValueError("No elevation bands to save. Run the workflow first.")

        save_path = os.path.abspath(os.fspath(save_path))

        # check if the save_path exists, if not, create it
        os.makedirs(save_path, exist_ok=True)
        os.makedirs(os.path.join(save_path, 'settings'), exist_ok=True)
        os.makedirs(os.path.join(save_path, 'input'), exist_ok=True)
        os.makedirs(os.path.join(save_path, 'output'), exist_ok=True)

        # write one FUSE2 TOML control file per model
        for model in self.model_number:
            content = self.init_model_file(base_path=save_path, model_n=model)
            with open(os.path.join(save_path, f'{self.name}_{model}.toml'), 'w') as f:
                f.write(content)

        # save FUSE2-formatted forcing/hydromet data to a NetCDF file
        forcing_out = self._build_output_dataset()
        forcing_out.to_netcdf(
            os.path.join(save_path, 'input', f'{self.name}_input.nc'),
            engine='netcdf4',
        )
        # save the elevation bands to a NetCDF file
        self.elev_bands.to_netcdf(
            os.path.join(save_path, 'input', f'{self.name}_elev_bands.nc'),
            engine='netcdf4',
        )

        # copy the default settings files and folders to the settings directory
        for f in glob.glob(os.path.join(setting_path, '*')):
            # if a file, copy it to the settings directory
            if os.path.isfile(f):
                shutil.copy2(f, os.path.join(save_path, 'settings'))
            # if a directory, copy it to the settings directory
            elif os.path.isdir(f):
                shutil.copytree(
                    f,
                    os.path.join(save_path, 'settings', os.path.basename(f)),
                    dirs_exist_ok=True,
                )

        return f"Outputs saved to {save_path}"

    def _build_output_dataset(self) -> xr.Dataset:
        """Build a FUSE2-compatible hydromet input dataset (HRU/point-list layout)."""
        time_index = pd.DatetimeIndex(self.forcing.indexes['time'])
        if time_index.tz is not None:
            time_index = time_index.tz_localize(None)

        ref_time = pd.Timestamp('1950-01-01 00:00:00')
        days = np.asarray(
            (time_index - ref_time).total_seconds() / 86400.0,
            dtype=float,
        )
        time_units = 'days since 1950-01-01 00:00:00'

        time_attrs = {
            'axis': 'T',
            'bounds': 'time_bnds',
            'standard_name': 'time',
            'units': time_units,
            'calendar': 'proleptic_gregorian',
            'long_name': 'midpoint of time interval',
        }
        time_bounds = np.column_stack([days - 0.5, days + 0.5]).astype(float)

        hru_values = self.forcing['hru'].values
        lat_values = np.asarray(self.forcing['latitude'].values, dtype=float)
        lon_values = np.asarray(self.forcing['longitude'].values, dtype=float)
        area_values = np.asarray(
            self.forcing['cell_area_in_basin'].values, dtype=float
        )
        if not np.all(np.isfinite(area_values)) or np.any(area_values <= 0):
            raise ValueError(
                "cell_area_in_basin values must be finite and strictly positive."
            )

        data_vars = {}

        for var in ('pr', 'temp', 'pet'):
            src = self.forcing[var].transpose('time', 'hru')
            data_vars[var] = (
                ('time', 'hru'),
                src.values.astype(float),
                dict(src.attrs),
            )

        q_obs = self.forcing['q_obs'].transpose('time', 'nobs')
        data_vars['q_obs'] = (
            ('time', 'nobs'),
            q_obs.values.astype(float),
            dict(q_obs.attrs),
        )

        data_vars['time_bnds'] = (
            ('time', 'nbnds'),
            time_bounds,
        )

        data_vars['latitude'] = (
            ('hru',),
            lat_values,
            {
                'long_name': 'latitude',
                'standard_name': 'latitude',
                'units': 'degrees_north',
            },
        )
        data_vars['longitude'] = (
            ('hru',),
            lon_values,
            {
                'long_name': 'longitude',
                'standard_name': 'longitude',
                'units': 'degrees_east',
            },
        )
        data_vars['cell_area_in_basin'] = (
            ('hru',),
            area_values,
            {
                'long_name': 'area of spatial element within basin',
                'units': 'm2',
            },
        )

        ds_out = xr.Dataset(
            data_vars=data_vars,
            coords={
                'time': ('time', days, time_attrs),
                'hru': ('hru', hru_values, {'long_name': 'HRU identifier'}),
                'nobs': ('nobs', [1]),
            },
        )
        ds_out['time_bnds'].attrs = {
            'units': time_units,
            'calendar': 'proleptic_gregorian',
        }
        return ds_out

    def __str__(self):
        return f"FUSEWorkflow(forcing_files={self.forcing_files})"
    
    def init_forcing_files(self):
        """Initialize forcing files in FUSE2 HRU/point-list layout (time, hru)."""
        # check the timezones
        if self.forcing_time_zone is None:
            warnings.warn(
                "Forcing time zone is not set. Defaulting to 'UTC'.",
                UserWarning
            )
            self.forcing_time_zone = "UTC"

        # check the model time-zone
        if self.model_time_zone is None:
            warnings.warn(
                "No `model_time_zone` provided in the settings. "
                "Autodetecting the time zone using `timezonefinder` "
                "based on the centroid coordinates of the catchment.",
                UserWarning,
            )
            cat_wgs84 = self._get_cat_wgs84()
            lat = cat_wgs84.geometry.centroid.y.mean()
            lng = cat_wgs84.geometry.centroid.x.mean()

            self.model_time_zone = timezonefinder.TimezoneFinder().timezone_at(
                lat=lat,
                lng=lng
            )

            if self.model_time_zone:
                warnings.warn(
                    f"Autodetected model time zone: {self.model_time_zone}",
                    UserWarning,
                )
            else:
                self.model_time_zone = 'UTC'
                warnings.warn(
                    "No `model_time_zone` provided in the settings and"
                    " autodetection using `timezonefinder` failed."
                    " Assuming UTC time zone.",
                    UserWarning,
                )

        _ureg = pint.UnitRegistry(force_ndarray_like=True)

        forcing_files = self.forcing_files or []
        if isinstance(forcing_files, (str, PathLike)):
            forcing_files = [forcing_files]
        forcing_files = sorted(os.fspath(p) for p in forcing_files)
        if not forcing_files:
            raise ValueError("No forcing files found. Provide `forcing_files`.")
        self.forcing_files = forcing_files

        # read the forcing files using xarray and create a self.forcing
        datasets = [xr.open_dataset(p) for p in forcing_files]
        ds = xr.concat(datasets, 'time')

        # normalize the time coordinate to model-local time
        if not isinstance(ds.indexes['time'], pd.DatetimeIndex):
            raise ValueError(
                "Forcing files must use a standard datetime64 time coordinate "
                "(cftime calendars are not supported)."
            )
        if ds.sizes.get('time', 0) == 0:
            raise ValueError("Forcing data has an empty time dimension.")
        if not np.issubdtype(ds['time'].dtype, np.datetime64):
            raise ValueError(
                "Forcing time coordinate must be a standard datetime64 coordinate "
                f"(found dtype {ds['time'].dtype})."
            )
        ds = ds.sortby('time')

        time_index = pd.DatetimeIndex(ds.indexes['time'])
        if time_index.tz is None:
            time_index = time_index.tz_localize(self.forcing_time_zone)
        time_index = time_index.tz_convert(self.model_time_zone)

        # validate ordering, duplicates, gaps, and local-day simulation coverage
        _validate_forcing_time_index(
            time_index,
            start_date=self.settings['start_date'],
            end_date=self.settings['end_date'],
        )

        # use naive model-local wall-clock time for daily resampling and output
        ds = ds.assign_coords({'time': time_index.tz_localize(None)})

        # rename the forcing variables to the canonical target names (pr, temp)
        rename_vars_dict = {}
        for canonical, source_var in self.forcing_vars.items():
            if source_var not in ds.variables:
                raise ValueError(
                    f"Forcing variable '{source_var}' not found in forcing files."
                )
            target = default_forcing_vars[canonical]
            if source_var != target:
                rename_vars_dict[source_var] = target
        ds = ds.rename(rename_vars_dict)
        ds = ds[list(default_forcing_vars.values())]

        # assign pint units to the forcing variables
        renamed_forcing_units = {}
        for canonical, target in default_forcing_vars.items():
            renamed_forcing_units[target] = self.forcing_units[canonical]
        ds = ds.pint.quantify(units=renamed_forcing_units, unit_registry=_ureg)

        # convert the forcing units to the default forcing units
        renamed_to_forcing_units = {
            default_forcing_vars[canonical]: units
            for canonical, units in default_forcing_units.items()
        }
        ds = ds.pint.to(units=renamed_to_forcing_units)
        ds = ds.pint.dequantify()

        # identify spatial ID dimension and get IDs present in forcing
        spatial_dims = [d for d in ds.dims if d != 'time']
        if len(spatial_dims) != 1:
            raise ValueError(
                "Forcing files must have exactly one non-time spatial dimension; "
                f"found dimensions: {list(ds.dims)}"
            )
        id_dim = spatial_dims[0]
        ds[id_dim] = ds[id_dim].astype(int)
        ds_ids = np.asarray(ds[id_dim].values, dtype=int)

        # get HRU coordinates and areas from catchment polygons aligned with forcing IDs
        cat_wgs84 = self._get_cat_wgs84()
        if id_dim in cat_wgs84.columns:
            cat_ids = cat_wgs84[id_dim].astype(int).values
        elif cat_wgs84.index.name == id_dim:
            cat_ids = cat_wgs84.index.astype(int).values
        else:
            raise ValueError(
                f"Catchment data must contain an ID field matching forcing dimension '{id_dim}'."
            )

        centroids = cat_wgs84.geometry.centroid
        id_to_coords = {
            int(cid): (float(cy), float(cx))
            for cid, cy, cx in zip(cat_ids, centroids.y, centroids.x)
        }
        missing_ids = [int(v) for v in ds_ids if int(v) not in id_to_coords]
        if missing_ids:
            raise ValueError(
                f"Catchment data is missing forcing HRU IDs: {missing_ids}"
            )
        lats = np.array([id_to_coords[int(v)][0] for v in ds_ids], dtype=float)
        lons = np.array([id_to_coords[int(v)][1] for v in ds_ids], dtype=float)

        cat_areas = self._get_cat_areas()
        id_to_area = {
            int(cid): float(area)
            for cid, area in zip(cat_ids, cat_areas)
        }
        areas = np.array([id_to_area[int(v)] for v in ds_ids], dtype=float)

        # rename spatial dimension to hru and attach coordinates aligned to forcing order
        ds = ds.rename({id_dim: 'hru'})
        ds = ds.assign_coords(
            hru=('hru', ds_ids),
            latitude=('hru', lats),
            longitude=('hru', lons),
        )
        ds['latitude'].attrs = {
            'long_name': 'latitude',
            'standard_name': 'latitude',
            'units': 'degrees_north',
        }
        ds['longitude'].attrs = {
            'long_name': 'longitude',
            'standard_name': 'longitude',
            'units': 'degrees_east',
        }

        # resample the time dimension to daily frequency and re-validate time axis
        ds = ds.resample(time='1D').mean()
        ds = _validate_forcing_time(ds)

        for var in default_forcing_vars.values():
            ds[var] = ds[var].transpose('time', 'hru')

        ds['pr'].attrs = {
            'long_name': 'precipitation rate',
            'units': 'millimeter / day',
        }
        ds['temp'].attrs = {
            'long_name': 'mean air temperature',
            'units': 'degree_Celsius',
        }

        ds['cell_area_in_basin'] = xr.DataArray(
            areas,
            dims=('hru',),
            coords={'hru': ds['hru'].values},
            attrs={
                'long_name': 'area of spatial element within basin',
                'units': 'm2',
            },
        )

        self.forcing = ds

        return

    def init_pet(self):
        """Initialize potential evapotranspiration (PET) calculation."""
        if self.pet_method != "hamon":
            raise ValueError(f"Invalid PET method: {self.pet_method}. Only 'hamon' is supported.")

        temp = self.forcing['temp'].transpose('time', 'hru')
        lats = np.asarray(self.forcing['latitude'].values, dtype=float)
        n_time = temp.sizes['time']
        n_hru = temp.sizes['hru']
        pet_values = np.empty((n_time, n_hru), dtype=float)

        for ihru, hru in enumerate(temp['hru'].values):
            tmean = temp.sel(hru=hru).to_pandas()
            pet = pyet.hamon(
                tmean=tmean,
                lat=pyet.utils.deg_to_rad(float(lats[ihru])),
            )
            pet_arr = np.asarray(pet, dtype=float).reshape(-1)
            if pet_arr.size != n_time:
                raise ValueError(
                    f"Unexpected PET length {pet_arr.size}; expected {n_time}."
                )
            pet_values[:, ihru] = pet_arr

        self.forcing['pet'] = xr.DataArray(
            pet_values,
            dims=('time', 'hru'),
            coords={'time': temp['time'], 'hru': temp['hru']},
        )
        self.forcing['pet'].attrs = {
            'long_name': 'Potential Evapotranspiration',
            'units': 'millimeter / day',
            'source': 'Potential evapotranspiration estimated using Hamon, 1963, Trans. Am. Soc. Civ. Eng.',
        }

        return

    def init_streamflow(self):
        """Initialize streamflow observations in FUSE2 (time, nobs) layout.

        Streamflow is assumed to be in the model time zone; no timezone
        conversion is performed. Timezone-aware input has its timezone stripped
        to local wall-clock time before matching against the model-local
        forcing time axis.
        """
        time_index = pd.DatetimeIndex(self.forcing.indexes['time'])

        if self.streamflow is None:
            q_values = np.ones(len(time_index), dtype=float)
        else:
            obs = self.streamflow
            if set(obs.dims) != {'time'}:
                obs = obs.squeeze(drop=True)
                if set(obs.dims) != {'time'}:
                    raise ValueError(
                        "streamflow must be a 1-D time series along the 'time' dimension."
                    )
            if obs.indexes['time'].tz is not None:
                obs = obs.assign_coords(
                    time=obs.indexes['time'].tz_localize(None)
                )
            q_values = obs.reindex(time=time_index, fill_value=0).values.astype(float)
            q_values = np.nan_to_num(q_values, nan=0.0)

        # streamflow is typically provided in m ** 3 / s; convert to mm/day
        q_values = q_values * 86400.0 * 1000.0 / self.area

        self.forcing['q_obs'] = xr.DataArray(
            q_values[:, np.newaxis],
            dims=('time', 'nobs'),
            coords={'time': time_index, 'nobs': [1]},
            attrs={
                'long_name': 'Mean observed daily discharge',
                'units': 'millimeter / day',
                'source': 'Streamflow data provided by the user or generated as a placeholder.',
            },
        )

        return

    def init_elev_bands(self):
        """Initialize elevation bands in FUSE2 HRU/point-list layout."""
        if self.elev_bands is not None:
            if isinstance(self.elev_bands, (str, PathLike)):
                elev_bands_file = pd.read_csv(
                    os.fspath(self.elev_bands), index_col=0, header=0
                )
                elev_bands_value = elev_bands_file.iloc[0, 0]
                if hasattr(elev_bands_value, '__len__') and not isinstance(elev_bands_value, str):
                    elev_bands_value = np.asarray(elev_bands_value).reshape(-1)[0]
                elev_bands_value = float(elev_bands_value)
            elif isinstance(self.elev_bands, (int, float, np.integer, np.floating)):
                elev_bands_value = float(self.elev_bands)
            else:
                raise TypeError(
                    "elev_bands must be a PathLike, a string, or a numeric elevation."
                )
        else:
            elev_bands_value = 1000.0

        n_hru = self.forcing.sizes['hru']
        hru_values = self.forcing['hru'].values

        # single elevation band covering the whole catchment per HRU
        data = np.full((1, n_hru), elev_bands_value, dtype=np.float64)
        prec_frac = np.ones((1, n_hru), dtype=np.float64)
        area_frac = np.ones((1, n_hru), dtype=np.float64)

        ds = xr.Dataset(
            {
                'mean_elev': (['elevation_band', 'hru'], data),
                'area_frac': (['elevation_band', 'hru'], area_frac),
                'prec_frac': (['elevation_band', 'hru'], prec_frac),
            },
            coords={
                'elevation_band': np.arange(1, 2),
                'hru': hru_values,
                'latitude': (
                    ['hru'],
                    np.asarray(self.forcing['latitude'].values, dtype=float),
                ),
                'longitude': (
                    ['hru'],
                    np.asarray(self.forcing['longitude'].values, dtype=float),
                ),
            },
        )

        ds['mean_elev'].attrs = {
            'long_name': 'Mid-point elevation of each elevation band',
            'units': 'm asl',
        }
        ds['area_frac'].attrs = {
            'long_name': 'Fraction of the catchment covered by each elevation band',
            'units': 'dimensionless',
        }
        ds['prec_frac'].attrs = {
            'long_name': 'Fraction of catchment precipitation that falls on each elevation band - same as area_frac',
            'units': 'dimensionless',
        }
        ds['elevation_band'].attrs = {
            'long_name': 'elevation_band',
            'units': 'dimensionless',
        }
        ds['latitude'].attrs = {
            'long_name': 'latitude',
            'units': 'degreesN',
        }
        ds['longitude'].attrs = {
            'long_name': 'longitude',
            'units': 'degreesE',
        }

        self.elev_bands = ds

        return

    def init_model_file(
        self,
        base_path: str | PathLike, # type: ignore
        model_n: int,
    ) -> str:
        """Render the FUSE2 TOML control file for the given model number."""
        save_path = os.path.abspath(os.fspath(base_path))
        paths_dict = {
            'settings': os.path.join(save_path, 'settings') + os.sep,
            'input': os.path.join(save_path, 'input') + os.sep,
            'output': os.path.join(save_path, 'output') + os.sep,
        }

        # start_date and end_date are mandatory settings
        start_date = self.settings['start_date']
        end_date = self.settings['end_date']

        # default evaluation period to simulation period when not provided
        start_eval = self.settings.get('start_evaluation', start_date)
        end_eval = self.settings.get('end_evaluation', end_date)

        date_dict = {
            'start_date': self._format_dates(start_date),
            'end_date': self._format_dates(end_date),
            'start_evaluation': self._format_dates(start_eval),
            'end_evaluation': self._format_dates(end_eval),
        }

        output_variables = self.settings.get(
            'output_variables', list(default_output_variables)
        )
        if not isinstance(output_variables, (list, tuple)) or not all(
            isinstance(v, str) for v in output_variables
        ):
            raise ValueError(
                "settings['output_variables'] must be a list of variable name strings."
            )

        calibration = self.settings.get('calibration', {})
        if calibration is None:
            calibration = {}
        if not isinstance(calibration, dict):
            raise TypeError("settings['calibration'] must be a dictionary.")
        metric = calibration.get(
            'metric', self.settings.get('metric', 'KGE')
        )
        transfo = calibration.get(
            'transfo',
            self.settings.get('transfo', self.settings.get('transform', '1')),
        )

        sce = self.settings.get('sce', {})
        if sce is None:
            sce = {}
        if not isinstance(sce, dict):
            raise TypeError("settings['sce'] must be a dictionary.")
        sce_params = {
            'maxn': sce.get('maxn', self.settings.get('sce_maxn', 20)),
            'kstop': sce.get('kstop', self.settings.get('sce_kstop', 3)),
            'pcento': sce.get('pcento', self.settings.get('sce_pcento', 0.001)),
        }

        return render_control_file(
            name=self.name,
            paths=paths_dict,
            dates=date_dict,
            model=model_n,
            output_variables=list(output_variables),
            metric=metric,
            transfo=transfo,
            sce=sce_params,
        )

    def _format_dates(
        self,
        date: str,
    ) -> str:
        """Format a date string for the FUSE2 control file."""
        if isinstance(date, str):
            date_obj = parser.parse(date)
        elif hasattr(date, 'strftime'):
            date_obj = date
        else:
            date_obj = parser.parse(str(date))
        return date_obj.strftime("%Y-%m-%d %H:%M:%S")
