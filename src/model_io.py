from dataclasses import dataclass
from pathlib import Path

import numpy as np
import xarray as xr


SECONDS_PER_YEAR = 365.25 * 24.0 * 60.0 * 60.0


@dataclass(frozen=True)
class GridGeometry:
    x: np.ndarray
    y: np.ndarray
    nx: int
    ny: int
    dx: float
    dy: float
    Lx: float
    Ly: float


def _regular_coordinate(values, name):
    values = np.asarray(values, dtype=float)
    if values.ndim != 1 or values.size < 2:
        raise ValueError(f"{name} must be a one-dimensional coordinate with at least two values")
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{name} contains non-finite values")

    differences = np.diff(values)
    if np.any(differences <= 0.0):
        raise ValueError(f"{name} must be strictly increasing")

    spacing = float(np.median(differences))
    if not np.allclose(differences, spacing, rtol=1.0e-8, atol=max(1.0e-8, spacing * 1.0e-10)):
        raise ValueError(f"{name} must be regularly spaced")
    return values, spacing


def _require_metre_units(data_array, name):
    units = str(data_array.attrs.get("units", "")).strip().lower()
    if units not in {"m", "meter", "meters", "metre", "metres"}:
        raise ValueError(f"{name} units must be metres, got {units or 'missing units'}")


def grid_geometry_from_dataarray(data_array):
    if data_array.dims != ("y", "x"):
        raise ValueError(
            f"input grid must have dimensions ('y', 'x'), got {data_array.dims}"
        )
    if "x" not in data_array.coords or "y" not in data_array.coords:
        raise ValueError("input grid must define x and y coordinates")

    x, dx = _regular_coordinate(data_array.coords["x"].values, "x")
    y, dy = _regular_coordinate(data_array.coords["y"].values, "y")
    ny, nx = data_array.shape
    if nx != x.size or ny != y.size:
        raise ValueError("input grid shape does not match its x and y coordinates")

    return GridGeometry(
        x=x,
        y=y,
        nx=nx,
        ny=ny,
        dx=dx,
        dy=dy,
        Lx=float(x[-1] - x[0]),
        Ly=float(y[-1] - y[0]),
    )


def spatial_coordinates(data_array):
    coords = {
        "x": data_array.coords["x"],
        "y": data_array.coords["y"],
    }
    for name in ("source_x", "source_y", "lon", "lat"):
        if name in data_array.coords:
            coords[name] = data_array.coords[name]
    return coords


def load_optional_netcdf_d15(model_dir, grid_config, target_grid, ice_thickness):
    """Return a spatial D15 field when present in the geometry source."""
    if grid_config.get("input_mode", "generated") != "netcdf":
        return None
    source_path = Path(model_dir) / grid_config["source_file"]
    variable_name = grid_config.get("d15_variable", "d15")
    with xr.open_dataset(source_path) as source:
        if variable_name not in source:
            if "d15_variable" in grid_config:
                raise ValueError(f"grid source is missing requested D15 variable: {variable_name}")
            return None
        d15 = source[variable_name].load()

    rename = {}
    for axis in ("x", "y"):
        source_axis = grid_config.get(f"{axis}_coordinate", axis)
        if source_axis != axis:
            rename[source_axis] = axis
    if rename:
        d15 = d15.rename(rename)
    if d15.dims != ("y", "x"):
        raise ValueError(f"{variable_name} must have dimensions ('y', 'x')")
    for axis in ("x", "y"):
        if axis not in d15.coords:
            raise ValueError(f"{variable_name} is missing {axis} coordinates")
        if d15.coords[axis].size > 1 and d15.coords[axis].values[1] < d15.coords[axis].values[0]:
            d15 = d15.sortby(axis)
        source_axis = target_grid.coords.get(f"source_{axis}", target_grid.coords[axis])
        if d15.sizes[axis] != source_axis.size or not np.array_equal(
            d15.coords[axis].values, source_axis.values
        ):
            raise ValueError(f"{variable_name} {axis} coordinates do not match the imported geometry")
    if d15.shape != target_grid.shape:
        raise ValueError(f"{variable_name} shape does not match the imported geometry")
    _require_metre_units(d15, variable_name)
    values = np.asarray(d15.values, dtype=float)
    active = ice_thickness.values > 0.0
    if np.any(~np.isfinite(values[active])) or np.any(values[active] <= 0.0):
        raise ValueError(f"{variable_name} must be finite and greater than zero on ice-covered cells")
    values = np.where(active, values, 0.0)
    return xr.DataArray(
        values,
        dims=("y", "x"),
        coords=spatial_coordinates(target_grid),
        name="D15",
        attrs={
            **d15.attrs,
            "units": "m",
            "source": f"NetCDF variable {variable_name} in {source_path.name}",
            "d15_source_file": source_path.name,
            "d15_source_variable": variable_name,
        },
    )


def melt_rate_to_metres_per_second(data_array, variable_name):
    units = str(data_array.attrs.get("units", "")).strip().lower()
    normalized = units.replace(" ", "").replace("**", "^").replace("−", "-")
    factors = {
        "m/s": 1.0,
        "ms-1": 1.0,
        "ms^-1": 1.0,
        "m/yr": 1.0 / SECONDS_PER_YEAR,
        "myr-1": 1.0 / SECONDS_PER_YEAR,
        "myr^-1": 1.0 / SECONDS_PER_YEAR,
        "m/year": 1.0 / SECONDS_PER_YEAR,
        "myear-1": 1.0 / SECONDS_PER_YEAR,
        "ma-1": 1.0 / SECONDS_PER_YEAR,
        "mm/yr": 1.0e-3 / SECONDS_PER_YEAR,
        "mmyr-1": 1.0e-3 / SECONDS_PER_YEAR,
        "mmyr^-1": 1.0e-3 / SECONDS_PER_YEAR,
    }
    if normalized not in factors:
        raise ValueError(
            f"{variable_name} units must be convertible to m/s, got "
            f"{units or 'missing units'}"
        )
    converted = data_array.astype(float) * factors[normalized]
    converted.attrs = {
        **data_array.attrs,
        "source_units": units,
        "units": "m s-1",
    }
    return converted


def load_netcdf_melt_rate(model_dir, grid_config, melt_config, variable_name, target_grid):
    source_file = melt_config.get("source_file", grid_config.get("source_file"))
    if source_file is None:
        raise ValueError("NetCDF melt input requires meltwater.source_file or grid.source_file")
    source_path = Path(model_dir) / source_file
    if not source_path.is_file():
        raise FileNotFoundError(f"meltwater source file does not exist: {source_path}")

    x_name = grid_config.get("x_coordinate", "x")
    y_name = grid_config.get("y_coordinate", "y")
    with xr.open_dataset(source_path) as source:
        missing = [name for name in (variable_name, x_name, y_name) if name not in source]
        if missing:
            raise ValueError(
                f"meltwater source is missing required variables: {', '.join(missing)}"
            )
        rate = source[variable_name].load()

    rename = {}
    if x_name != "x":
        rename[x_name] = "x"
    if y_name != "y":
        rename[y_name] = "y"
    if rename:
        rate = rate.rename(rename)
    if rate.dims != ("y", "x"):
        raise ValueError(f"{variable_name} must have dimensions ('y', 'x')")
    if rate.coords["x"].size > 1 and rate.coords["x"].values[1] < rate.coords["x"].values[0]:
        rate = rate.sortby("x")
    if rate.coords["y"].size > 1 and rate.coords["y"].values[1] < rate.coords["y"].values[0]:
        rate = rate.sortby("y")

    source_x = target_grid.coords.get("source_x", target_grid.coords["x"])
    source_y = target_grid.coords.get("source_y", target_grid.coords["y"])
    if rate.shape != target_grid.shape:
        raise ValueError(f"{variable_name} shape does not match the imported geometry")
    if not np.allclose(rate.coords["x"].values, source_x.values):
        raise ValueError(f"{variable_name} x coordinates do not match the imported geometry")
    if not np.allclose(rate.coords["y"].values, source_y.values):
        raise ValueError(f"{variable_name} y coordinates do not match the imported geometry")

    rate = melt_rate_to_metres_per_second(rate, variable_name)
    values = rate.values
    active = target_grid.values > 0.0
    if not np.all(np.isfinite(values[active])):
        raise ValueError(f"{variable_name} contains non-finite values on ice-covered cells")
    if np.any(values[active] < 0.0):
        raise ValueError(
            f"{variable_name} contains negative values; freezing is not yet supported"
        )
    values = np.where(active, values, 0.0)
    return xr.DataArray(
        values,
        dims=("y", "x"),
        coords=spatial_coordinates(target_grid),
        name=variable_name,
        attrs={
            **rate.attrs,
            "meltwater_source_file": source_path.name,
            "meltwater_source_variable": variable_name,
        },
    )


def _source_metadata(dataset, source_path, x_origin, y_origin):
    attrs = {
        "geometry_input_mode": "netcdf",
        "geometry_source_file": Path(source_path).name,
        "source_x_origin": float(x_origin),
        "source_y_origin": float(y_origin),
    }
    for name in (
        "title",
        "generated_by",
        "creation_date",
        "projection",
        "crs_proj4",
        "topography_source",
        "topography_citation",
        "ice_thickness_source",
        "ice_thickness_age_ka",
        "citation_note",
    ):
        if name in dataset.attrs:
            attrs[f"source_{name}"] = dataset.attrs[name]
    return attrs


def load_netcdf_geometry(model_dir, grid_config):
    source_path = Path(model_dir) / grid_config["source_file"]
    if not source_path.is_file():
        raise FileNotFoundError(f"grid source file does not exist: {source_path}")

    topography_name = grid_config.get("topography_variable", "topography")
    ice_name = grid_config.get("ice_thickness_variable", "ice_thickness")
    x_name = grid_config.get("x_coordinate", "x")
    y_name = grid_config.get("y_coordinate", "y")

    with xr.open_dataset(source_path) as source:
        missing = [name for name in (topography_name, ice_name, x_name, y_name) if name not in source]
        if missing:
            raise ValueError(f"grid source is missing required variables: {', '.join(missing)}")

        dataset = source[[topography_name, ice_name]].load()
        for name in ("lon", "lat"):
            if name in source:
                dataset[name] = source[name].load()
        dataset.attrs = source.attrs.copy()

    rename = {}
    if x_name != "x":
        rename[x_name] = "x"
    if y_name != "y":
        rename[y_name] = "y"
    if rename:
        dataset = dataset.rename(rename)

    topography = dataset[topography_name]
    ice_thickness = dataset[ice_name]
    if topography.dims != ("y", "x") or ice_thickness.dims != ("y", "x"):
        raise ValueError("topography and ice thickness must both have dimensions ('y', 'x')")
    if topography.shape != ice_thickness.shape:
        raise ValueError("topography and ice thickness shapes do not match")

    x_values = np.asarray(dataset.coords["x"].values, dtype=float)
    y_values = np.asarray(dataset.coords["y"].values, dtype=float)
    if x_values.size > 1 and x_values[1] < x_values[0]:
        dataset = dataset.sortby("x")
        x_values = np.asarray(dataset.coords["x"].values, dtype=float)
    if y_values.size > 1 and y_values[1] < y_values[0]:
        dataset = dataset.sortby("y")
        y_values = np.asarray(dataset.coords["y"].values, dtype=float)

    _regular_coordinate(x_values, "x")
    _regular_coordinate(y_values, "y")
    _require_metre_units(dataset.coords["x"], "x")
    _require_metre_units(dataset.coords["y"], "y")
    _require_metre_units(dataset[topography_name], "topography")
    _require_metre_units(dataset[ice_name], "ice thickness")

    if not np.all(np.isfinite(dataset[topography_name].values)):
        raise ValueError("topography contains non-finite values")
    if not np.all(np.isfinite(dataset[ice_name].values)):
        raise ValueError("ice thickness contains non-finite values")
    if np.any(dataset[ice_name].values < 0.0):
        raise ValueError("ice thickness must be nonnegative")

    normalize = grid_config.get("normalize_coordinates", True)
    x_origin = float(x_values[0])
    y_origin = float(y_values[0])
    local_x = x_values - x_origin if normalize else x_values
    local_y = y_values - y_origin if normalize else y_values

    coords = {
        "x": ("x", local_x, dataset.coords["x"].attrs),
        "y": ("y", local_y, dataset.coords["y"].attrs),
        "source_x": ("x", x_values, dataset.coords["x"].attrs),
        "source_y": ("y", y_values, dataset.coords["y"].attrs),
    }
    for name in ("lon", "lat"):
        if name in dataset:
            if dataset[name].dims != ("y", "x"):
                raise ValueError(f"{name} must have dimensions ('y', 'x')")
            coords[name] = (("y", "x"), dataset[name].values, dataset[name].attrs)

    common_attrs = _source_metadata(dataset, source_path, x_origin, y_origin)
    topography = xr.DataArray(
        dataset[topography_name].values,
        dims=("y", "x"),
        coords=coords,
        name="topography",
        attrs={**dataset[topography_name].attrs, **common_attrs},
    )
    ice_thickness = xr.DataArray(
        dataset[ice_name].values,
        dims=("y", "x"),
        coords=coords,
        name="ice_thickness",
        attrs={**dataset[ice_name].attrs, **common_attrs},
    )
    grid_geometry_from_dataarray(topography)
    return topography, ice_thickness
