from dataclasses import dataclass
from pathlib import Path

import numpy as np
import xarray as xr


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
