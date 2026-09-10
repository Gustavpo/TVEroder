import os
import sys
from pathlib import Path

import numpy as np
import xarray as xr
import yaml

project_root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(project_root))

from src.model_io import (
    grid_geometry_from_dataarray,
    load_netcdf_melt_rate,
    spatial_coordinates,
)


topography_da = xr.open_dataarray("input/input_topography.nc").load()
ice_thickness_da = xr.open_dataarray("input/input_icethickness.nc").load()
topography = topography_da.values
ice_thickness = ice_thickness_da.values

config_path = os.environ.get("TVERODER_CONFIG_FILE", "config.yaml")
with open(config_path, "r") as stream:
    config = yaml.safe_load(stream)
grid = config["grid"]
params_melt = config["meltwater"]
paths = config["paths"]

geometry = grid_geometry_from_dataarray(topography_da)
dx = geometry.dx
dy = geometry.dy
nx = geometry.nx
ny = geometry.ny
active = ice_thickness > 0.0


def moulin_discharge_values(discharge, number_of_moulins):
    if np.isscalar(discharge):
        return [float(discharge)] * number_of_moulins
    values = [float(value) for value in discharge]
    if len(values) != number_of_moulins:
        raise ValueError("moulin_discharge must be scalar or match number_of_moulins")
    return values


def make_moulin_meltwater_grid():
    xvals = params_melt["moulin_position_x"]
    yvals = params_melt["moulin_position_y"]
    number_of_moulins = params_melt["number_of_moulins"]
    if len(xvals) != number_of_moulins or len(yvals) != number_of_moulins:
        raise ValueError(
            "number_of_moulins must match moulin_position_x and moulin_position_y lengths"
        )

    discharges = moulin_discharge_values(
        params_melt["moulin_discharge"], number_of_moulins
    )
    meltwater = np.zeros_like(topography)
    for x, y, discharge in zip(xvals, yvals, discharges):
        mx = int(x / dx)
        my = int(y / dy)
        if not (0 <= mx < nx and 0 <= my < ny):
            raise ValueError(f"Moulin coordinate out of bounds: x={x}, y={y}")
        if grid.get("mask_ice_free_cells", False) and not active[my, mx]:
            raise ValueError(f"Moulin coordinate is outside the ice mask: x={x}, y={y}")
        meltwater[my, mx] += discharge / (dx * dy)
    return xr.DataArray(
        meltwater,
        dims=("y", "x"),
        coords=spatial_coordinates(topography_da),
        name="smeltrate",
        attrs={"units": "m s-1", "source": "configured moulins"},
    )


def make_distributed_meltwater_grid():
    meltwater = np.zeros_like(topography)
    meltwater[active] = params_melt["surface_melt_rate"]
    return xr.DataArray(
        meltwater,
        dims=("y", "x"),
        coords=spatial_coordinates(topography_da),
        name="smeltrate",
        attrs={"units": "m s-1", "source": "configured distributed melt"},
    )


surface_input_type = params_melt["surface_input_type"]
if surface_input_type == "moulin":
    surface_melt = make_moulin_meltwater_grid()
elif surface_input_type == "distributed":
    surface_melt = make_distributed_meltwater_grid()
elif surface_input_type == "netcdf":
    surface_melt = load_netcdf_melt_rate(
        Path.cwd(),
        grid,
        params_melt,
        params_melt["surface_melt_variable"],
        ice_thickness_da,
    ).rename("smeltrate")
else:
    raise ValueError("surface_input_type must be 'moulin', 'distributed', or 'netcdf'")

basal_input_type = params_melt.get("basal_input_type", "uniform")
if basal_input_type == "uniform":
    basal_values = np.full_like(topography, float(params_melt["bmr"]), dtype=float)
    if grid.get("mask_ice_free_cells", False):
        basal_values[~active] = 0.0
    basal_melt = xr.DataArray(
        basal_values,
        dims=("y", "x"),
        coords=spatial_coordinates(topography_da),
        name="bmeltrate",
        attrs={"units": "m s-1", "source": "configured uniform basal melt"},
    )
elif basal_input_type == "netcdf":
    basal_melt = load_netcdf_melt_rate(
        Path.cwd(),
        grid,
        params_melt,
        params_melt["basal_melt_variable"],
        ice_thickness_da,
    ).rename("bmeltrate")
else:
    raise ValueError("basal_input_type must be 'uniform' or 'netcdf'")

surface_melt.to_netcdf(Path("input") / paths["Input_smeltrate"], mode="w")
basal_melt.to_netcdf(Path("input") / paths["input_bmeltrate"], mode="w")
