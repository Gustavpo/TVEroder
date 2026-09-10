import numpy as np
import yaml
import xarray as xr 
import sys
from pathlib import Path

project_root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(project_root))

from src.model_io import grid_geometry_from_dataarray, spatial_coordinates

topography_da = xr.open_dataarray("input/input_topography.nc").load()
icethickness_da = xr.open_dataarray("input/input_icethickness.nc").load()
topography = topography_da.values
icethickness = icethickness_da.values

with open(f"config.yaml", "r") as f:
    config = yaml.safe_load(f)
    grid = config["grid"]
    params_melt = config["meltwater"]
    
# --- GRID PARAMETERS ---
geometry = grid_geometry_from_dataarray(topography_da)
dx = geometry.dx
dy = geometry.dy
Lx = geometry.Lx
Ly = geometry.Ly
nx = geometry.nx
ny = geometry.ny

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
        raise ValueError("number_of_moulins must match moulin_position_x and moulin_position_y lengths")

    discharges = moulin_discharge_values(params_melt["moulin_discharge"], number_of_moulins)
    meltwater = np.zeros_like(topography)
    for x, y, discharge in zip(xvals, yvals, discharges):
        mx = int(x / dx)
        my = int(y / dy)
        if not (0 <= mx < nx and 0 <= my < ny):
            raise ValueError(f"Moulin coordinate out of bounds: x={x}, y={y}")
        meltwater[my, mx] += discharge / (dx * dy)
    return meltwater


def make_distributed_meltwater_grid():
    active = icethickness > 0
    meltwater = np.zeros_like(topography)
    meltwater[active] = params_melt["surface_melt_rate"]
    return meltwater


surface_input_type = params_melt["surface_input_type"]
if surface_input_type == "moulin":
    smeltrate = make_moulin_meltwater_grid()
elif surface_input_type == "distributed":
    smeltrate = make_distributed_meltwater_grid()
else:
    raise ValueError("surface_input_type must be 'moulin' or 'distributed'")

da = xr.DataArray(
    smeltrate,
    dims=["y", "x"],
    coords=spatial_coordinates(topography_da),
    name="smeltrate")
da.to_netcdf(f"input/input_smeltrate.nc", mode="w")
