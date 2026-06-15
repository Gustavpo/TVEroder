import numpy as np
import yaml
import xarray as xr


topography = xr.open_dataarray("input/input_topography.nc").values

with open("config.yaml", "r") as f:
    config = yaml.safe_load(f)
    grid = config["grid"]
    params_melt = config["meltwater"]

dx = grid["dx"]
dy = grid["dy"]
Lx = grid["Lx"]
Ly = grid["Ly"]
nx = int(Lx / dx + 1)
ny = int(Ly / dy + 1)

meltwater = np.zeros_like(topography)
smr = params_melt["smr"]
if smr != 0:
    xvals = params_melt["moulin_position_x"]
    yvals = params_melt["moulin_position_y"]
    my = int(yvals[0] / dy)
    mx = int(xvals[0] / dx)
    meltwater[my, mx] = smr / (dx * dy)

da = xr.DataArray(
    meltwater,
    dims=["y", "x"],
    coords={
        "x": np.arange(nx) * dx,
        "y": np.arange(ny) * dy,
    },
    name="smeltrate",
)
da.to_netcdf("input/input_smeltrate.nc", mode="w")
