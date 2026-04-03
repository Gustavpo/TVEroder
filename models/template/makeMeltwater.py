import numpy as np
import yaml
import xarray as xr 

#modelname = 'test'

topography = xr.open_dataarray(f"input/input_topography.nc").values

with open(f"config.yaml", "r") as f:
    config = yaml.safe_load(f)
    grid = config["grid"]
    params_melt = config["meltwater"]
    
# --- GRID PARAMETERS ---
dx = grid["dx"]
dy = grid["dy"]
Lx = grid["Lx"]
Ly = grid["Ly"]
nx = int(Lx/dx+1)
ny = int(Ly/dy+1)

# --- SURFACE MELTRATE ---
smr = params_melt["smr"]

# --- MAKE MELTWATER GRID ---
xvals = params_melt["moulin_position_x"]
yvals = params_melt["moulin_position_y"]
my = int(yvals[0]/dy)
mx = int(xvals[0]/dx)
moulin_melt = np.zeros_like(topography)
smr_input = smr/(dx*dy) # m/s
moulin_melt[my,mx] = smr_input
smr = moulin_melt

da = xr.DataArray(
    smr,
    dims=["y", "x"],
    coords={
        "x": np.arange(nx) * dx,
        "y": np.arange(ny) * dy
    },
    name="smeltrate")
da.to_netcdf(f"input/input_smeltrate.nc", mode="w")
