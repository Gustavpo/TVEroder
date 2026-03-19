import numpy as np
import yaml
import xarray as xr 

modelname = 'experiment1'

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
nx = grid["nx"]
ny = grid["ny"]

# --- SURFACE MELTRATE ---
smr = params_melt["smr"]

# --- MAKE MELTWATER GRID ---
my = int(15000/dx)
mx = int(10000/dy)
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