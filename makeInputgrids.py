import numpy as np
import xarray as xr

from src.utilityFunctions import getTopography, getIcethickness

modelname = 'experiment1'

# Define the grid size
dx = 100
dy = 100
Lx = 20000
Ly = 100000
nx = int(Lx/dx+1)
ny = int(Ly/dy+1)

# get topography
topography      = getTopography(nx, ny, 'gaussian')

# get ice thickness
ice_thickness, topography_updated   = getIcethickness(dy, Ly, nx, ny, topography)

# make empty grids
discharge       = np.zeros_like(topography)
bmr             = np.zeros_like(topography)
smr             = np.zeros_like(topography)
D15             = np.zeros_like(topography)

# write netcdf files
da = xr.DataArray(
    topography_updated,
    dims=["y", "x"],
    coords={
        "x": np.arange(nx) * dx,
        "y": np.arange(ny) * dx
    },
    name="topography")
da.to_netcdf(f"models/{modelname}/input/input_topography.nc", mode="w")

da = xr.DataArray(
    ice_thickness,
    dims=["y", "x"],
    coords={
        "x": np.arange(nx) * dx,
        "y": np.arange(ny) * dx
    },
    name="ice_thickness")
da.to_netcdf(f"models/{modelname}/input/input_icethickness.nc", mode="w")

da = xr.DataArray(
    discharge,
    dims=["y", "x"],
    coords={
        "x": np.arange(nx) * dx,
        "y": np.arange(ny) * dx
    },
    name="discharge")
da.to_netcdf(f"models/{modelname}/input/input_discharge.nc", mode="w")

da = xr.DataArray(
    bmr,
    dims=["y", "x"],
    coords={
        "x": np.arange(nx) * dx,
        "y": np.arange(ny) * dx
    },
    name="bmeltrate")
da.to_netcdf(f"models/{modelname}/input/input_bmeltrate.nc", mode="w")

da = xr.DataArray(
    smr,
    dims=["y", "x"],
    coords={
        "x": np.arange(nx) * dx,
        "y": np.arange(ny) * dx
    },
    name="smeltrate")
da.to_netcdf(f"models/{modelname}/input/input_smeltrate.nc", mode="w")

da = xr.DataArray(
    D15,
    dims=["y", "x"],
    coords={
        "x": np.arange(nx) * dx,
        "y": np.arange(ny) * dx
    },
    name="D15")
da.to_netcdf(f"models/{modelname}/input/input_D15.nc", mode="w")


