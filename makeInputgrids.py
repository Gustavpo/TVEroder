import numpy as np
import xarray as xr
import argparse
import sys
import yaml

from src.utilityFunctions import getTopography, getIcethickness
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--model", required=True, help="Model name")
#parser.add_argument("--topo", required=True, help="Topography: gaussian or flat")

args = parser.parse_args()
modelname = args.model

path = Path(f"models/{modelname}")
if not path.is_dir():
    print(f"Error: directory '{path}' does not exist.")
    sys.exit(1)

input_dir = Path(f"models/{modelname}/input")
input_dir.mkdir(parents=True, exist_ok=True)

# Read config file
config_path = path / "config.yaml"

if not config_path.is_file():
    print(f"Error: file '{config_path}' does not exist.")
    sys.exit(1)

# If it exists, read it
with config_path.open("r") as f:
    config = yaml.safe_load(f)
    grid = config["grid"]
    paths = config.get("paths", {})

output_dir = path / paths.get("output_folder", "output")
output_dir.mkdir(parents=True, exist_ok=True)

# --- GRID PARAMETERS ---
dx = grid["dx"]
dy = grid["dy"]
Lx = grid["Lx"]
Ly = grid["Ly"]
rho_ice = grid.get("rho_ice", 920.0)
rho_mantle = grid.get("rho_mantle", 3300.0)
nx = int(Lx/dx+1)
ny = int(Ly/dy+1)

# get topography
topotype = grid["topo_type"]
if topotype == "gaussian":
    mean = grid["mean"]
    stdev = grid["stdev"]
else:
    mean = stdev = None
topography = getTopography(nx, ny, topotype, mean, stdev, dx=dx, dy=dy, config=grid)

# get ice thickness and apply local isostatic bed depression
ice_thickness, topography_updated = getIcethickness(
    dy,
    Ly,
    nx,
    ny,
    topography,
    rho_ice=rho_ice,
    rho_mantle=rho_mantle,
)

# make empty grids
discharge       = np.zeros_like(topography)
bmr             = np.zeros_like(topography)
smeltrate       = np.zeros_like(topography)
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
    smeltrate,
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
