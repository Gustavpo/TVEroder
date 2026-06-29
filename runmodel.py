import numpy as np
import yaml
import xarray as xr
import argparse

from src.TVEroder import getSubglacialMeltwater, getHydraulicHead, TunnelEroder
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--model", required=True, help="Model name")

args = parser.parse_args()
modelname = args.model

base_dir = Path(f"models/{modelname}")
base_dir_input = Path(f"models/{modelname}/input")

with open(f"{base_dir}/config.yaml", "r") as f:
    config = yaml.safe_load(f)

    # Extract scalars
    grid = config["grid"]
    numerics = config["numerics"]
    params_erosion = config["TunnelEroder"]
    params_melt = config["meltwater"]

    # Load NetCDF arrays
    paths = config["paths"]
    data = dict(
                discharge       = xr.open_dataarray(base_dir_input / paths["input_discharge"]).values,
                topography      = xr.open_dataarray(base_dir_input / paths["input_topography"]).values,
                icethickness    = xr.open_dataarray(base_dir_input / paths["input_icethickness"]).values,
                bmeltrate       = xr.open_dataarray(base_dir_input / paths["input_bmeltrate"]).values,
                smeltrate       = xr.open_dataarray(base_dir_input / paths["Input_smeltrate"]).values,
                D15             = xr.open_dataarray(base_dir_input / paths["input_D15"]).values
    )
    outputfolder = base_dir / paths['output_folder']

# --- GRID PARAMETERS ---
dx   = grid["dx"]
dy   = grid["dy"]
Lx   = grid["Lx"]
Ly   = grid["Ly"]
#nx   = grid["nx"]
#ny   = grid["ny"]
nx = int(Lx/dx+1)
ny = int(Ly/dy+1)


# --- TUNNEL ERODER PHYSICS ---
K1      = params_erosion["K1"]
K2      = params_erosion["K2"]
D15_val = params_erosion["D15"]
rho_s   = params_erosion["rho_s"]
f_cc    = params_erosion["f_cc"]
k       = params_erosion["k"]
c_bar   = params_erosion["c_bar"]
Wmax    = params_erosion["Wmax"]
L_conc  = params_erosion["L_conc"]
poro    = params_erosion["poro"]
flow_router_tunnel = params_erosion["FlowRouter"]
channel_orientation = params_erosion["channel_orientation"]
orientation_downstream_cells = params_erosion["orientation_downstream_cells"]

# --- MELTWATER PHYSICS ---
bmr          = params_melt["bmr"]
flow_router_melt = params_melt["FlowRouter"]

# --- NUMERICAL PARAMETERS ---
nsteps = numerics["nsteps"]
dt = numerics["dt"]

diagnostics_flag = numerics.get("diagnostics", False)
diagnostics_dir = outputfolder / "diagnostics"

# --- GET INITIAL HYDRAULIC POTENTIAL ---
phi, hhead = getHydraulicHead(data['icethickness'], data['topography'], k)

# --- GET INITIAL SUBGLACIAL DISCHARGE ---
subglacial_water_flux, subglacial_discharge = getSubglacialMeltwater(nx, ny, Lx, Ly, 
                                                          bmr, data['smeltrate'], 
                                                          data['icethickness'], phi, 
                                                          flow_router_tunnel)

# --- RUN MODEL ---
print_all_time_steps = numerics["print_all_time_steps"]
output = TunnelEroder(nsteps, dt,
                      K1, K2, D15_val, rho_s, f_cc, c_bar, Wmax, L_conc, poro, phi, 
                      nx, ny, dx, dy, Lx, Ly, 
                      subglacial_water_flux, subglacial_discharge, data['topography'], data['icethickness'], 
                      flow_router_tunnel, channel_orientation, orientation_downstream_cells,
                      diagnostics_flag, print_all_time_steps, diagnostics_dir)

if print_all_time_steps:
    time = np.arange(nsteps) * dt
    x = np.linspace(0, Lx, nx)
    y = np.linspace(0, Ly, ny)

    ds = xr.Dataset(
        {key: (("time", "y", "x"), value) for key, value in output.items()},
        coords={
            "time": time,
            "y": y,
            "x": x,
        },
    )
else:
    ds = xr.Dataset(
        {key: (("y", "x"), value) for key, value in output.items()}
    )

ds.to_netcdf(f"{outputfolder}/outputfile.nc")


#ds = xr.Dataset(
#    {key: (("y", "x"), value) for key, value in output.items()}
#)
#
#ds.to_netcdf(f"{outputfolder}/outputfile.nc")
