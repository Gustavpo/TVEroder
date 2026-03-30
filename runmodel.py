import numpy as np
import yaml
import xarray as xr

from src.TVEroder import getSubglacialMeltwater, getHydraulicHead, TunnelEroder

modelname = 'experiment1'

with open(f"models/{modelname}/config.yaml", "r") as f:
    config = yaml.safe_load(f)

    # Extract scalars
    grid = config["grid"]
    numerics = config["numerics"]
    params_erosion = config["TunnelEroder"]
    params_melt = config["meltwater"]

    # Load NetCDF arrays
    paths = config["paths"]
    data = dict(
                discharge       = xr.open_dataarray(paths["input_discharge"]).values,
                topography      = xr.open_dataarray(paths["input_topography"]).values,
                icethickness    = xr.open_dataarray(paths["input_icethickness"]).values,
                bmeltrate       = xr.open_dataarray(paths["input_bmeltrate"]).values,
                smeltrate       = xr.open_dataarray(paths["Input_smeltrate"]).values,
                D15             = xr.open_dataarray(paths["input_D15"]).values
    )
    outputfolder = paths['output_folder']

# --- GRID PARAMETERS ---
dx   = grid["dx"]
dy   = grid["dy"]
Lx   = grid["Lx"]
Ly   = grid["Ly"]
nx   = grid["nx"]
ny   = grid["ny"]

# --- TUNNEL ERODER PHYSICS ---
K1      = params_erosion["K1"]
K2      = params_erosion["K2"]
D15_val = params_erosion["D15"]
c_bar   = params_erosion["c_bar"]
rho_s   = params_erosion["rho_s"]
f_cc    = params_erosion["f_cc"]
k       = params_erosion["k"]
L_conc  = params_erosion["L_conc"]
por     = params_erosion["por"]
Wmax    = params_erosion["Wmax"]
flow_router_tunnel = params_erosion["FlowRouter"]

# --- MELTWATER PHYSICS ---
bmr          = params_melt["bmr"]
smr          = params_melt["smr"]
flow_router_melt = params_melt["FlowRouter"]

# --- NUMERICAL PARAMETERS ---
runtime  = numerics["runtime"]
timestep = numerics["timestep"]

DiagnosticsFlag = 1 #flag to print some figures for diagnostics 1 is True and 0 is False

# --- GET INITIAL HYDRAULIC POTENTIAL ---
phi, hhead = getHydraulicHead(data['icethickness'], data['topography'], k)

# --- GET INITIAL SUBGLACIAL DISCHARGE ---
subglacial_water_flux, subglacial_discharge = getSubglacialMeltwater(nx, ny, Lx, Ly, 
                                                          bmr, data['smeltrate'], 
                                                          data['icethickness'], phi, 
                                                          flow_router_tunnel)

# --- RUN MODEL ---
output = TunnelEroder(runtime, timestep, 
                      K1, K2, D15_val, c_bar, rho_s, f_cc, phi, L_conc, por, Wmax,
                      nx, ny, dx, dy, Lx, Ly, 
                      subglacial_water_flux, subglacial_discharge, data['topography'], data['icethickness'], 
                      flow_router_tunnel, 
                      DiagnosticsFlag)


ds = xr.Dataset(
    {key: (("y", "x"), value) for key, value in output.items()}
)

ds.to_netcdf(f"{outputfolder}/outputfile.nc")