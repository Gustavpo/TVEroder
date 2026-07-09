import numpy as np
import yaml
import xarray as xr
import argparse

from src.TVEroder import getSubglacialMeltwater, getHydraulicHead, TunnelEroder
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--model", required=True, help="Model name")
parser.add_argument(
    "--output-mode",
    choices=["final", "all", "interval"],
    help="Override numerics.output_mode for this run",
)
parser.add_argument(
    "--output-interval",
    type=int,
    help="Override numerics.output_interval for interval output mode",
)
parser.add_argument(
    "--deposition-mode",
    choices=["zero_deposition", "cap_initial_bed", "allow_aggradation"],
    help="Override numerics.deposition_mode for this run",
)
parser.add_argument(
    "--output-folder",
    help="Override paths.output_folder for this run",
)

args = parser.parse_args()
modelname = args.model


def get_saved_step_indices(nsteps, numerics, output_mode_override=None, output_interval_override=None):
    output_mode = output_mode_override or numerics.get("output_mode")
    if output_mode is None:
        output_mode = "all" if numerics.get("print_all_time_steps", False) else "final"

    if output_mode not in {"final", "all", "interval"}:
        raise ValueError("numerics.output_mode must be one of: final, all, interval")

    output_interval = (
        output_interval_override
        if output_interval_override is not None
        else numerics.get("output_interval")
    )
    if output_mode == "final":
        return output_mode, None

    if output_mode == "all":
        return output_mode, np.arange(nsteps, dtype=int)

    if output_interval is None:
        raise ValueError("numerics.output_interval is required when output_mode is 'interval'")
    if output_interval < 1:
        raise ValueError("numerics.output_interval must be at least 1")

    saved_steps = list(range(0, nsteps, output_interval))
    final_step = nsteps - 1
    if saved_steps[-1] != final_step:
        saved_steps.append(final_step)
    return output_mode, np.asarray(saved_steps, dtype=int)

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
    outputfolder = base_dir / (args.output_folder or paths['output_folder'])
    outputfolder.mkdir(parents=True, exist_ok=True)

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
eta     = params_erosion.get("eta", 1.0)
flow_router_tunnel = params_erosion["FlowRouter"]
channel_orientation = params_erosion["channel_orientation"]
orientation_downstream_cells = params_erosion["orientation_downstream_cells"]

# --- MELTWATER PHYSICS ---
bmr          = params_melt["bmr"]
flow_router_melt = params_melt["FlowRouter"]

# --- NUMERICAL PARAMETERS ---
nsteps = numerics["nsteps"]
dt = numerics["dt"]
output_mode, saved_step_indices = get_saved_step_indices(
    nsteps,
    numerics,
    args.output_mode,
    args.output_interval,
)

diagnostics_flag = numerics.get("diagnostics", False)
diagnostics_dir = outputfolder / "diagnostics"
maintain_fixed_ice_surface = numerics.get("maintain_fixed_ice_surface", True)
deposition_mode = args.deposition_mode or numerics.get("deposition_mode", "cap_initial_bed")

# --- GET INITIAL HYDRAULIC POTENTIAL ---
phi, hhead = getHydraulicHead(data['icethickness'], data['topography'], k)

# --- GET INITIAL SUBGLACIAL DISCHARGE ---
subglacial_water_flux, subglacial_discharge = getSubglacialMeltwater(nx, ny, Lx, Ly, 
                                                          bmr, data['smeltrate'], 
                                                          data['icethickness'], phi, 
                                                          flow_router_tunnel)

# --- RUN MODEL ---
print_all_time_steps = output_mode != "final"
output = TunnelEroder(nsteps, dt,
                      K1, K2, D15_val, rho_s, f_cc, c_bar, Wmax, L_conc, poro, eta, phi, 
                      nx, ny, dx, dy, Lx, Ly, 
                      subglacial_water_flux, subglacial_discharge, data['topography'], data['icethickness'], 
                      flow_router_tunnel, channel_orientation, orientation_downstream_cells,
                      diagnostics_flag, print_all_time_steps, diagnostics_dir, saved_step_indices,
                      maintain_fixed_ice_surface, deposition_mode)

if saved_step_indices is not None:
    time = saved_step_indices * dt
    x = np.linspace(0, Lx, nx)
    y = np.linspace(0, Ly, ny)

    ds = xr.Dataset(
        {key: (("time", "y", "x"), value) for key, value in output.items()},
        coords={
            "time": time,
            "model_step": ("time", saved_step_indices),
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
