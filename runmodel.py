import numpy as np
import yaml
import xarray as xr
import argparse

from src.TVEroder import getSubglacialMeltwater, getHydraulicHead, TunnelEroder
from src.model_io import grid_geometry_from_dataarray, spatial_coordinates
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--model", required=True, help="Model name")
parser.add_argument(
    "--config-file",
    default="config.yaml",
    help="Configuration filename relative to the model directory",
)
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

config_path = base_dir / args.config_file
with config_path.open("r") as f:
    config = yaml.safe_load(f)

    # Extract scalars
    grid = config["grid"]
    numerics = config["numerics"]
    params_erosion = config["TunnelEroder"]
    params_melt = config["meltwater"]

    # Load NetCDF arrays
    paths = config["paths"]
    input_arrays = dict(
                discharge       = xr.open_dataarray(base_dir_input / paths["input_discharge"]).load(),
                topography      = xr.open_dataarray(base_dir_input / paths["input_topography"]).load(),
                icethickness    = xr.open_dataarray(base_dir_input / paths["input_icethickness"]).load(),
                bmeltrate       = xr.open_dataarray(base_dir_input / paths["input_bmeltrate"]).load(),
                smeltrate       = xr.open_dataarray(base_dir_input / paths["Input_smeltrate"]).load(),
                D15             = xr.open_dataarray(base_dir_input / paths["input_D15"]).load()
    )
    data = {name: data_array.values for name, data_array in input_arrays.items()}
    outputfolder = base_dir / (args.output_folder or paths['output_folder'])
    outputfolder.mkdir(parents=True, exist_ok=True)

# --- GRID PARAMETERS ---
geometry = grid_geometry_from_dataarray(input_arrays["topography"])
dx = geometry.dx
dy = geometry.dy
Lx = geometry.Lx
Ly = geometry.Ly
nx = geometry.nx
ny = geometry.ny
for name, data_array in input_arrays.items():
    if data_array.dims != ("y", "x") or data_array.shape != (ny, nx):
        raise ValueError(f"input {name} does not match the topography grid")


# --- TUNNEL ERODER PHYSICS ---
K1      = params_erosion["K1"]
K2      = params_erosion["K2"]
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
mask_ice_free_cells = grid.get("mask_ice_free_cells", False)

D15_grid = data["D15"]
D15_required = (
    data["icethickness"] > 0.0
    if mask_ice_free_cells
    else np.ones_like(D15_grid, dtype=bool)
)
if np.any(~np.isfinite(D15_grid[D15_required])) or np.any(
    D15_grid[D15_required] <= 0.0
):
    raise ValueError("input D15 must be finite and greater than zero in active cells")

# --- GET INITIAL HYDRAULIC POTENTIAL ---
phi, hhead = getHydraulicHead(data['icethickness'], data['topography'], k)

# --- GET INITIAL SUBGLACIAL DISCHARGE ---
subglacial_water_flux, subglacial_discharge = getSubglacialMeltwater(nx, ny, Lx, Ly,
                                                          data['bmeltrate'], data['smeltrate'],
                                                          data['icethickness'], phi,
                                                          flow_router_tunnel,
                                                          mask_ice_free_cells)

# --- RUN MODEL ---
print_all_time_steps = output_mode != "final"
output = TunnelEroder(nsteps, dt,
                      K1, K2, D15_grid, rho_s, f_cc, c_bar, Wmax, L_conc, poro, eta, k, phi,
                      nx, ny, dx, dy, Lx, Ly, 
                      subglacial_water_flux, subglacial_discharge, data['topography'], data['icethickness'], 
                      flow_router_tunnel, channel_orientation, orientation_downstream_cells,
                      diagnostics_flag, print_all_time_steps, diagnostics_dir, saved_step_indices,
                      maintain_fixed_ice_surface, deposition_mode, mask_ice_free_cells)

output_coords = spatial_coordinates(input_arrays["topography"])
output_attrs = {
    name: value
    for name, value in input_arrays["topography"].attrs.items()
    if name.startswith("geometry_") or name.startswith("source_")
}
output_attrs.update(
    {
        "model_config_file": args.config_file,
        "surface_input_type": params_melt["surface_input_type"],
        "basal_input_type": params_melt.get("basal_input_type", "uniform"),
        "meltwater_source_file": params_melt.get("source_file", "configured"),
    }
)

if saved_step_indices is not None:
    time = saved_step_indices * dt

    ds = xr.Dataset(
        {key: (("time", "y", "x"), value) for key, value in output.items()},
        coords={
            "time": time,
            "model_step": ("time", saved_step_indices),
            **output_coords,
        },
        attrs=output_attrs,
    )
else:
    ds = xr.Dataset(
        {key: (("y", "x"), value) for key, value in output.items()},
        coords=output_coords,
        attrs=output_attrs,
    )

ds.to_netcdf(f"{outputfolder}/outputfile.nc")


#ds = xr.Dataset(
#    {key: (("y", "x"), value) for key, value in output.items()}
#)
#
#ds.to_netcdf(f"{outputfolder}/outputfile.nc")
