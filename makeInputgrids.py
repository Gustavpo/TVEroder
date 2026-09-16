import argparse
import sys
from pathlib import Path

import numpy as np
import xarray as xr
import yaml

from src.model_io import load_netcdf_geometry, load_optional_netcdf_d15
from src.utilityFunctions import getIcethickness, getTopography


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", required=True, help="Model name")
    parser.add_argument(
        "--config-file",
        default="config.yaml",
        help="Configuration filename relative to the model directory",
    )
    return parser.parse_args()


def generated_geometry(grid):
    dx = grid["dx"]
    dy = grid["dy"]
    Lx = grid["Lx"]
    Ly = grid["Ly"]
    nx = int(Lx / dx + 1)
    ny = int(Ly / dy + 1)
    rho_ice = grid.get("rho_ice", 920.0)
    rho_mantle = grid.get("rho_mantle", 3300.0)

    topography_type = grid["topo_type"]
    if topography_type == "gaussian":
        mean = grid["mean"]
        stdev = grid["stdev"]
    else:
        mean = stdev = None

    topography_values = getTopography(
        nx,
        ny,
        topography_type,
        mean,
        stdev,
        dx=dx,
        dy=dy,
        config=grid,
    )
    ice_values, topography_values = getIcethickness(
        dy,
        Ly,
        nx,
        ny,
        topography_values,
        rho_ice=rho_ice,
        rho_mantle=rho_mantle,
    )
    coords = {
        "x": ("x", np.arange(nx) * dx, {"units": "m"}),
        "y": ("y", np.arange(ny) * dy, {"units": "m"}),
    }
    topography = xr.DataArray(
        topography_values,
        dims=("y", "x"),
        coords=coords,
        name="topography",
        attrs={"units": "m", "positive": "up", "geometry_input_mode": "generated"},
    )
    ice_thickness = xr.DataArray(
        ice_values,
        dims=("y", "x"),
        coords=coords,
        name="ice_thickness",
        attrs={"units": "m", "geometry_input_mode": "generated"},
    )
    return topography, ice_thickness


def write_input(data_array, input_dir, filename):
    data_array.to_netcdf(input_dir / filename, mode="w")


def main():
    args = parse_args()
    model_dir = Path("models") / args.model
    if not model_dir.is_dir():
        print(f"Error: directory '{model_dir}' does not exist.")
        sys.exit(1)

    config_path = model_dir / args.config_file
    if not config_path.is_file():
        print(f"Error: file '{config_path}' does not exist.")
        sys.exit(1)

    with config_path.open("r") as stream:
        config = yaml.safe_load(stream)
    grid = config["grid"]
    params_erosion = config["TunnelEroder"]
    paths = config.get("paths", {})

    input_dir = model_dir / "input"
    input_dir.mkdir(parents=True, exist_ok=True)
    output_dir = model_dir / paths.get("output_folder", "output")
    output_dir.mkdir(parents=True, exist_ok=True)

    input_mode = grid.get("input_mode", "generated")
    if input_mode == "generated":
        topography, ice_thickness = generated_geometry(grid)
    elif input_mode == "netcdf":
        topography, ice_thickness = load_netcdf_geometry(model_dir, grid)
    else:
        raise ValueError("grid.input_mode must be 'generated' or 'netcdf'")

    zeros = xr.zeros_like(topography)
    D15 = load_optional_netcdf_d15(model_dir, grid, topography, ice_thickness)
    if D15 is None:
        D15 = xr.full_like(
            topography,
            float(params_erosion["D15"]),
            dtype=float,
        ).rename("D15")
        D15.attrs = {
            "units": "m",
            "long_name": "15th-percentile bed-material grain-size diameter",
            "source": "TunnelEroder.D15 configuration default",
        }
    inputs = {
        "input_topography": topography,
        "input_icethickness": ice_thickness,
        "input_discharge": zeros.rename("discharge"),
        "input_bmeltrate": zeros.rename("bmeltrate"),
        "Input_smeltrate": zeros.rename("smeltrate"),
        "input_D15": D15,
    }
    default_filenames = {
        "input_topography": "input_topography.nc",
        "input_icethickness": "input_icethickness.nc",
        "input_discharge": "input_discharge.nc",
        "input_bmeltrate": "input_bmeltrate.nc",
        "Input_smeltrate": "input_smeltrate.nc",
        "input_D15": "input_D15.nc",
    }
    for path_key, data_array in inputs.items():
        write_input(data_array, input_dir, paths.get(path_key, default_filenames[path_key]))


if __name__ == "__main__":
    main()
