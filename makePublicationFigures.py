#!/usr/bin/env python
import argparse
import os
from pathlib import Path

matplotlib_config_dir = Path("/tmp") / "tveroder_matplotlib"
matplotlib_config_dir.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(matplotlib_config_dir))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import LogFormatterSciNotation, LogLocator
from cmcrameri import cm as cmcra
import numpy as np
import xarray as xr
import yaml

from src.TVEroder import getHydraulicHead


FIGURES = [
    {
        "name": "01_input_topography",
        "source": "input",
        "path_key": "input_topography",
        "label": "Bed elevation (m)",
        "cmap": cmcra.batlowK,
        "norm": "linear",
    },
    {
        "name": "02_input_ice_thickness",
        "source": "input",
        "path_key": "input_icethickness",
        "label": "Ice thickness (m)",
        "cmap": cmcra.oslo,
        "norm": "linear",
    },
    {
        "name": "03_input_surface_melt",
        "source": "input",
        "path_key": "Input_smeltrate",
        "label": "Surface input (m s$^{-1}$)",
        "cmap": cmcra.batlowW,
        "norm": "log_positive",
    },
    {
        "name": "04_input_hydraulic_head",
        "source": "derived",
        "variable": "hydraulic_head",
        "label": "Hydraulic head (m)",
        "cmap": cmcra.lipari,
        "norm": "linear",
    },
    {
        "name": "05_output_subglacial_discharge",
        "source": "output",
        "variable": "subglacial_discharge",
        "label": "Subglacial discharge (m$^3$ s$^{-1}$)",
        "cmap": cmcra.glasgow,
        "norm": "log_positive",
    },
    {
        "name": "06_output_slope",
        "source": "output",
        "variable": "slope",
        "label": "Hydraulic slope (-)",
        "cmap": cmcra.lipari,
        "norm": "log_positive",
    },
    {
        "name": "07_output_width",
        "source": "output",
        "variable": "width",
        "label": "Channel width (m)",
        "cmap": cmcra.batlow,
        "norm": "linear_positive",
    },
    {
        "name": "08_output_erosion_rate",
        "source": "output",
        "variable": "erosion_rate",
        "label": "Erosion rate (m s$^{-1}$)",
        "cmap": cmcra.roma_r,
        "norm": "log_positive",
    },
    {
        "name": "09_output_deposition_rate",
        "source": "output",
        "variable": "deposition_rate",
        "label": "Deposition rate (m s$^{-1}$)",
        "cmap": cmcra.devon,
        "norm": "log_positive",
    },
    {
        "name": "10_output_net_change",
        "source": "output",
        "variable": "net_change",
        "label": "Grid-applied net erosion (m s$^{-1}$)",
        "cmap": cmcra.batlow,
        "norm": "log_positive",
    },
    {
        "name": "11_output_erosion_depth",
        "source": "output",
        "variable": "erosion_depth",
        "label": "Cumulative erosion depth (m)",
        "cmap": cmcra.batlow,
        "norm": "log_positive",
    },
]

MODEL_GROUP_PREFIXES = {
    "conceptual": "concept_",
    "physics": "physics_",
}


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--model",
        action="append",
        help="Model name under models/. May be supplied more than once.",
    )
    parser.add_argument(
        "--group",
        action="append",
        choices=tuple(MODEL_GROUP_PREFIXES),
        help="Generate figures for a model group. May be supplied more than once.",
    )
    parser.add_argument("--time-index", type=int, default=-1, help="Output time index for 3D output")
    parser.add_argument("--dpi", type=int, default=600, help="PNG resolution")
    parser.add_argument(
        "--format",
        action="append",
        choices=("png", "pdf"),
        dest="formats",
        help="Output format. May be supplied more than once. Defaults to png and pdf.",
    )
    args = parser.parse_args()
    if not args.model and not args.group:
        parser.error("at least one --model or --group is required")
    return args


def discover_group_models(group):
    prefix = MODEL_GROUP_PREFIXES[group]
    return sorted(
        model_dir.name
        for model_dir in Path("models").glob(f"{prefix}*")
        if (model_dir / "config.yaml").is_file()
    )


def get_selected_models(args):
    models = []
    for model in args.model or []:
        if model not in models:
            models.append(model)
    for group in args.group or []:
        for model in discover_group_models(group):
            if model not in models:
                models.append(model)
    return models


def get_plot_array(dataset, variable, time_index):
    data = dataset[variable]
    if "time" in data.dims:
        data = data.isel(time=time_index)
    return data.values


def get_norm(data, norm_kind):
    if norm_kind == "linear":
        return None, data

    plot_data = np.array(data, dtype=float, copy=True)
    if norm_kind in {"log_positive", "linear_positive"}:
        plot_data[plot_data <= 0] = np.nan

    if norm_kind == "linear_positive":
        return None, plot_data

    positive = plot_data[np.isfinite(plot_data) & (plot_data > 0)]
    if positive.size == 0:
        return None, plot_data

    data_min = np.nanmin(positive)
    data_max = np.nanmax(positive)
    if not np.isfinite(data_min) or not np.isfinite(data_max) or data_min == data_max:
        return None, plot_data

    vmin = 10 ** np.floor(np.log10(data_min))
    vmax = 10 ** np.ceil(np.log10(data_max))
    if vmin == vmax:
        vmin /= 10.0
        vmax *= 10.0

    return LogNorm(vmin=vmin, vmax=vmax), plot_data


def plot_map(data, x, y, figure_spec, output_dir, formats, dpi):
    norm, plot_data = get_norm(data, figure_spec["norm"])
    cmap = figure_spec["cmap"].copy()
    cmap.set_bad("#f0f0f0")

    fig, ax = plt.subplots(figsize=(4.8, 5.8))
    fig.subplots_adjust(left=0.14, right=0.82, bottom=0.10, top=0.96)
    mesh = ax.pcolormesh(
        x / 1000.0,
        y / 1000.0,
        plot_data,
        shading="auto",
        cmap=cmap,
        norm=norm,
    )
    ax.set_aspect("equal")
    ax.set_xlabel("x (km)")
    ax.set_ylabel("y (km)")
    cbar = fig.colorbar(mesh, ax=ax, pad=0.025, fraction=0.045)
    cbar.set_label(figure_spec["label"])
    if isinstance(norm, LogNorm):
        cbar.locator = LogLocator(base=10, subs=(1.0, 2.0, 5.0), numticks=10)
        cbar.formatter = LogFormatterSciNotation(base=10)
        cbar.update_ticks()

    for fmt in formats:
        save_kwargs = {}
        if fmt == "png":
            save_kwargs["dpi"] = dpi
        fig.savefig(output_dir / f"{figure_spec['name']}.{fmt}", **save_kwargs)

    plt.close(fig)


def write_publication_figures(model, formats, time_index, dpi):
    model_dir = Path("models") / model
    config_path = model_dir / "config.yaml"
    if not config_path.is_file():
        raise FileNotFoundError(f"Missing model config: {config_path}")

    publication_dir = model_dir / "output" / "publication"
    publication_dir.mkdir(parents=True, exist_ok=True)

    with config_path.open("r") as f:
        config = yaml.safe_load(f)

    grid = config["grid"]
    paths = config["paths"]
    k = config["TunnelEroder"]["k"]
    input_dir = model_dir / "input"
    output_path = model_dir / "output" / "outputfile.nc"
    if not output_path.is_file():
        raise FileNotFoundError(f"Missing model output: {output_path}")

    topography = xr.open_dataarray(input_dir / paths["input_topography"])
    ice_thickness = xr.open_dataarray(input_dir / paths["input_icethickness"])
    output = xr.open_dataset(output_path)
    _, hydraulic_head = getHydraulicHead(ice_thickness.values, topography.values, k)

    x = np.arange(int(grid["Lx"] / grid["dx"] + 1)) * grid["dx"]
    y = np.arange(int(grid["Ly"] / grid["dy"] + 1)) * grid["dy"]

    for figure_spec in FIGURES:
        if figure_spec["source"] == "input":
            data = xr.open_dataarray(input_dir / paths[figure_spec["path_key"]]).values
        elif figure_spec["source"] == "derived":
            data = hydraulic_head
        elif figure_spec["source"] == "output":
            data = get_plot_array(output, figure_spec["variable"], time_index)
        else:
            raise ValueError(f"Unsupported figure source: {figure_spec['source']}")

        plot_map(data, x, y, figure_spec, publication_dir, formats, dpi)

    print(f"Wrote publication figures to {publication_dir}")


def main():
    args = parse_args()
    formats = args.formats or ["png", "pdf"]

    for model in get_selected_models(args):
        write_publication_figures(model, formats, args.time_index, args.dpi)


if __name__ == "__main__":
    main()
