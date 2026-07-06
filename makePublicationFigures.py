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
from matplotlib.colors import BoundaryNorm, ListedColormap, LogNorm
from matplotlib.ticker import LogFormatterSciNotation, LogLocator
from matplotlib.transforms import Bbox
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
        "profile_label": "Discharge (m$^3$ s$^{-1}$)",
        "cmap": ListedColormap(["#050505", "#3b0f70", "#2c7fb8", "#fdae61", "#ffff66"]),
        "norm": "discrete_bounds",
        "bounds": [0.0, 1.0e-2, 1.0e-1, 1.0, 5.0, 20.0],
        "ticks": [1.0e-2, 1.0e-1, 1.0, 5.0, 20.0],
        "ticklabels": ["$10^{-2}$", "$10^{-1}$", "$1$", "$5$", "$20$"],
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
        "profile_label": "Erosion depth (m)",
        "cmap": cmcra.batlow,
        "norm": "log_positive",
        "flow_capture_style": {
            "cmap": ListedColormap(
                [
                    "#050505",
                    "#253494",
                    "#2c7fb8",
                    "#41b6c4",
                    "#a1dab4",
                    "#fdae61",
                    "#f46d43",
                    "#d73027",
                    "#b2182b",
                    "#800026",
                ]
            ),
            "norm": "discrete_bounds",
            "bounds": [0.0, 1.0e-2, 1.0e-1, 1.0, 5.0, 20.0, 50.0, 100.0, 200.0, 400.0, 600.0],
            "ticks": [1.0e-2, 1.0e-1, 1.0, 5.0, 20.0, 50.0, 100.0, 200.0, 400.0, 600.0],
            "ticklabels": ["$10^{-2}$", "$10^{-1}$", "$1$", "$5$", "$20$", "$50$", "$100$", "$200$", "$400$", "$600$"],
        },
    },
]

TIME_PANEL_VARIABLES = {
    "subglacial_discharge",
    "erosion_depth",
    "net_change",
}

MODEL_GROUP_PREFIXES = {
    "conceptual": "concept_",
    "physics": "physics_",
}
MAX_LOG_DECADES = 6
PROFILE_PANEL_MODEL = "concept_flow_capture_time_evolution"
DISTRIBUTED_MELT_MODEL = "concept_distributed_melt_flat"
PROFILE_PANEL_VARIABLES = {
    "subglacial_discharge",
    "erosion_depth",
}
PROFILE_PANEL_Y_KM = [15.0, 25.0, 35.0]
REGULAR_CONCEPTUAL_FIGSIZE = (3.2, 5.8)
REGULAR_CONCEPTUAL_ADJUST = {
    "left": 0.13,
    "right": 0.74,
    "bottom": 0.10,
    "top": 0.96,
}
REGULAR_CONCEPTUAL_BBOX = Bbox.from_bounds(0.745, 0.17, 2.34, 5.50)
FLOW_CAPTURE_PROFILE_BBOX = Bbox.from_bounds(2.45, 0.25, 3.20, 6.55)
FLOW_CAPTURE_MAP_BBOX = Bbox.from_bounds(1.60, 0.15, 3.05, 5.60)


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
    parser.add_argument(
        "--time-panel",
        type=int,
        help="Generate time-evolution panels at this many equally spaced output times.",
    )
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
    if args.time_panel is not None and args.time_panel < 2:
        parser.error("--time-panel must be at least 2")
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


def get_time_panel_indices(dataset, count):
    if "time" not in dataset.sizes:
        raise ValueError(
            "time-panel output requires saved time steps. Re-run the model with "
            "numerics.output_mode: all or interval."
        )
    time_count = dataset.sizes["time"]
    if count > time_count:
        raise ValueError(f"--time-panel {count} exceeds available time steps ({time_count})")
    return np.linspace(0, time_count - 1, count, dtype=int).tolist()


def get_time_output_label(dataset, time_index):
    if "model_step" in dataset:
        return int(dataset["model_step"].isel(time=time_index).values)
    return time_index


def get_norm(data, norm_kind, max_log_decades=MAX_LOG_DECADES):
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

    vmax = 10 ** np.ceil(np.log10(data_max))
    vmin = 10 ** np.floor(np.log10(data_min))
    vmin = max(vmin, vmax / (10 ** max_log_decades))
    if vmin == vmax:
        vmin /= 10.0
        vmax *= 10.0

    return LogNorm(vmin=vmin, vmax=vmax), plot_data


def get_plot_style(data, figure_spec):
    if figure_spec["norm"] == "discrete_bounds":
        plot_data = np.array(data, dtype=float, copy=True)
        plot_data[~np.isfinite(plot_data)] = np.nan
        bounds = figure_spec["bounds"]
        norm = BoundaryNorm(bounds, figure_spec["cmap"].N, clip=True)
        return norm, plot_data

    max_log_decades = figure_spec.get("log_decades", MAX_LOG_DECADES)
    return get_norm(data, figure_spec["norm"], max_log_decades)


def configure_log_colorbar(cbar, norm, max_log_decades):
    cbar.locator = LogLocator(base=10, subs=(1.0,), numticks=max_log_decades + 2)
    cbar.formatter = LogFormatterSciNotation(base=10)
    cbar.update_ticks()


def get_moulin_overlay(config, figure_spec):
    meltwater = config.get("meltwater", {})
    if figure_spec["name"] != "05_output_subglacial_discharge":
        return None
    if meltwater.get("surface_input_type") != "moulin":
        return None

    x_positions = meltwater.get("moulin_position_x", [])
    y_positions = meltwater.get("moulin_position_y", [])
    if len(x_positions) != len(y_positions):
        return None

    return np.asarray(x_positions, dtype=float), np.asarray(y_positions, dtype=float)


def should_add_profile_panel(model, figure_spec):
    return (
        model == PROFILE_PANEL_MODEL
        and figure_spec.get("variable") in PROFILE_PANEL_VARIABLES
    )


def is_regular_conceptual_model(model):
    return model.startswith("concept_") and model != PROFILE_PANEL_MODEL


def get_model_figure_spec(model, figure_spec):
    if model == PROFILE_PANEL_MODEL and "flow_capture_style" in figure_spec:
        return {**figure_spec, **figure_spec["flow_capture_style"]}
    if (
        model == DISTRIBUTED_MELT_MODEL
        and figure_spec.get("variable") == "subglacial_discharge"
    ):
        return {
            **figure_spec,
            "cmap": ListedColormap(["#050505", "#3b0f70", "#2c7fb8", "#41ab5d", "#fdae61"]),
            "norm": "discrete_bounds",
            "bounds": [0.0, 1.0e-2, 2.5e-2, 5.0e-2, 7.5e-2, 1.0e-1],
            "ticks": [1.0e-2, 2.5e-2, 5.0e-2, 7.5e-2, 1.0e-1],
            "ticklabels": ["$0.01$", "$0.025$", "$0.05$", "$0.075$", "$0.1$"],
        }
    return figure_spec


def get_profile_rows(y, profile_y_km=PROFILE_PANEL_Y_KM):
    y_km = y / 1000.0
    return [(target_y, int(np.argmin(np.abs(y_km - target_y)))) for target_y in profile_y_km]


def plot_profile_panel(ax, data, x, y, figure_spec):
    x_km = x / 1000.0
    line_colors = ["#1b1b1b", "#7570b3", "#d95f02"]
    for color, (target_y, row_index) in zip(line_colors, get_profile_rows(y)):
        profile = np.array(data[row_index, :], dtype=float, copy=True)
        profile[profile <= 0] = np.nan
        ax.plot(x_km, profile, color=color, linewidth=1.25, label=f"y = {target_y:g} km")

    if "bounds" in figure_spec:
        ax.set_ylim(0.0, figure_spec["bounds"][-1])

    ax.set_xlim(x_km[0], x_km[-1])
    ax.set_xlabel("x (km)")
    ax.set_ylabel(figure_spec.get("profile_label", figure_spec["label"]))
    ax.grid(True, color="#d0d0d0", linewidth=0.45)
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(1.04, 1.0),
        borderaxespad=0.0,
        frameon=False,
        ncol=1,
        fontsize=7,
    )


def plot_map(
    data,
    x,
    y,
    figure_spec,
    output_dir,
    formats,
    dpi,
    moulin_overlay=None,
    output_name=None,
    profile_panel=False,
    regular_conceptual_layout=False,
    flow_capture_layout=False,
):
    norm, plot_data = get_plot_style(data, figure_spec)
    cmap = figure_spec["cmap"].copy()
    cmap.set_bad("#f0f0f0")

    if profile_panel:
        fig, (ax, profile_ax) = plt.subplots(
            2,
            1,
            figsize=(5.8, 7.0),
            gridspec_kw={"height_ratios": [5.3, 1.2], "hspace": 0.12},
        )
        fig.subplots_adjust(left=0.16, right=0.82, bottom=0.11, top=0.96)
    else:
        if regular_conceptual_layout:
            fig, ax = plt.subplots(figsize=REGULAR_CONCEPTUAL_FIGSIZE)
        else:
            fig, ax = plt.subplots(figsize=(4.8, 5.8))
        profile_ax = None
        if regular_conceptual_layout:
            fig.subplots_adjust(**REGULAR_CONCEPTUAL_ADJUST)
        else:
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
    if regular_conceptual_layout:
        ax.set_anchor("W")
    if profile_panel:
        ax.tick_params(labelbottom=False)
    else:
        ax.set_xlabel("x (km)")
    ax.set_ylabel("y (km)")
    if regular_conceptual_layout:
        ax.yaxis.labelpad = -2.0
    if moulin_overlay is not None:
        moulin_x, moulin_y = moulin_overlay
        ax.scatter(
            moulin_x / 1000.0,
            moulin_y / 1000.0,
            s=10,
            c="black",
            marker="o",
            edgecolors="none",
            zorder=5,
        )
    cbar = fig.colorbar(mesh, ax=ax, pad=0.025, fraction=0.045)
    cbar.set_label(figure_spec["label"])
    if isinstance(norm, LogNorm):
        max_log_decades = figure_spec.get("log_decades", MAX_LOG_DECADES)
        configure_log_colorbar(cbar, norm, max_log_decades)
    elif isinstance(norm, BoundaryNorm):
        cbar.set_ticks(figure_spec["ticks"])
        cbar.ax.set_yticklabels(figure_spec["ticklabels"])

    if profile_ax is not None:
        map_position = ax.get_position()
        profile_position = profile_ax.get_position()
        profile_ax.set_position(
            [map_position.x0, profile_position.y0, map_position.width, profile_position.height]
        )
        plot_profile_panel(profile_ax, data, x, y, figure_spec)

    for fmt in formats:
        save_kwargs = {}
        if fmt == "png":
            save_kwargs["dpi"] = dpi
        if regular_conceptual_layout:
            save_kwargs["bbox_inches"] = REGULAR_CONCEPTUAL_BBOX
        elif flow_capture_layout and profile_panel:
            save_kwargs["bbox_inches"] = FLOW_CAPTURE_PROFILE_BBOX
        elif flow_capture_layout:
            save_kwargs["bbox_inches"] = FLOW_CAPTURE_MAP_BBOX
        fig.savefig(output_dir / f"{output_name or figure_spec['name']}.{fmt}", **save_kwargs)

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

    for base_figure_spec in FIGURES:
        figure_spec = get_model_figure_spec(model, base_figure_spec)
        if figure_spec["source"] == "input":
            data = xr.open_dataarray(input_dir / paths[figure_spec["path_key"]]).values
        elif figure_spec["source"] == "derived":
            data = hydraulic_head
        elif figure_spec["source"] == "output":
            data = get_plot_array(output, figure_spec["variable"], time_index)
        else:
            raise ValueError(f"Unsupported figure source: {figure_spec['source']}")

        moulin_overlay = get_moulin_overlay(config, figure_spec)
        plot_map(
            data,
            x,
            y,
            figure_spec,
            publication_dir,
            formats,
            dpi,
            moulin_overlay,
            profile_panel=should_add_profile_panel(model, figure_spec),
            regular_conceptual_layout=is_regular_conceptual_model(model),
            flow_capture_layout=model == PROFILE_PANEL_MODEL,
        )

    print(f"Wrote publication figures to {publication_dir}")


def write_time_panel_figures(model, formats, panel_count, dpi):
    model_dir = Path("models") / model
    config_path = model_dir / "config.yaml"
    if not config_path.is_file():
        raise FileNotFoundError(f"Missing model config: {config_path}")

    publication_dir = model_dir / "output" / "publication_time"
    publication_dir.mkdir(parents=True, exist_ok=True)

    with config_path.open("r") as f:
        config = yaml.safe_load(f)

    grid = config["grid"]
    output_path = model_dir / "output" / "outputfile.nc"
    if not output_path.is_file():
        raise FileNotFoundError(f"Missing model output: {output_path}")

    output = xr.open_dataset(output_path)
    time_indices = get_time_panel_indices(output, panel_count)
    x = np.arange(int(grid["Lx"] / grid["dx"] + 1)) * grid["dx"]
    y = np.arange(int(grid["Ly"] / grid["dy"] + 1)) * grid["dy"]
    for base_figure_spec in FIGURES:
        figure_spec = get_model_figure_spec(model, base_figure_spec)
        if figure_spec.get("variable") not in TIME_PANEL_VARIABLES:
            continue
        for old_file in publication_dir.glob(f"{figure_spec['name']}_t*.png"):
            old_file.unlink()
        for old_file in publication_dir.glob(f"{figure_spec['name']}_t*.pdf"):
            old_file.unlink()

    for base_figure_spec in FIGURES:
        figure_spec = get_model_figure_spec(model, base_figure_spec)
        if figure_spec.get("variable") not in TIME_PANEL_VARIABLES:
            continue
        for time_index in time_indices:
            data = get_plot_array(output, figure_spec["variable"], time_index)
            time_label = get_time_output_label(output, time_index)
            output_name = f"{figure_spec['name']}_t{time_label:05d}"
            moulin_overlay = get_moulin_overlay(config, figure_spec)
            plot_map(
                data,
                x,
                y,
                figure_spec,
                publication_dir,
                formats,
                dpi,
                moulin_overlay,
                output_name=output_name,
                profile_panel=should_add_profile_panel(model, figure_spec),
                regular_conceptual_layout=is_regular_conceptual_model(model),
                flow_capture_layout=model == PROFILE_PANEL_MODEL,
            )

    print(f"Wrote time-panel publication figures to {publication_dir}")


def main():
    args = parse_args()
    formats = args.formats or ["png", "pdf"]

    for model in get_selected_models(args):
        write_publication_figures(model, formats, args.time_index, args.dpi)
        if args.time_panel is not None:
            write_time_panel_figures(model, formats, args.time_panel, args.dpi)


if __name__ == "__main__":
    main()
