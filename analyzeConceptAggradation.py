#!/usr/bin/env python
import argparse
import csv
import os
from pathlib import Path

matplotlib_config_dir = Path("/tmp") / "tveroder_matplotlib"
matplotlib_config_dir.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(matplotlib_config_dir))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from makePublicationFigures import format_power_of_ten_tick


DEFAULT_MODELS = [
    "concept_distributed_melt_flat",
    "concept_multiple_moulins_d8",
    "concept_multiple_moulins_multiflow",
    "concept_multiple_moulins_multiflow_rough_bed",
    "concept_single_moulin_flat",
    "concept_single_moulin_rough_bed",
]


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Collect short conceptual model outputs and plot signed net change "
            "against hydraulic slope and channel width."
        )
    )
    parser.add_argument(
        "--model",
        action="append",
        help="Conceptual model name. May be supplied more than once.",
    )
    parser.add_argument(
        "--output-folder",
        default="output_allow_aggradation",
        help="Output folder to read below each model directory.",
    )
    parser.add_argument(
        "--analysis-dir",
        default="analysis/concept_allow_aggradation",
        help="Directory where analysis figures and CSV summaries are written.",
    )
    parser.add_argument(
        "--format",
        action="append",
        choices=("png", "pdf"),
        dest="formats",
        help="Output format. May be supplied more than once. Defaults to png and pdf.",
    )
    parser.add_argument(
        "--max-points-per-model",
        type=int,
        default=0,
        help="Maximum scatter points plotted per model after filtering. Use 0 for all points.",
    )
    parser.add_argument("--seed", type=int, default=3, help="Random seed for point subsampling.")
    parser.add_argument("--dpi", type=int, default=600, help="PNG resolution.")
    return parser.parse_args()


def read_model_points(model, output_folder):
    output_path = Path("models") / model / output_folder / "outputfile.nc"
    if not output_path.is_file():
        raise FileNotFoundError(f"Missing model output: {output_path}")

    with xr.open_dataset(output_path) as ds:
        net_change = ds["net_change"].values
        slope = ds["slope"].values
        width = ds["width"].values
        discharge = ds["subglacial_discharge"].values

    mask = (
        np.isfinite(net_change)
        & np.isfinite(slope)
        & np.isfinite(width)
        & np.isfinite(discharge)
        & (discharge > 0)
        & (slope > 0)
        & (width > 0)
        & (net_change != 0)
    )

    return {
        "model": model,
        "filtered_points": int(np.sum(mask)),
        "net_change": net_change[mask],
        "slope": slope[mask],
        "width": width[mask],
        "discharge": discharge[mask],
    }


def subsample(points, max_points, rng):
    count = points["net_change"].size
    if max_points <= 0 or count <= max_points:
        return points

    indices = rng.choice(count, size=max_points, replace=False)
    sampled = {"model": points["model"]}
    sampled["filtered_points"] = points["filtered_points"]
    for key in ("net_change", "slope", "width", "discharge"):
        sampled[key] = points[key][indices]
    return sampled


def signed_log_ylim(point_sets):
    values = np.concatenate([np.abs(points["net_change"]) for points in point_sets])
    values = values[np.isfinite(values) & (values > 0)]
    if values.size == 0:
        return -1.0, 1.0
    limit = 10 ** np.ceil(np.log10(np.nanmax(values)))
    return -limit, limit


def write_summary(point_sets, output_path):
    with output_path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "model",
                "active_points",
                "plotted_points",
                "negative_net_change_points",
                "positive_net_change_points",
                "min_net_change_m_per_s",
                "max_net_change_m_per_s",
                "median_negative_slope",
                "median_positive_slope",
                "median_negative_width_m",
                "median_positive_width_m",
            ]
        )
        for points in point_sets:
            net = points["net_change"]
            negative = net < 0
            positive = net > 0
            writer.writerow(
                [
                    points["model"],
                    points["filtered_points"],
                    net.size,
                    int(np.sum(negative)),
                    int(np.sum(positive)),
                    np.nanmin(net),
                    np.nanmax(net),
                    np.nanmedian(points["slope"][negative]) if np.any(negative) else "",
                    np.nanmedian(points["slope"][positive]) if np.any(positive) else "",
                    np.nanmedian(points["width"][negative]) if np.any(negative) else "",
                    np.nanmedian(points["width"][positive]) if np.any(positive) else "",
                ]
            )


def plot_control(point_sets, x_key, x_label, output_dir, formats, dpi):
    colors = plt.cm.tab10(np.linspace(0, 1, len(point_sets)))
    fig, ax = plt.subplots(figsize=(5.2, 4.2))

    for color, points in zip(colors, point_sets):
        ax.scatter(
            points[x_key],
            points["net_change"],
            s=2.0,
            alpha=0.08,
            color=color,
            linewidths=0,
            rasterized=True,
            label=points["model"].replace("concept_", ""),
        )

    ax.axhline(0.0, color="black", linewidth=0.7)
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1.0e-8)
    ax.set_ylim(*signed_log_ylim(point_sets))
    ax.yaxis.set_major_formatter(lambda value, pos: format_power_of_ten_tick(value, pos))
    ax.set_xlabel(x_label)
    ax.set_ylabel("Grid-applied net erosion (m s$^{-1}$)")
    ax.grid(True, color="#d0d0d0", linewidth=0.45)
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        frameon=False,
        fontsize=7,
        markerscale=3,
    )
    fig.subplots_adjust(left=0.16, right=0.68, bottom=0.14, top=0.96)

    stem = f"net_change_vs_{x_key}"
    for fmt in formats:
        kwargs = {"dpi": dpi} if fmt == "png" else {}
        fig.savefig(output_dir / f"{stem}.{fmt}", **kwargs)
    plt.close(fig)


def main():
    args = parse_args()
    models = args.model or DEFAULT_MODELS
    formats = args.formats or ["png", "pdf"]
    output_dir = Path(args.analysis_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    point_sets = [
        subsample(read_model_points(model, args.output_folder), args.max_points_per_model, rng)
        for model in models
    ]

    write_summary(point_sets, output_dir / "net_change_control_summary.csv")
    plot_control(point_sets, "slope", "Hydraulic slope (-)", output_dir, formats, args.dpi)
    plot_control(point_sets, "width", "Channel width (m)", output_dir, formats, args.dpi)
    print(f"Wrote aggradation analysis to {output_dir}")


if __name__ == "__main__":
    main()
