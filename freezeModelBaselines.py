#!/usr/bin/env python
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import xarray as xr


PHYSICS_MODELS = [
    "physics_concentration_high",
    "physics_concentration_low",
    "physics_deposition_allow_aggradation",
    "physics_deposition_cap_initial_bed",
    "physics_deposition_zero",
    "physics_grain_coarse",
    "physics_grain_fine",
    "physics_unconstrained",
    "physics_width_narrow",
    "physics_width_wide",
]

SHORT_CONCEPT_MODELS = [
    "concept_distributed_melt_flat",
    "concept_multiple_moulins_d8",
    "concept_multiple_moulins_multiflow",
    "concept_multiple_moulins_multiflow_rough_bed",
    "concept_single_moulin_flat",
    "concept_single_moulin_rough_bed",
]

FLOW_CAPTURE_MODEL = "concept_flow_capture_time_evolution"
FLOW_CAPTURE_STEPS = [0, 8400, 14200, 19999]
FLOW_CAPTURE_PROFILE_Y_KM = [15.0, 25.0, 35.0]

REGRESSION_VARIABLES = [
    "erosion_rate",
    "deposition_rate",
    "net_change",
    "erosion_depth",
    "subglacial_discharge",
    "slope",
    "width",
]

BASELINE_ROOT = Path("tests") / "baselines"
SUMMARY_DIR = BASELINE_ROOT / "model_outputs"
ARRAY_DIR = BASELINE_ROOT / "arrays"
PROFILE_DIR = BASELINE_ROOT / "profiles"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Freeze compact regression baselines from current model outputs."
    )
    parser.add_argument(
        "--model",
        action="append",
        help="Model name to freeze. May be supplied more than once.",
    )
    parser.add_argument(
        "--group",
        action="append",
        choices=("physics", "conceptual", "flow_capture", "all"),
        help="Model group to freeze. May be supplied more than once.",
    )
    return parser.parse_args()


def get_models(groups, explicit_models):
    models = []
    for group in groups or ["all"]:
        if group == "all":
            candidates = PHYSICS_MODELS + SHORT_CONCEPT_MODELS + [FLOW_CAPTURE_MODEL]
        elif group == "physics":
            candidates = PHYSICS_MODELS
        elif group == "conceptual":
            candidates = SHORT_CONCEPT_MODELS
        else:
            candidates = [FLOW_CAPTURE_MODEL]
        for model in candidates:
            if model not in models:
                models.append(model)

    for model in explicit_models or []:
        if model not in models:
            models.append(model)
    return models


def model_dir(model):
    return Path("models") / model


def config_path(model):
    return model_dir(model) / "config.yaml"


def output_path(model):
    return model_dir(model) / "output" / "outputfile.nc"


def config_sha256(model):
    return hashlib.sha256(config_path(model).read_bytes()).hexdigest()


def array_stats(values):
    data = np.asarray(values, dtype=float)
    finite = data[np.isfinite(data)]
    if finite.size == 0:
        return {
            "count": int(data.size),
            "finite_count": 0,
            "min": None,
            "max": None,
            "mean": None,
            "sum": None,
            "l2_norm": None,
            "positive_count": 0,
            "negative_count": 0,
            "zero_count": 0,
        }

    return {
        "count": int(data.size),
        "finite_count": int(finite.size),
        "min": float(np.nanmin(finite)),
        "max": float(np.nanmax(finite)),
        "mean": float(np.nanmean(finite)),
        "sum": float(np.nansum(finite)),
        "l2_norm": float(np.linalg.norm(finite)),
        "positive_count": int(np.sum(finite > 0)),
        "negative_count": int(np.sum(finite < 0)),
        "zero_count": int(np.sum(finite == 0)),
    }


def selected_time_indices(output, selected_steps):
    if "model_step" not in output:
        return []
    steps = output["model_step"].values.astype(int)
    indices = []
    for step in selected_steps:
        matches = np.flatnonzero(steps == step)
        if matches.size == 0:
            raise ValueError(f"Missing model_step {step}")
        indices.append(int(matches[0]))
    return indices


def variable_values(output, variable, time_index=None):
    data = output[variable]
    if time_index is not None and "time" in data.dims:
        data = data.isel(time=time_index)
    return data.values


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as f:
        json.dump(data, f, indent=2, sort_keys=True)
        f.write("\n")


def summary_for_model(model, baseline_model=None):
    baseline_model = baseline_model or model
    with xr.open_dataset(output_path(model)) as output:
        summary = {
            "model": model,
            "config_sha256": config_sha256(baseline_model),
            "dims": {dim: int(size) for dim, size in output.sizes.items()},
            "variables": {},
        }
        if "model_step" in output:
            summary["model_steps"] = [int(step) for step in output["model_step"].values]

        time_indices = selected_time_indices(output, FLOW_CAPTURE_STEPS) if baseline_model == FLOW_CAPTURE_MODEL else []
        for variable in REGRESSION_VARIABLES:
            if variable not in output:
                continue
            data = output[variable]
            if "time" in data.dims and time_indices:
                summary["variables"][variable] = {
                    f"step_{int(output['model_step'].isel(time=index).values):05d}": array_stats(
                        data.isel(time=index).values
                    )
                    for index in time_indices
                }
            else:
                summary["variables"][variable] = array_stats(data.values)
        return summary


def write_arrays(model):
    ARRAY_DIR.mkdir(parents=True, exist_ok=True)
    arrays = {}
    with xr.open_dataset(output_path(model)) as output:
        if model == FLOW_CAPTURE_MODEL:
            for index in selected_time_indices(output, FLOW_CAPTURE_STEPS):
                step = int(output["model_step"].isel(time=index).values)
                for variable in REGRESSION_VARIABLES:
                    arrays[f"{variable}__step_{step:05d}"] = variable_values(output, variable, index)
        else:
            for variable in REGRESSION_VARIABLES:
                arrays[variable] = variable_values(output, variable)

    np.savez_compressed(ARRAY_DIR / f"{model}.npz", **arrays)


def nearest_row(y_values, target_y_km):
    y_km = np.asarray(y_values) / 1000.0
    return int(np.argmin(np.abs(y_km - target_y_km)))


def write_flow_capture_profiles():
    PROFILE_DIR.mkdir(parents=True, exist_ok=True)
    with xr.open_dataset(output_path(FLOW_CAPTURE_MODEL)) as output:
        x = output["x"].values
        y = output["y"].values
        time_indices = selected_time_indices(output, FLOW_CAPTURE_STEPS)
        for variable in ("subglacial_discharge", "net_change", "erosion_depth"):
            profile_path = PROFILE_DIR / f"{FLOW_CAPTURE_MODEL}_{variable}_profiles.csv"
            with profile_path.open("w", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(["model_step", "y_km", "x_m", variable])
                for index in time_indices:
                    step = int(output["model_step"].isel(time=index).values)
                    data = output[variable].isel(time=index).values
                    for target_y in FLOW_CAPTURE_PROFILE_Y_KM:
                        row = nearest_row(y, target_y)
                        for x_value, value in zip(x, data[row, :]):
                            writer.writerow([step, target_y, float(x_value), float(value)])


def freeze_model(model):
    if not output_path(model).is_file():
        raise FileNotFoundError(f"Missing model output: {output_path(model)}")
    write_json(SUMMARY_DIR / f"{model}.json", summary_for_model(model))
    write_arrays(model)
    if model == FLOW_CAPTURE_MODEL:
        write_flow_capture_profiles()


def main():
    args = parse_args()
    models = get_models(args.group, args.model)
    for model in models:
        freeze_model(model)
        print(f"froze {model}")
    print(f"Wrote baselines under {BASELINE_ROOT}")


if __name__ == "__main__":
    main()
