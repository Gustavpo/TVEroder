import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import xarray as xr
import yaml

from freezeModelBaselines import (
    ARRAY_DIR,
    FLOW_CAPTURE_MODEL,
    FLOW_CAPTURE_PROFILE_Y_KM,
    FLOW_CAPTURE_STEPS,
    PHYSICS_MODELS,
    PROFILE_DIR,
    REGRESSION_VARIABLES,
    SHORT_CONCEPT_MODELS,
    SUMMARY_DIR,
    config_sha256,
    nearest_row,
    output_path,
    selected_time_indices,
    summary_for_model,
)


REPO_ROOT = Path(__file__).resolve().parents[1]
RTOL = 1.0e-10
ATOL = 1.0e-12


def run_command(args, cwd=REPO_ROOT):
    env = os.environ.copy()
    env["PYTHON_BIN"] = sys.executable
    return subprocess.run(args, cwd=cwd, check=True, text=True, capture_output=True, env=env)


def copy_model(source_model, target_model):
    source_dir = REPO_ROOT / "models" / source_model
    target_dir = REPO_ROOT / "models" / target_model
    if target_dir.exists():
        shutil.rmtree(target_dir)

    def ignore_generated(dirname, names):
        ignored = set()
        if Path(dirname) == source_dir:
            ignored.update({"input", "output", "output_allow_aggradation", "output_2"})
            ignored.update(name for name in names if name.startswith("my_figure_"))
        return ignored

    shutil.copytree(source_dir, target_dir, ignore=ignore_generated)
    config_path = target_dir / "config.yaml"
    with config_path.open("r") as f:
        config = yaml.safe_load(f)
    config["numerics"]["diagnostics"] = False
    config["numerics"]["inspect"] = False
    with config_path.open("w") as f:
        yaml.safe_dump(config, f, sort_keys=False)
    return target_dir


def run_model_for_regression(source_model):
    target_model = f"_test_regression_{source_model}"
    target_dir = copy_model(source_model, target_model)
    try:
        run_command([sys.executable, "makeInputgrids.py", "--model", target_model])
        run_command([sys.executable, "makeMeltwater.py"], cwd=target_dir)
        run_command([sys.executable, "runmodel.py", "--model", target_model])
        yield target_model, target_dir / "output" / "outputfile.nc"
    finally:
        if target_dir.exists():
            shutil.rmtree(target_dir)


def load_baseline_summary(model):
    with (SUMMARY_DIR / f"{model}.json").open("r") as f:
        return json.load(f)


def assert_stats_close(actual, expected):
    for key, expected_value in expected.items():
        actual_value = actual[key]
        if expected_value is None:
            assert actual_value is None
        elif isinstance(expected_value, int):
            assert actual_value == expected_value
        else:
            assert actual_value == pytest.approx(expected_value, rel=RTOL, abs=ATOL)


def compare_summary_to_baseline(source_model, regression_model):
    actual = summary_for_model(regression_model, source_model)
    expected = load_baseline_summary(source_model)

    assert actual["dims"] == expected["dims"]
    assert config_sha256(source_model) == expected["config_sha256"]
    if "model_steps" in expected:
        assert actual["model_steps"] == expected["model_steps"]

    for variable, expected_stats in expected["variables"].items():
        actual_stats = actual["variables"][variable]
        if "count" in expected_stats:
            assert_stats_close(actual_stats, expected_stats)
        else:
            for step_key, step_stats in expected_stats.items():
                assert_stats_close(actual_stats[step_key], step_stats)


def compare_arrays_to_baseline(source_model, output_file):
    with np.load(ARRAY_DIR / f"{source_model}.npz") as expected_arrays, xr.open_dataset(output_file) as output:
        if "model_step" in output:
            for index in selected_time_indices(output, FLOW_CAPTURE_STEPS):
                step = int(output["model_step"].isel(time=index).values)
                for variable in REGRESSION_VARIABLES:
                    key = f"{variable}__step_{step:05d}"
                    np.testing.assert_allclose(
                        output[variable].isel(time=index).values,
                        expected_arrays[key],
                        rtol=RTOL,
                        atol=ATOL,
                    )
        else:
            for variable in REGRESSION_VARIABLES:
                np.testing.assert_allclose(
                    output[variable].values,
                    expected_arrays[variable],
                    rtol=RTOL,
                    atol=ATOL,
                )


def read_profile_csv(path):
    rows = []
    with path.open("r", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)
    return rows


def compare_flow_capture_profiles(output_file):
    with xr.open_dataset(output_file) as output:
        x = output["x"].values
        y = output["y"].values
        time_indices = selected_time_indices(output, FLOW_CAPTURE_STEPS)
        for variable in ("subglacial_discharge", "net_change", "erosion_depth"):
            expected_rows = read_profile_csv(
                PROFILE_DIR / f"{FLOW_CAPTURE_MODEL}_{variable}_profiles.csv"
            )
            actual_values = []
            for index in time_indices:
                step = int(output["model_step"].isel(time=index).values)
                data = output[variable].isel(time=index).values
                for target_y in FLOW_CAPTURE_PROFILE_Y_KM:
                    row = nearest_row(y, target_y)
                    for x_value, value in zip(x, data[row, :]):
                        actual_values.append((step, target_y, float(x_value), float(value)))

            assert len(actual_values) == len(expected_rows)
            for actual, expected in zip(actual_values, expected_rows):
                assert actual[0] == int(expected["model_step"])
                assert actual[1] == pytest.approx(float(expected["y_km"]))
                assert actual[2] == pytest.approx(float(expected["x_m"]))
                assert actual[3] == pytest.approx(float(expected[variable]), rel=RTOL, abs=ATOL)


@pytest.mark.parametrize("model", PHYSICS_MODELS + SHORT_CONCEPT_MODELS)
def test_frozen_short_model_outputs_match_baselines(model):
    for regression_model, output_file in run_model_for_regression(model):
        compare_summary_to_baseline(model, regression_model)
        compare_arrays_to_baseline(model, output_file)


@pytest.mark.slow
def test_frozen_flow_capture_output_matches_baselines():
    for regression_model, output_file in run_model_for_regression(FLOW_CAPTURE_MODEL):
        compare_summary_to_baseline(FLOW_CAPTURE_MODEL, regression_model)
        compare_arrays_to_baseline(FLOW_CAPTURE_MODEL, output_file)
        compare_flow_capture_profiles(output_file)
