import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import xarray as xr
import yaml


REPO_ROOT = Path(__file__).resolve().parents[1]
TEMPLATE_DIR = REPO_ROOT / "models" / "template"
EXPERIMENT1_DIR = REPO_ROOT / "models" / "experiment1"
FIXTURE_MODELS_DIR = REPO_ROOT / "tests" / "fixtures" / "models"
WIDE_CHANNEL_FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures" / "models" / "wide_channel"
ZERO_DISCHARGE_FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures" / "models" / "zero_discharge"
WIDTH_LIMITED_FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures" / "models" / "width_limited"


def run_command(args, cwd=REPO_ROOT, env=None):
    command_env = os.environ.copy()
    if env:
        command_env.update(env)
    return subprocess.run(
        args,
        cwd=cwd,
        check=True,
        text=True,
        capture_output=True,
        env=command_env,
    )


def copy_model_fixture(source_dir, model_name, config_overrides=None):
    model_dir = REPO_ROOT / "models" / model_name
    if model_dir.exists():
        shutil.rmtree(model_dir)

    def ignore_generated(dirname, names):
        ignored = set()
        if Path(dirname) == source_dir:
            ignored.update({"input", "output"})
            ignored.update(name for name in names if name.startswith("my_figure_"))
        return ignored

    shutil.copytree(source_dir, model_dir, ignore=ignore_generated)

    config_path = model_dir / "config.yaml"
    with config_path.open("r") as f:
        config = yaml.safe_load(f)

    config["numerics"]["diagnostics"] = False
    config["numerics"]["print_all_time_steps"] = False
    config["numerics"]["inspect"] = False
    if config_overrides:
        for section, values in config_overrides.items():
            config.setdefault(section, {}).update(values)

    with config_path.open("w") as f:
        yaml.safe_dump(config, f, sort_keys=False)

    return model_dir


def run_model_workflow(source_dir, model_name, config_overrides=None):
    model_dir = copy_model_fixture(source_dir, model_name, config_overrides)
    try:
        run_command([sys.executable, "makeInputgrids.py", "--model", model_name])
        run_command([sys.executable, "makeMeltwater.py"], cwd=model_dir)
        run_command([sys.executable, "runmodel.py", "--model", model_name])
        yield model_dir, model_dir / "output" / "outputfile.nc"
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


@pytest.fixture
def template_output_path():
    yield from run_model_workflow(TEMPLATE_DIR, "_test_smoke_template")


@pytest.fixture
def wide_channel_output_path():
    yield from run_model_workflow(WIDE_CHANNEL_FIXTURE_DIR, "_test_wide_channel")


@pytest.fixture
def zero_discharge_output_path():
    yield from run_model_workflow(ZERO_DISCHARGE_FIXTURE_DIR, "_test_zero_discharge")


@pytest.fixture
def width_limited_output_path():
    yield from run_model_workflow(WIDTH_LIMITED_FIXTURE_DIR, "_test_width_limited")


def get_nested(config, path):
    value = config
    for key in path:
        value = value[key]
    return value


def test_model_configs_match_required_contract():
    required_paths = {
        ("grid", "dx"),
        ("grid", "dy"),
        ("grid", "Lx"),
        ("grid", "Ly"),
        ("grid", "topo_type"),
        ("TunnelEroder", "K1"),
        ("TunnelEroder", "K2"),
        ("TunnelEroder", "D15"),
        ("TunnelEroder", "rho_s"),
        ("TunnelEroder", "f_cc"),
        ("TunnelEroder", "k"),
        ("TunnelEroder", "c_bar"),
        ("TunnelEroder", "Wmax"),
        ("TunnelEroder", "L_conc"),
        ("TunnelEroder", "poro"),
        ("TunnelEroder", "FlowRouter"),
        ("meltwater", "bmr"),
        ("meltwater", "smr"),
        ("meltwater", "FlowRouter"),
        ("numerics", "runtime"),
        ("numerics", "timestep"),
        ("numerics", "print_all_time_steps"),
        ("numerics", "diagnostics"),
        ("numerics", "inspect"),
        ("paths", "input_discharge"),
        ("paths", "input_topography"),
        ("paths", "input_icethickness"),
        ("paths", "input_bmeltrate"),
        ("paths", "Input_smeltrate"),
        ("paths", "input_D15"),
        ("paths", "output_folder"),
    }
    config_paths = [
        TEMPLATE_DIR / "config.yaml",
        EXPERIMENT1_DIR / "config.yaml",
    ]
    config_paths.extend(sorted(FIXTURE_MODELS_DIR.glob("*/config.yaml")))

    for config_path in config_paths:
        with config_path.open("r") as f:
            config = yaml.safe_load(f)

        missing = []
        for path in required_paths:
            try:
                get_nested(config, path)
            except KeyError:
                missing.append(".".join(path))
        assert not missing, f"{config_path} missing required keys: {missing}"

        if config["grid"]["topo_type"] == "gaussian":
            assert "mean" in config["grid"]
            assert "stdev" in config["grid"]


def test_template_workflow_writes_expected_output(template_output_path):
    _, template_output_path = template_output_path
    assert template_output_path.exists()

    ds = xr.open_dataset(template_output_path)
    expected_variables = {
        "erosion_rate",
        "deposition_rate",
        "net_change",
        "erosion_depth",
        "subglacial_discharge",
        "slope",
        "width",
    }
    assert expected_variables.issubset(ds.data_vars)

    for variable in expected_variables:
        assert ds[variable].dims == ("y", "x")
        assert np.any(np.isfinite(ds[variable].values))


def test_runmodel_sh_no_inspect_overrides_config():
    model_name = "_test_script_template"
    model_dir = copy_model_fixture(
        TEMPLATE_DIR,
        model_name,
        {"numerics": {"inspect": True, "diagnostics": False}},
    )
    try:
        run_command(
            ["./runmodel.sh", "--model", model_name, "--no-inspect"],
            env={"PYTHON_BIN": sys.executable},
        )

        output_path = model_dir / "output" / "outputfile.nc"
        assert output_path.exists()
        with xr.open_dataset(output_path) as ds:
            assert "net_change" in ds

        assert not (model_dir / "my_figure_1.png").exists()
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


def test_runmodel_sh_inspects_all_timestep_output():
    model_name = "_test_inspect_template"
    runtime = 2
    model_dir = copy_model_fixture(
        TEMPLATE_DIR,
        model_name,
        {
            "numerics": {
                "runtime": runtime,
                "print_all_time_steps": True,
                "diagnostics": False,
                "inspect": True,
            }
        },
    )
    try:
        run_command(
            ["./runmodel.sh", "--model", model_name],
            env={"PYTHON_BIN": sys.executable},
        )

        output_path = model_dir / "output" / "outputfile.nc"
        assert output_path.exists()
        with xr.open_dataset(output_path) as ds:
            assert ds.sizes["time"] == runtime

        inspection_dir = model_dir / "output" / "inspection"
        expected_figures = {
            "input_overview.png",
            "output_maps.png",
            "slope_response.png",
        }
        for figure in expected_figures:
            assert (inspection_dir / figure).exists()

        for figure in {
            "my_figure_1.png",
            "my_figure_2.png",
            "my_figure_3.png",
            "my_figure_4.png",
        }:
            assert not (model_dir / figure).exists()
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


@pytest.mark.parametrize(
    ("print_all_time_steps", "expected_dims"),
    [
        (False, ("y", "x")),
        (True, ("time", "y", "x")),
    ],
)
def test_template_output_shapes(print_all_time_steps, expected_dims):
    runtime = 2
    output = run_model_workflow(
        TEMPLATE_DIR,
        f"_test_output_shape_{str(print_all_time_steps).lower()}",
        {
            "numerics": {
                "print_all_time_steps": print_all_time_steps,
                "runtime": runtime,
            }
        },
    )

    for _, output_path in output:
        ds = xr.open_dataset(output_path)
        expected_variables = {
            "erosion_rate",
            "deposition_rate",
            "net_change",
            "erosion_depth",
            "subglacial_discharge",
            "slope",
            "width",
        }

        for variable in expected_variables:
            assert ds[variable].dims == expected_dims

        if print_all_time_steps:
            assert ds.sizes["time"] == runtime


def test_wide_channel_fixture_exercises_grid_redistribution(wide_channel_output_path):
    model_dir, output_path = wide_channel_output_path
    with (model_dir / "config.yaml").open("r") as f:
        config = yaml.safe_load(f)

    dx = config["grid"]["dx"]
    ds = xr.open_dataset(output_path)

    discharge = ds["subglacial_discharge"].values
    width = ds["width"].values
    net_change = ds["net_change"].values

    active = discharge > 0
    assert np.any(active)
    assert np.nanmax(width[active]) > dx

    spillover = (discharge == 0) & (net_change > 0)
    assert np.any(spillover)
    assert np.all(np.isfinite(net_change))
    assert np.nanmax(net_change) > 0

    positive_levels = np.unique(np.round(net_change[net_change > 0], 12))
    assert len(positive_levels) > 1


def test_zero_discharge_fixture_is_non_eroding(zero_discharge_output_path):
    _, output_path = zero_discharge_output_path
    ds = xr.open_dataset(output_path)

    zero_variables = {
        "erosion_rate",
        "deposition_rate",
        "net_change",
        "erosion_depth",
        "subglacial_discharge",
    }

    for variable in zero_variables:
        values = ds[variable].values
        assert np.all(np.isfinite(values))
        assert np.allclose(values, 0.0)


def test_width_limited_fixture_respects_wmax(width_limited_output_path):
    model_dir, output_path = width_limited_output_path
    with (model_dir / "config.yaml").open("r") as f:
        config = yaml.safe_load(f)

    wmax = config["TunnelEroder"]["Wmax"]
    ds = xr.open_dataset(output_path)

    discharge = ds["subglacial_discharge"].values
    width = ds["width"].values
    active = discharge > 0

    assert np.any(active)
    assert np.nanmax(width[active]) <= wmax
    assert np.isclose(np.nanmax(width[active]), wmax)


def total_positive_net_change(output_path):
    with xr.open_dataset(output_path) as ds:
        net_change = ds["net_change"].values
    return np.sum(net_change[net_change > 0])


def test_sediment_cap_uses_configured_concentration_parameters():
    for _, baseline_path in run_model_workflow(WIDE_CHANNEL_FIXTURE_DIR, "_test_cap_baseline"):
        baseline_total = total_positive_net_change(baseline_path)

    for _, lower_c_bar_path in run_model_workflow(
        WIDE_CHANNEL_FIXTURE_DIR,
        "_test_cap_lower_c_bar",
        {"TunnelEroder": {"c_bar": 0.005}},
    ):
        lower_c_bar_total = total_positive_net_change(lower_c_bar_path)

    for _, higher_l_conc_path in run_model_workflow(
        WIDE_CHANNEL_FIXTURE_DIR,
        "_test_cap_higher_l_conc",
        {"TunnelEroder": {"L_conc": 2000.0}},
    ):
        higher_l_conc_total = total_positive_net_change(higher_l_conc_path)

    assert baseline_total > 0
    assert lower_c_bar_total < baseline_total
    assert higher_l_conc_total < baseline_total
