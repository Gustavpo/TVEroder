import importlib.util
import os
import shutil
import subprocess
import sys
from contextlib import ExitStack, closing
from pathlib import Path

import numpy as np
import pytest
import xarray as xr
import yaml
import fastscapelib as fs

import matplotlib
from matplotlib.colors import BoundaryNorm, LogNorm

import makePublicationFigures
from makePublicationFigures import (
    FIGURES,
    MAX_LOG_DECADES,
    DEPOSITION_COMPARISON_MODELS,
    apply_output_data_style,
    get_deposition_comparison_signed_limits,
    get_moulin_overlay,
    get_model_figure_spec,
    get_norm,
    get_plot_style,
    get_time_output_label,
    get_time_panel_indices,
    format_power_of_ten_tick,
    get_profile_rows,
    is_regular_conceptual_model,
    should_add_profile_panel,
)
from src.TVEroder import (
    accumulate_cell_contributions,
    apply_bed_change,
    build_flow_routing_grid,
    combine_grid_changes,
    getHydraulicPotential,
    getSubglacialMeltwater,
)
from src.model_io import (
    SECONDS_PER_YEAR,
    grid_geometry_from_dataarray,
    load_netcdf_melt_rate,
    melt_rate_to_metres_per_second,
)
from src.utilityFunctions import getIcethickness, getTopography


REPO_ROOT = Path(__file__).resolve().parents[1]
TEMPLATE_DIR = REPO_ROOT / "models" / "template"
MODELS_DIR = REPO_ROOT / "models"
FIXTURE_MODELS_DIR = REPO_ROOT / "tests" / "fixtures" / "models"
WIDE_CHANNEL_FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures" / "models" / "wide_channel"
ZERO_DISCHARGE_FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures" / "models" / "zero_discharge"
WIDTH_LIMITED_FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures" / "models" / "width_limited"
KANGERLUSSUAQ_DIR = MODELS_DIR / "kangerlussuaq"
GEUS_PREPARATION_SPEC = importlib.util.spec_from_file_location(
    "prepareGeusBasalMelt",
    KANGERLUSSUAQ_DIR / "prepareGeusBasalMelt.py",
)
GEUS_PREPARATION = importlib.util.module_from_spec(GEUS_PREPARATION_SPEC)
GEUS_PREPARATION_SPEC.loader.exec_module(GEUS_PREPARATION)
DEPOSITION_MODEL_DIRS = {
    "zero_deposition": MODELS_DIR / "physics_deposition_zero",
    "cap_initial_bed": MODELS_DIR / "physics_deposition_cap_initial_bed",
    "allow_aggradation": MODELS_DIR / "physics_deposition_allow_aggradation",
}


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


@pytest.fixture(scope="module")
def deposition_output_paths():
    with ExitStack() as runs:
        output_paths = {}
        for mode, source_dir in DEPOSITION_MODEL_DIRS.items():
            workflow = runs.enter_context(
                closing(run_model_workflow(source_dir, f"_test_deposition_behavior_{mode}"))
            )
            _, output_paths[mode] = next(workflow)
        yield output_paths


def get_nested(config, path):
    value = config
    for key in path:
        value = value[key]
    return value


def test_model_configs_match_required_contract():
    required_paths = {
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
        ("TunnelEroder", "eta"),
        ("TunnelEroder", "FlowRouter"),
        ("TunnelEroder", "channel_orientation"),
        ("TunnelEroder", "orientation_downstream_cells"),
        ("meltwater", "surface_input_type"),
        ("meltwater", "FlowRouter"),
        ("numerics", "nsteps"),
        ("numerics", "dt"),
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
    config_paths = sorted(
        path
        for path in MODELS_DIR.glob("*/config.yaml")
        if not path.parent.name.startswith("_test_")
    )
    config_paths.extend(sorted(KANGERLUSSUAQ_DIR.glob("config-*.yaml")))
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

        grid = config["grid"]
        input_mode = grid.get("input_mode", "generated")
        if input_mode == "generated":
            for key in ("dx", "dy", "Lx", "Ly", "topo_type", "rho_ice", "rho_mantle"):
                assert key in grid, f"{config_path} missing required grid key: {key}"
            if grid["topo_type"] == "gaussian":
                assert "mean" in grid
                assert "stdev" in grid
        elif input_mode == "netcdf":
            assert "source_file" in grid
            assert grid.get("mask_ice_free_cells") is True
            assert (config_path.parent / grid["source_file"]).is_file()
        else:
            raise AssertionError(f"{config_path} has unsupported grid.input_mode: {input_mode}")

        assert config["TunnelEroder"]["channel_orientation"] in {
            "hydraulic_gradient",
            "routing_path",
        }
        assert config["TunnelEroder"]["orientation_downstream_cells"] >= 1

        surface_input_type = config["meltwater"]["surface_input_type"]
        if surface_input_type == "moulin":
            moulin_required_paths = {
                ("meltwater", "number_of_moulins"),
                ("meltwater", "moulin_position_x"),
                ("meltwater", "moulin_position_y"),
                ("meltwater", "moulin_discharge"),
            }
            missing = []
            for path in moulin_required_paths:
                try:
                    get_nested(config, path)
                except KeyError:
                    missing.append(".".join(path))
            assert not missing, f"{config_path} missing required moulin keys: {missing}"

            number_of_moulins = config["meltwater"]["number_of_moulins"]
            assert len(config["meltwater"]["moulin_position_x"]) == number_of_moulins
            assert len(config["meltwater"]["moulin_position_y"]) == number_of_moulins

            moulin_discharge = config["meltwater"]["moulin_discharge"]
            if isinstance(moulin_discharge, list):
                assert len(moulin_discharge) == number_of_moulins
        elif surface_input_type == "distributed":
            assert "surface_melt_rate" in config["meltwater"]
        elif surface_input_type == "netcdf":
            assert "surface_melt_variable" in config["meltwater"]
        else:
            raise AssertionError(f"{config_path} has unsupported surface_input_type: {surface_input_type}")

        basal_input_type = config["meltwater"].get("basal_input_type", "uniform")
        if basal_input_type == "uniform":
            assert "bmr" in config["meltwater"]
        elif basal_input_type == "netcdf":
            assert "basal_melt_variable" in config["meltwater"]
        else:
            raise AssertionError(
                f"{config_path} has unsupported basal_input_type: {basal_input_type}"
            )

        if surface_input_type == "netcdf" or basal_input_type == "netcdf":
            melt_source = config["meltwater"].get("source_file", grid.get("source_file"))
            assert melt_source is not None
            assert (config_path.parent / melt_source).is_file()

        assert (config_path.parent / "makeMeltwater.py").exists()
        if config["numerics"]["inspect"]:
            assert (config_path.parent / "inspectModel.py").exists()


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


def test_moulin_discharge_scalar_applies_to_each_moulin():
    model_name = "_test_moulin_scalar_discharge"
    model_dir = copy_model_fixture(
        WIDE_CHANNEL_FIXTURE_DIR,
        model_name,
        {
            "meltwater": {
                "number_of_moulins": 3,
                "moulin_position_x": [200, 400, 600],
                "moulin_position_y": [200, 400, 600],
                "moulin_discharge": 5.0,
            }
        },
    )
    try:
        run_command([sys.executable, "makeInputgrids.py", "--model", model_name])
        run_command([sys.executable, "makeMeltwater.py"], cwd=model_dir)

        with (model_dir / "config.yaml").open("r") as f:
            config = yaml.safe_load(f)
        dx = config["grid"]["dx"]
        dy = config["grid"]["dy"]
        smeltrate = xr.open_dataarray(model_dir / "input" / "input_smeltrate.nc").values

        expected_rate = 5.0 / (dx * dy)
        for x, y in zip([200, 400, 600], [200, 400, 600]):
            assert np.isclose(smeltrate[int(y / dy), int(x / dx)], expected_rate)
        assert np.isclose(np.sum(smeltrate) * dx * dy, 15.0)
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


def test_ice_loading_uses_density_ratio_for_final_depression():
    nx = 3
    ny = 4
    dy = 100.0
    Ly = 300.0
    rho_ice = 920.0
    rho_mantle = 3300.0
    topography = np.zeros((ny, nx))

    ice_thickness, loaded_topography = getIcethickness(
        dy,
        Ly,
        nx,
        ny,
        topography,
        rho_ice=rho_ice,
        rho_mantle=rho_mantle,
    )

    active = ice_thickness > 0.0
    depression = -loaded_topography[active]

    assert np.allclose(depression / ice_thickness[active], rho_ice / rho_mantle)


def test_netcdf_geometry_is_imported_without_recomputing_ice_or_topography():
    model_name = "_test_netcdf_geometry"
    model_dir = copy_model_fixture(
        TEMPLATE_DIR,
        model_name,
        {
            "grid": {
                "input_mode": "netcdf",
                "source_file": "data/domain.nc",
                "topography_variable": "bed",
                "ice_thickness_variable": "ice",
                "normalize_coordinates": True,
                "mask_ice_free_cells": True,
            },
            "meltwater": {
                "source_file": "data/domain.nc",
                "surface_input_type": "netcdf",
                "surface_melt_variable": "surface_melt",
                "basal_input_type": "netcdf",
                "basal_melt_variable": "basal_melt",
            },
        },
    )
    try:
        data_dir = model_dir / "data"
        data_dir.mkdir()
        source_x = np.array([1000.0, 1250.0, 1500.0, 1750.0])
        source_y = np.array([-500.0, -250.0, 0.0])
        bed = np.array(
            [
                [-20.0, -10.0, 0.0, 10.0],
                [20.0, 30.0, 40.0, 50.0],
                [60.0, 70.0, 80.0, 90.0],
            ]
        )
        ice = np.array(
            [
                [0.0, 100.0, 120.0, 0.0],
                [0.0, 140.0, 160.0, 0.0],
                [0.0, 0.0, 0.0, 0.0],
            ]
        )
        lon = np.linspace(-51.0, -50.0, bed.size).reshape(bed.shape)
        lat = np.linspace(66.0, 67.0, bed.size).reshape(bed.shape)
        surface_melt = np.full(bed.shape, 2.0e-8)
        basal_melt = np.full(bed.shape, 3.0e-9)
        xr.Dataset(
            {
                "bed": (("y", "x"), bed, {"units": "m"}),
                "ice": (("y", "x"), ice, {"units": "m"}),
                "lon": (("y", "x"), lon, {"units": "degrees_east"}),
                "lat": (("y", "x"), lat, {"units": "degrees_north"}),
                "surface_melt": (("y", "x"), surface_melt, {"units": "m s-1"}),
                "basal_melt": (("y", "x"), basal_melt, {"units": "m/s"}),
            },
            coords={
                "x": ("x", source_x, {"units": "m"}),
                "y": ("y", source_y, {"units": "m"}),
            },
            attrs={"projection": "test projection", "crs_proj4": "+proj=test"},
        ).to_netcdf(data_dir / "domain.nc")

        run_command([sys.executable, "makeInputgrids.py", "--model", model_name])

        imported_bed = xr.open_dataarray(model_dir / "input" / "input_topography.nc")
        imported_ice = xr.open_dataarray(model_dir / "input" / "input_icethickness.nc")
        geometry = grid_geometry_from_dataarray(imported_bed)

        assert np.array_equal(imported_bed.values, bed)
        assert np.array_equal(imported_ice.values, ice)
        assert np.array_equal(imported_bed.coords["x"], [0.0, 250.0, 500.0, 750.0])
        assert np.array_equal(imported_bed.coords["y"], [0.0, 250.0, 500.0])
        assert np.array_equal(imported_bed.coords["source_x"], source_x)
        assert np.array_equal(imported_bed.coords["source_y"], source_y)
        assert np.array_equal(imported_bed.coords["lon"], lon)
        assert np.array_equal(imported_bed.coords["lat"], lat)
        assert imported_bed.attrs["source_projection"] == "test projection"
        assert geometry.dx == 250.0
        assert geometry.dy == 250.0
        assert geometry.Lx == 750.0
        assert geometry.Ly == 500.0

        run_command([sys.executable, "makeMeltwater.py"], cwd=model_dir)
        imported_surface_melt = xr.open_dataarray(
            model_dir / "input" / "input_smeltrate.nc"
        )
        imported_basal_melt = xr.open_dataarray(
            model_dir / "input" / "input_bmeltrate.nc"
        )
        active = ice > 0.0
        assert np.all(imported_surface_melt.values[active] == 2.0e-8)
        assert np.all(imported_surface_melt.values[~active] == 0.0)
        assert np.all(imported_basal_melt.values[active] == 3.0e-9)
        assert np.all(imported_basal_melt.values[~active] == 0.0)
        assert imported_surface_melt.attrs["meltwater_source_variable"] == "surface_melt"
        assert imported_basal_melt.attrs["meltwater_source_variable"] == "basal_melt"

        run_command([sys.executable, "runmodel.py", "--model", model_name])
        with xr.open_dataset(model_dir / "output" / "outputfile.nc") as output:
            inactive = ice == 0.0
            assert np.array_equal(output.coords["source_x"], source_x)
            assert np.array_equal(output.coords["source_y"], source_y)
            assert np.array_equal(output.coords["lon"], lon)
            assert np.array_equal(output.coords["lat"], lat)
            for variable in (
                "erosion_rate",
                "deposition_rate",
                "net_change",
                "erosion_depth",
                "subglacial_discharge",
                "slope",
                "width",
            ):
                assert np.all(np.isfinite(output[variable].values))
                assert np.all(output[variable].values[inactive] == 0.0)
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


def test_ice_mask_routing_excludes_ghost_cells_and_drains_to_margin():
    shape = (7, 7)
    ny, nx = shape
    ice_thickness = np.zeros(shape)
    ice_thickness[1:6, 1:6] = 100.0
    active = ice_thickness > 0.0

    grid = build_flow_routing_grid(
        nx,
        ny,
        nx - 1,
        ny - 1,
        ice_thickness,
        mask_ice_free_cells=True,
    )
    status = grid.nodes_status()
    assert np.all(status[~active] == int(fs.NodeStatus.GHOST))
    assert status[3, 3] == int(fs.NodeStatus.CORE)
    assert status[3, 5] == int(fs.NodeStatus.FIXED_VALUE)

    row, col = np.indices(shape)
    hydraulic_head = 20.0 - col + 0.01 * row
    phi = hydraulic_head * 1000.0 * 9.81
    meltwater = np.zeros(shape)
    meltwater[3, 3] = 1.0
    _, discharge = getSubglacialMeltwater(
        nx,
        ny,
        nx - 1,
        ny - 1,
        0.0,
        meltwater,
        ice_thickness,
        phi,
        "single",
        mask_ice_free_cells=True,
    )

    active_margin = active & (status == int(fs.NodeStatus.FIXED_VALUE))
    assert np.all(discharge[~active] == 0.0)
    assert discharge[3, 3] == 1.0
    assert np.sum(discharge[active_margin]) == 1.0


def test_two_trough_topography_creates_diverging_bed_lows():
    dx = dy = 100.0
    nx = 121
    ny = 401
    config = {
        "trough_center_x": 6000.0,
        "trough_start_y": 5000.0,
        "trough_depth_1": 8.0,
        "trough_depth_2": 7.0,
        "trough_width": 700.0,
        "trough_spacing": 3500.0,
        "trough_divergence_length": 12000.0,
        "trough_roughness": 0.0,
    }

    topography = getTopography(nx, ny, "two_trough", dx=dx, dy=dy, config=config)
    downstream_row = topography[int(30000.0 / dy)]
    left_window = downstream_row[int(2500.0 / dx):int(6000.0 / dx)]
    right_window = downstream_row[int(6000.0 / dx):int(9500.0 / dx)]

    assert topography.shape == (ny, nx)
    assert np.min(left_window) < -4.0
    assert np.min(right_window) < -4.0
    assert downstream_row[int(6000.0 / dx)] > np.min(left_window)
    assert downstream_row[int(6000.0 / dx)] > np.min(right_window)


def test_moulin_discharge_list_applies_by_moulin_index():
    model_name = "_test_moulin_list_discharge"
    xvals = [200, 400, 600]
    yvals = [200, 400, 600]
    discharges = [5.0, 10.0, 15.0]
    model_dir = copy_model_fixture(
        WIDE_CHANNEL_FIXTURE_DIR,
        model_name,
        {
            "meltwater": {
                "number_of_moulins": 3,
                "moulin_position_x": xvals,
                "moulin_position_y": yvals,
                "moulin_discharge": discharges,
            }
        },
    )
    try:
        run_command([sys.executable, "makeInputgrids.py", "--model", model_name])
        run_command([sys.executable, "makeMeltwater.py"], cwd=model_dir)

        with (model_dir / "config.yaml").open("r") as f:
            config = yaml.safe_load(f)
        dx = config["grid"]["dx"]
        dy = config["grid"]["dy"]
        smeltrate = xr.open_dataarray(model_dir / "input" / "input_smeltrate.nc").values

        for x, y, discharge in zip(xvals, yvals, discharges):
            assert np.isclose(smeltrate[int(y / dy), int(x / dx)], discharge / (dx * dy))
        assert np.isclose(np.sum(smeltrate) * dx * dy, sum(discharges))
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


def test_distributed_surface_melt_rate_applies_over_ice_covered_cells():
    model_name = "_test_distributed_surface_melt"
    surface_melt_rate = 1.0e-7
    model_dir = copy_model_fixture(
        WIDE_CHANNEL_FIXTURE_DIR,
        model_name,
        {
            "meltwater": {
                "surface_input_type": "distributed",
                "surface_melt_rate": surface_melt_rate,
            }
        },
    )
    try:
        run_command([sys.executable, "makeInputgrids.py", "--model", model_name])
        run_command([sys.executable, "makeMeltwater.py"], cwd=model_dir)

        with (model_dir / "config.yaml").open("r") as f:
            config = yaml.safe_load(f)
        dx = config["grid"]["dx"]
        dy = config["grid"]["dy"]
        icethickness = xr.open_dataarray(model_dir / "input" / "input_icethickness.nc").values
        smeltrate = xr.open_dataarray(model_dir / "input" / "input_smeltrate.nc").values
        active = icethickness > 0

        assert np.allclose(smeltrate[active], surface_melt_rate)
        assert np.allclose(smeltrate[~active], 0.0)
        expected_total_discharge = active.sum() * dx * dy * surface_melt_rate
        assert np.isclose(np.sum(smeltrate) * dx * dy, expected_total_discharge)
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


def test_uniform_basal_melt_rate_is_written_to_input_grid():
    model_name = "_test_uniform_basal_melt"
    basal_melt_rate = 2.0e-9
    model_dir = copy_model_fixture(
        WIDE_CHANNEL_FIXTURE_DIR,
        model_name,
        {"meltwater": {"bmr": basal_melt_rate}},
    )
    try:
        run_command([sys.executable, "makeInputgrids.py", "--model", model_name])
        run_command([sys.executable, "makeMeltwater.py"], cwd=model_dir)
        basal_melt = xr.open_dataarray(model_dir / "input" / "input_bmeltrate.nc")

        assert np.all(basal_melt.values == basal_melt_rate)
        assert basal_melt.attrs["units"] == "m s-1"
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


def test_configured_D15_is_written_to_input_grid():
    model_name = "_test_configured_D15"
    configured_D15 = 1.7e-4
    model_dir = copy_model_fixture(
        WIDE_CHANNEL_FIXTURE_DIR,
        model_name,
        {"TunnelEroder": {"D15": configured_D15}},
    )
    try:
        run_command([sys.executable, "makeInputgrids.py", "--model", model_name])
        with xr.open_dataarray(model_dir / "input" / "input_D15.nc") as D15:
            assert np.all(D15.values == configured_D15)
            assert D15.attrs["units"] == "m"

    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


@pytest.mark.parametrize("include_d15", [False, True])
def test_netcdf_d15_or_configured_fallback(include_d15):
    model_name = f"_test_netcdf_D15_{include_d15}"
    model_dir = copy_model_fixture(
        TEMPLATE_DIR,
        model_name,
        {
            "grid": {
                "input_mode": "netcdf",
                "source_file": "data/domain.nc",
                "mask_ice_free_cells": True,
            },
            "TunnelEroder": {"D15": 1.0e-4},
        },
    )
    try:
        (model_dir / "data").mkdir()
        ice = np.array([[0.0, 100.0, 100.0], [0.0, 100.0, 100.0]])
        fields = {
            "topography": (("y", "x"), np.zeros_like(ice), {"units": "m"}),
            "ice_thickness": (("y", "x"), ice, {"units": "m"}),
        }
        if include_d15:
            fields["d15"] = (
                ("y", "x"),
                np.array([[0.0, 8.0e-5, 3.0e-4], [0.0, 1.2e-4, 2.0e-4]]),
                {"units": "m"},
            )
        xr.Dataset(
            fields,
            coords={
                "x": ("x", [1000.0, 1250.0, 1500.0], {"units": "m"}),
                "y": ("y", [2000.0, 2250.0], {"units": "m"}),
            },
        ).to_netcdf(model_dir / "data" / "domain.nc")

        run_command([sys.executable, "makeInputgrids.py", "--model", model_name])
        with xr.open_dataarray(model_dir / "input" / "input_D15.nc") as d15:
            if include_d15:
                assert np.array_equal(d15.values, fields["d15"][1])
                assert d15.attrs["d15_source_variable"] == "d15"
            else:
                assert np.all(d15.values == 1.0e-4)
                assert d15.attrs["source"] == "TunnelEroder.D15 configuration default"
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


@pytest.mark.parametrize("invalid", ["missing_units", "nonpositive", "wrong_dims"])
def test_invalid_netcdf_d15_is_not_silently_replaced(invalid, tmp_path):
    from src.model_io import load_netcdf_geometry, load_optional_netcdf_d15

    coords = {
        "x": ("x", [0.0, 100.0], {"units": "m"}),
        "y": ("y", [0.0, 100.0], {"units": "m"}),
    }
    source = xr.Dataset(
        {
            "topography": (("y", "x"), np.zeros((2, 2)), {"units": "m"}),
            "ice_thickness": (("y", "x"), np.ones((2, 2)), {"units": "m"}),
            "d15": (("y", "x"), np.full((2, 2), 1.0e-4), {"units": "m"}),
        },
        coords=coords,
    )
    if invalid == "missing_units":
        source["d15"].attrs.clear()
    elif invalid == "nonpositive":
        source["d15"].values[0, 0] = 0.0
    else:
        source["d15"] = source["d15"].transpose("x", "y")
    source.to_netcdf(tmp_path / "domain.nc")
    grid = {"input_mode": "netcdf", "source_file": "domain.nc"}
    bed, ice = load_netcdf_geometry(tmp_path, grid)
    with pytest.raises(ValueError):
        load_optional_netcdf_d15(tmp_path, grid, bed, ice)


def test_runmodel_uses_D15_input_grid():
    model_name = "_test_D15_input_grid"
    model_dir = copy_model_fixture(WIDE_CHANNEL_FIXTURE_DIR, model_name)
    try:
        run_command([sys.executable, "makeInputgrids.py", "--model", model_name])
        run_command([sys.executable, "makeMeltwater.py"], cwd=model_dir)

        D15_path = model_dir / "input" / "input_D15.nc"
        with xr.open_dataarray(D15_path) as source_D15:
            D15 = source_D15.load()
        D15.values[:] = 8.0e-5
        D15.to_netcdf(D15_path, mode="w")
        run_command([sys.executable, "runmodel.py", "--model", model_name])
        with xr.open_dataset(model_dir / "output" / "outputfile.nc") as output:
            fine_erosion = output["erosion_rate"].values.copy()

        D15.values[:] = 3.0e-4
        D15.to_netcdf(D15_path, mode="w")
        run_command([sys.executable, "runmodel.py", "--model", model_name])
        with xr.open_dataset(model_dir / "output" / "outputfile.nc") as output:
            coarse_erosion = output["erosion_rate"].values.copy()

        assert np.any(fine_erosion != coarse_erosion)

        D15.values[:, ::2] = 8.0e-5
        D15.to_netcdf(D15_path, mode="w")
        run_command([sys.executable, "runmodel.py", "--model", model_name])
        with xr.open_dataset(model_dir / "output" / "outputfile.nc") as output:
            spatial_erosion = output["erosion_rate"].values.copy()
        assert np.any(spatial_erosion != coarse_erosion)
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


def test_kangerlussuaq_demonstration_d15_preserves_geus_fields():
    from src.model_io import load_netcdf_geometry, load_optional_netcdf_d15

    source_path = KANGERLUSSUAQ_DIR / "data" / "Kangerlussuaq_66.88N_51.00W_geus_basal_melt.nc"
    demo_path = KANGERLUSSUAQ_DIR / "data" / "Kangerlussuaq_66.88N_51.00W_geus_basal_melt_d15_demo.nc"
    with xr.open_dataset(source_path) as source, xr.open_dataset(demo_path) as demo:
        for name in source.data_vars:
            xr.testing.assert_equal(source[name], demo[name])
        active = demo["ice_thickness"] > 0.0
        assert demo["d15"].attrs["units"] == "m"
        assert float(demo["d15"].where(active).min()) == pytest.approx(0.08e-3)
        assert float(demo["d15"].where(active).max()) == pytest.approx(0.30e-3)
        assert np.all(demo["d15"].values[~active.values] == 0.0)
    grid = {"input_mode": "netcdf", "source_file": str(demo_path)}
    bed, ice = load_netcdf_geometry(KANGERLUSSUAQ_DIR, grid)
    imported = load_optional_netcdf_d15(KANGERLUSSUAQ_DIR, grid, bed, ice)
    assert imported.shape == bed.shape
    assert imported.attrs["d15_source_variable"] == "d15"


def test_hydraulic_potential_uses_supplied_flotation_factor():
    topography = np.array([[10.0, 20.0]])
    ice_thickness = np.array([[100.0, 200.0]])

    low_k = getHydraulicPotential(ice_thickness, topography, 0.5)
    high_k = getHydraulicPotential(ice_thickness, topography, 0.9)

    expected_difference = 0.4 * 920.0 * 9.81 * ice_thickness
    np.testing.assert_allclose(high_k - low_k, expected_difference)


def test_melt_rate_units_are_converted_to_metres_per_second():
    annual_rate = xr.DataArray([1.0], attrs={"units": "m yr-1"})
    millimetres_per_year = xr.DataArray([1000.0], attrs={"units": "mm/yr"})

    converted_annual = melt_rate_to_metres_per_second(annual_rate, "annual_rate")
    converted_millimetres = melt_rate_to_metres_per_second(
        millimetres_per_year, "millimetres_per_year"
    )

    assert converted_annual.item() == pytest.approx(1.0 / SECONDS_PER_YEAR)
    assert converted_millimetres.item() == pytest.approx(1.0 / SECONDS_PER_YEAR)
    assert converted_annual.attrs["units"] == "m s-1"


def test_kangerlussuaq_constant_melt_dataset_matches_documented_forcing():
    dataset_path = (
        KANGERLUSSUAQ_DIR
        / "data"
        / "Kangerlussuaq_66.88N_51.00W_constant_melt.nc"
    )
    with xr.open_dataset(dataset_path) as dataset:
        active = dataset["ice_thickness"].values > 0.0
        surface = dataset["surface_melt_rate"].values
        basal = dataset["basal_melt_rate"].values

        assert np.allclose(surface[active], 1.0e-8)
        assert np.all(surface[~active] == 0.0)
        assert np.all(basal == 0.0)
        assert dataset["surface_melt_rate"].attrs["units"] == "m s-1"
        assert dataset["basal_melt_rate"].attrs["units"] == "m s-1"
        assert dataset.attrs["derived_from"] == "Kangerlussuaq_66.88N_51.00W.nc"


def test_geus_projection_matches_epsg3413_reference_point():
    x, y = GEUS_PREPARATION.polar_stereographic_north(-51.0, 66.8833)

    assert x == pytest.approx(-265223.123, abs=0.001)
    assert y == pytest.approx(-2523429.452, abs=0.001)


def test_masked_bilinear_interpolation_renormalizes_valid_weights():
    values = np.array([[1.0, np.nan], [3.0, 5.0]])
    interpolated, support = GEUS_PREPARATION.masked_bilinear(
        values,
        np.array([0.0, 1.0]),
        np.array([0.0, 1.0]),
        np.array([0.5]),
        np.array([0.5]),
    )

    assert support.item() == pytest.approx(0.75)
    assert interpolated.item() == pytest.approx(3.0)


def test_kangerlussuaq_geus_basal_melt_dataset_matches_documented_forcing():
    dataset_path = (
        KANGERLUSSUAQ_DIR
        / "data"
        / "Kangerlussuaq_66.88N_51.00W_geus_basal_melt.nc"
    )
    with xr.open_dataset(dataset_path) as dataset:
        active = dataset["ice_thickness"].values > 0.0
        surface = dataset["surface_melt_rate"].values
        basal = dataset["basal_melt_rate"].values
        geothermal = dataset["basal_melt_geothermal"].values
        friction = dataset["basal_melt_friction"].values
        support = dataset["basal_melt_source_support"].values

        assert active.sum() == 37691
        assert np.allclose(surface[active], 1.0e-8)
        assert np.all(surface[~active] == 0.0)
        assert np.all(np.isfinite(basal))
        assert np.all(basal >= 0.0)
        assert np.allclose(basal, geothermal + friction)
        assert np.all(basal[~active] == 0.0)
        assert np.all((support >= 0.0) & (support <= 1.0))
        assert np.sum(active & np.isclose(support, 1.0)) == 35331
        assert np.sum(active & (support > 0.0) & (support < 1.0)) == 596
        assert np.sum(active & (support == 0.0)) == 1764
        assert np.all(basal[active & (support == 0.0)] == 0.0)
        assert dataset["basal_melt_rate"].attrs["units"] == "m s-1"
        assert dataset.attrs["basal_melt_source_md5"] == (
            "c5503e20e064a5e95dc7042948e4a79f"
        )
        assert dataset.attrs["basal_melt_source_license"] == "CC-BY 4.0"


@pytest.mark.parametrize(
    ("units", "source_x", "value", "error"),
    [
        ("kg m-2", [10.0, 11.0], 1.0e-8, "units must be convertible"),
        ("m s-1", [10.0, 12.0], 1.0e-8, "x coordinates do not match"),
        ("m s-1", [10.0, 11.0], -1.0e-8, "negative values"),
    ],
)
def test_netcdf_melt_rate_rejects_invalid_fields(tmp_path, units, source_x, value, error):
    source_y = np.array([20.0, 21.0])
    source_path = tmp_path / "forcing.nc"
    xr.Dataset(
        {"melt": (("y", "x"), np.full((2, 2), value), {"units": units})},
        coords={"x": source_x, "y": source_y},
    ).to_netcdf(source_path)
    target = xr.DataArray(
        np.ones((2, 2)),
        dims=("y", "x"),
        coords={
            "x": [0.0, 1.0],
            "y": [0.0, 1.0],
            "source_x": ("x", [10.0, 11.0]),
            "source_y": ("y", source_y),
        },
    )

    with pytest.raises(ValueError, match=error):
        load_netcdf_melt_rate(
            tmp_path,
            {},
            {"source_file": source_path.name},
            "melt",
            target,
        )


def test_moulin_discharge_list_must_match_moulin_count():
    model_name = "_test_moulin_bad_discharge_count"
    model_dir = copy_model_fixture(
        WIDE_CHANNEL_FIXTURE_DIR,
        model_name,
        {
            "meltwater": {
                "number_of_moulins": 3,
                "moulin_position_x": [200, 400, 600],
                "moulin_position_y": [200, 400, 600],
                "moulin_discharge": [5.0, 10.0],
            }
        },
    )
    try:
        run_command([sys.executable, "makeInputgrids.py", "--model", model_name])
        with pytest.raises(subprocess.CalledProcessError) as excinfo:
            run_command([sys.executable, "makeMeltwater.py"], cwd=model_dir)
        assert "moulin_discharge must be scalar or match number_of_moulins" in excinfo.value.stderr
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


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


def test_runmodel_sh_uses_named_config_file():
    model_name = "_test_named_config"
    model_dir = copy_model_fixture(
        TEMPLATE_DIR,
        model_name,
        {"numerics": {"inspect": False, "diagnostics": False}},
    )
    named_config = model_dir / "config-scenario.yaml"
    try:
        with (model_dir / "config.yaml").open("r") as stream:
            config = yaml.safe_load(stream)
        config["meltwater"]["moulin_discharge"] = 7.0
        with named_config.open("w") as stream:
            yaml.safe_dump(config, stream, sort_keys=False)

        run_command(
            [
                "./runmodel.sh",
                "--model",
                model_name,
                "--config-file",
                named_config.name,
            ],
            env={"PYTHON_BIN": sys.executable},
        )

        with xr.open_dataset(model_dir / "output" / "outputfile.nc") as output:
            assert output.attrs["model_config_file"] == named_config.name
            assert output.attrs["surface_input_type"] == "moulin"
            assert output.attrs["basal_input_type"] == "uniform"
            assert output.attrs["meltwater_source_file"] == "configured"
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


def test_runmodel_sh_inspects_all_time_step_output():
    model_name = "_test_inspect_template"
    nsteps = 2
    model_dir = copy_model_fixture(
        TEMPLATE_DIR,
        model_name,
        {
            "numerics": {
                "nsteps": nsteps,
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
            assert ds.sizes["time"] == nsteps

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


def test_runmodel_interval_output_saves_sparse_steps_and_final():
    model_name = "_test_interval_output_template"
    nsteps = 5
    output = run_model_workflow(
        TEMPLATE_DIR,
        model_name,
        {
            "numerics": {
                "nsteps": nsteps,
                "output_mode": "interval",
                "output_interval": 2,
                "print_all_time_steps": False,
            }
        },
    )

    for _, output_path in output:
        ds = xr.open_dataset(output_path)
        assert ds.sizes["time"] == 3
        assert ds["model_step"].values.tolist() == [0, 2, 4]
        assert ds["time"].values.tolist() == [0, 2, 4]


def test_runmodel_sh_output_mode_final_overrides_interval_config():
    model_name = "_test_output_mode_override"
    model_dir = copy_model_fixture(
        TEMPLATE_DIR,
        model_name,
        {
            "numerics": {
                "nsteps": 4,
                "output_mode": "interval",
                "output_interval": 1,
            }
        },
    )
    try:
        run_command(
            ["./runmodel.sh", "--model", model_name, "--output-mode", "final", "--no-inspect"],
            env={"PYTHON_BIN": sys.executable},
        )

        output_path = model_dir / "output" / "outputfile.nc"
        with xr.open_dataset(output_path) as ds:
            assert "time" not in ds.sizes
            assert ds["net_change"].dims == ("y", "x")
    finally:
        if model_dir.exists():
            shutil.rmtree(model_dir)


def test_publication_figure_workflow_writes_individual_maps():
    model_name = "_test_publication_template"
    expected_stems = {
        "01_input_topography",
        "02_input_ice_thickness",
        "03_input_surface_melt",
        "04_input_hydraulic_head",
        "05_output_subglacial_discharge",
        "06_output_slope",
        "07_output_width",
        "08_output_erosion_rate",
        "09_output_deposition_rate",
        "10_output_net_change",
        "11_output_erosion_depth",
    }

    for model_dir, _ in run_model_workflow(TEMPLATE_DIR, model_name):
        run_command([sys.executable, "makePublicationFigures.py", "--model", model_name])
        publication_dir = model_dir / "output" / "publication"

        for stem in expected_stems:
            assert (publication_dir / f"{stem}.png").exists()
            assert (publication_dir / f"{stem}.pdf").exists()


def test_publication_figure_workflow_accepts_multiple_models():
    model_names = ["concept_test_publication_a", "concept_test_publication_b"]
    model_dirs = []
    try:
        for model_name in model_names:
            model_dir = copy_model_fixture(TEMPLATE_DIR, model_name)
            model_dirs.append(model_dir)
            run_command([sys.executable, "makeInputgrids.py", "--model", model_name])
            run_command([sys.executable, "makeMeltwater.py"], cwd=model_dir)
            run_command([sys.executable, "runmodel.py", "--model", model_name])

        run_command(
            [
                sys.executable,
                "makePublicationFigures.py",
                "--model",
                model_names[0],
                "--model",
                model_names[1],
                "--format",
                "png",
            ]
        )

        for model_dir in model_dirs:
            publication_dir = model_dir / "output" / "publication"
            assert (publication_dir / "01_input_topography.png").exists()
            assert (publication_dir / "11_output_erosion_depth.png").exists()
            assert not (publication_dir / "01_input_topography.pdf").exists()
    finally:
        for model_dir in model_dirs:
            if model_dir.exists():
                shutil.rmtree(model_dir)


def test_publication_time_panel_writes_selected_time_maps():
    model_name = "_test_publication_time_panel"
    for model_dir, _ in run_model_workflow(
        TEMPLATE_DIR,
        model_name,
        {
            "numerics": {
                "nsteps": 4,
                "print_all_time_steps": True,
            }
        },
    ):
        run_command(
            [
                sys.executable,
                "makePublicationFigures.py",
                "--model",
                model_name,
                "--time-panel",
                "3",
                "--format",
                "png",
            ]
        )

        publication_dir = model_dir / "output" / "publication_time"
        stale_file = publication_dir / "05_output_subglacial_discharge_t999.png"
        stale_file.touch()
        run_command(
            [
                sys.executable,
                "makePublicationFigures.py",
                "--model",
                model_name,
                "--time-panel",
                "3",
                "--format",
                "png",
            ]
        )

        for stem in {
            "05_output_subglacial_discharge_t00000",
            "05_output_subglacial_discharge_t00001",
            "05_output_subglacial_discharge_t00003",
            "11_output_erosion_depth_t00000",
            "11_output_erosion_depth_t00001",
            "11_output_erosion_depth_t00003",
        }:
            assert (publication_dir / f"{stem}.png").exists()
        assert not stale_file.exists()


def test_publication_log_norm_ignores_numerical_tails():
    data = np.array([1.0e-80, 1.0e-6, 1.0e-3, 20.0])

    norm, _ = get_norm(data, "log_positive")

    assert isinstance(norm, LogNorm)
    assert norm.vmin == norm.vmax / (10 ** MAX_LOG_DECADES)


def test_publication_log_norm_allows_variable_decade_range():
    data = np.array([1.0e-80, 1.0e-2, 1.0, 20.0])

    norm, _ = get_norm(data, "log_positive", max_log_decades=4)

    assert isinstance(norm, LogNorm)
    assert norm.vmin == norm.vmax / 1.0e4


def test_publication_discharge_style_uses_discrete_bounds():
    figure_spec = {
        "norm": "discrete_bounds",
        "cmap": matplotlib.colormaps["viridis"],
        "bounds": [0.0, 1.0e-2, 1.0e-1, 1.0, 5.0, 20.0],
    }
    data = np.array([0.0, 1.0e-3, 1.0, 10.0])

    norm, plot_data = get_plot_style(data, figure_spec)

    assert isinstance(norm, BoundaryNorm)
    assert np.allclose(plot_data, data)


def test_publication_discharge_map_uses_moulin_overlay():
    config = {
        "meltwater": {
            "surface_input_type": "moulin",
            "moulin_position_x": [100.0, 200.0],
            "moulin_position_y": [300.0, 400.0],
        }
    }
    figure_spec = {"name": "05_output_subglacial_discharge"}

    overlay = get_moulin_overlay(config, figure_spec)

    assert np.allclose(overlay[0], [100.0, 200.0])
    assert np.allclose(overlay[1], [300.0, 400.0])
    assert get_moulin_overlay(config, {"name": "01_input_topography"}) is None


def test_time_panel_indices_are_equally_spaced():
    dataset = xr.Dataset(coords={"time": np.arange(200)})

    assert get_time_panel_indices(dataset, 4) == [0, 66, 132, 199]


def test_time_output_label_uses_saved_model_step_when_available():
    dataset = xr.Dataset(coords={"time": [0, 100, 200], "model_step": ("time", [0, 50, 100])})

    assert get_time_output_label(dataset, 2) == 100


def test_profile_panel_only_applies_to_flow_capture_outputs():
    figure_spec = {"variable": "erosion_depth"}

    assert should_add_profile_panel("concept_flow_capture_time_evolution", figure_spec)
    assert not should_add_profile_panel("concept_single_moulin_rough_bed", figure_spec)
    assert not should_add_profile_panel(
        "concept_flow_capture_time_evolution",
        {"variable": "width"},
    )


def test_regular_conceptual_layout_excludes_flow_capture_and_physics():
    assert is_regular_conceptual_model("concept_single_moulin_flat")
    assert is_regular_conceptual_model("concept_multiple_moulins_multiflow_rough_bed")
    assert not is_regular_conceptual_model("concept_flow_capture_time_evolution")
    assert not is_regular_conceptual_model("physics_width_wide")


def test_flow_capture_erosion_depth_uses_model_specific_style():
    base_spec = {
        "variable": "erosion_depth",
        "norm": "log_positive",
        "flow_capture_style": {"norm": "discrete_bounds", "bounds": [0.0, 1.0]},
    }

    assert get_model_figure_spec("concept_single_moulin_flat", base_spec)["norm"] == "log_positive"
    flow_capture_spec = get_model_figure_spec("concept_flow_capture_time_evolution", base_spec)
    assert flow_capture_spec["norm"] == "discrete_bounds"
    assert flow_capture_spec["bounds"] == [0.0, 1.0]


def test_distributed_melt_discharge_uses_model_specific_style():
    base_spec = {
        "variable": "subglacial_discharge",
        "norm": "discrete_bounds",
        "bounds": [0.0, 1.0e-2, 1.0e-1, 1.0, 5.0, 20.0],
    }

    default_spec = get_model_figure_spec("concept_single_moulin_flat", base_spec)
    distributed_spec = get_model_figure_spec("concept_distributed_melt_flat", base_spec)

    assert default_spec["bounds"][-1] == 20.0
    assert distributed_spec["bounds"][-1] == 1.0e-1
    assert distributed_spec["ticklabels"][-1] == "$0.1$"


def test_positive_net_change_uses_positive_log_style():
    base_spec = {
        "variable": "net_change",
        "norm": "symlog_signed",
        "cmap": object(),
    }
    data = np.array([[0.0, 1.0e-8], [1.0e-7, 1.0e-6]])

    figure_spec = apply_output_data_style(base_spec, data)

    assert figure_spec["norm"] == "log_positive"
    assert figure_spec["cmap"] is not base_spec["cmap"]


def test_signed_net_change_keeps_symlog_style():
    base_spec = {
        "variable": "net_change",
        "norm": "symlog_signed",
        "cmap": object(),
    }
    data = np.array([[0.0, 1.0e-8], [-1.0e-7, 1.0e-6]])

    assert apply_output_data_style(base_spec, data) is base_spec


def test_shared_signed_net_change_limit_keeps_symlog_style():
    base_spec = {
        "variable": "net_change",
        "norm": "symlog_signed",
        "cmap": object(),
        "signed_log_limit": 1.0e-4,
    }
    data = np.array([[0.0, 1.0e-8], [1.0e-7, 1.0e-6]])

    assert apply_output_data_style(base_spec, data) is base_spec


def test_profile_rows_use_nearest_y_coordinates():
    y = np.array([0.0, 10000.0, 15100.0, 24900.0, 35100.0])

    assert get_profile_rows(y, [15.0, 25.0, 35.0]) == [(15.0, 2), (25.0, 3), (35.0, 4)]


def test_symlog_tick_labels_use_compact_powers_of_ten():
    assert format_power_of_ten_tick(0.0) == "$0$"
    assert format_power_of_ten_tick(1.0e-4) == "$10^{-4}$"
    assert format_power_of_ten_tick(-1.0e-4) == "$-10^{-4}$"


def get_deposition_behavior_one_step_inputs():
    topo = np.array([[100.0, 100.0, 100.0]])
    initial_topo = topo.copy()
    final_change = np.array([[0.2, -0.1, 0.0]])
    dt = 10.0
    return topo, initial_topo, final_change, dt


def test_deposition_behavior_one_step_zero_deposition_clips_negative_change():
    topo, initial_topo, final_change, dt = get_deposition_behavior_one_step_inputs()

    topo_new, applied_dz = apply_bed_change(
        topo,
        initial_topo,
        final_change,
        dt,
        "zero_deposition",
    )

    assert np.allclose(topo_new, [[98.0, 100.0, 100.0]])
    assert np.allclose(applied_dz, [[2.0, 0.0, 0.0]])
    assert np.all(applied_dz >= 0.0)


def test_deposition_behavior_one_step_cap_initial_bed_clips_to_initial_elevation():
    topo, initial_topo, final_change, dt = get_deposition_behavior_one_step_inputs()

    topo_new, applied_dz = apply_bed_change(
        topo,
        initial_topo,
        final_change,
        dt,
        "cap_initial_bed",
    )

    assert np.allclose(topo_new, [[98.0, 100.0, 100.0]])
    assert np.allclose(applied_dz, [[2.0, 0.0, 0.0]])
    assert np.all(topo_new <= initial_topo)


def test_deposition_behavior_one_step_allow_aggradation_exceeds_initial_elevation():
    topo, initial_topo, final_change, dt = get_deposition_behavior_one_step_inputs()

    topo_new, applied_dz = apply_bed_change(
        topo,
        initial_topo,
        final_change,
        dt,
        "allow_aggradation",
    )

    assert np.allclose(topo_new, [[98.0, 101.0, 100.0]])
    assert np.allclose(applied_dz, [[2.0, -1.0, 0.0]])
    assert np.any(topo_new > initial_topo)
    assert np.any(applied_dz < 0.0)


def test_deposition_behavior_invalid_mode_fails_clearly():
    topo, initial_topo, final_change, dt = get_deposition_behavior_one_step_inputs()

    with pytest.raises(ValueError, match="deposition_mode"):
        apply_bed_change(
            topo,
            initial_topo,
            final_change,
            dt,
            "invalid_mode",
        )


def test_deposition_behavior_zero_deposition_uses_old_max_positive_combiner():
    change_flat = np.zeros(1)
    accumulate_cell_contributions(
        change_flat,
        np.array([0]),
        np.array([1.0e-6]),
        "zero_deposition",
    )
    accumulate_cell_contributions(
        change_flat,
        np.array([0]),
        np.array([-1.0e-5]),
        "zero_deposition",
    )

    assert change_flat[0] == pytest.approx(1.0e-6)


@pytest.mark.parametrize("deposition_mode", ["cap_initial_bed", "allow_aggradation"])
def test_deposition_behavior_signed_modes_sum_repeated_cell_contributions(deposition_mode):
    change_flat = np.zeros(1)
    accumulate_cell_contributions(
        change_flat,
        np.array([0]),
        np.array([1.0e-6]),
        deposition_mode,
    )
    accumulate_cell_contributions(
        change_flat,
        np.array([0]),
        np.array([-1.0e-5]),
        deposition_mode,
    )

    assert change_flat[0] == pytest.approx(-9.0e-6)


def test_deposition_behavior_zero_deposition_combines_narrow_and_wide_as_max_positive():
    narrow_scaled = np.array([[1.0e-6, -1.0e-5]])
    narrow_mask = np.array([[True, True]])
    neighbor_change = np.array([[-1.0e-5, 2.0e-6]])

    final_change = combine_grid_changes(
        narrow_scaled,
        narrow_mask,
        neighbor_change,
        "zero_deposition",
    )

    assert np.allclose(final_change, [[1.0e-6, 2.0e-6]])


@pytest.mark.parametrize("deposition_mode", ["cap_initial_bed", "allow_aggradation"])
def test_deposition_behavior_signed_modes_sum_narrow_and_wide_changes(deposition_mode):
    narrow_scaled = np.array([[1.0e-6, -1.0e-5]])
    narrow_mask = np.array([[True, True]])
    neighbor_change = np.array([[-1.0e-5, 2.0e-6]])

    final_change = combine_grid_changes(
        narrow_scaled,
        narrow_mask,
        neighbor_change,
        deposition_mode,
    )

    assert np.allclose(final_change, [[-9.0e-6, -8.0e-6]])


def test_deposition_behavior_physics_models_exercise_all_modes(deposition_output_paths):
    outputs = {}
    for mode, output_path in deposition_output_paths.items():
        with xr.open_dataset(output_path) as ds:
            outputs[mode] = {
                "raw": ds["erosion_rate"].values - ds["deposition_rate"].values,
                "net": ds["net_change"].values,
                "depth": ds["erosion_depth"].values,
            }

    raw = outputs["zero_deposition"]["raw"]
    assert np.nanmin(raw) < 0.0
    assert np.nanmax(raw) > 0.0
    assert np.allclose(raw, outputs["cap_initial_bed"]["raw"])
    assert np.allclose(raw, outputs["allow_aggradation"]["raw"])

    for mode in ("zero_deposition", "cap_initial_bed"):
        assert np.nanmin(outputs[mode]["net"]) == pytest.approx(0.0)
        assert np.nanmin(outputs[mode]["depth"]) == pytest.approx(0.0)

    assert np.nanmin(outputs["allow_aggradation"]["net"]) < 0.0
    assert np.nanmin(outputs["allow_aggradation"]["depth"]) < 0.0
    assert np.nanmax(outputs["allow_aggradation"]["net"]) > 0.0


def test_deposition_behavior_publication_figures_share_signed_range(
    deposition_output_paths, monkeypatch
):
    output_paths_by_model = {
        source_dir.name: deposition_output_paths[mode]
        for mode, source_dir in DEPOSITION_MODEL_DIRS.items()
    }
    monkeypatch.setattr(
        makePublicationFigures, "get_model_output_path", output_paths_by_model.__getitem__
    )
    limits = get_deposition_comparison_signed_limits(DEPOSITION_COMPARISON_MODELS)

    assert limits["net_change"] > 0.0
    assert limits["erosion_depth"] > 0.0
    for model in DEPOSITION_COMPARISON_MODELS:
        for variable in ("net_change", "erosion_depth"):
            base_spec = next(
                figure for figure in FIGURES if figure.get("variable") == variable
            )
            figure_spec = get_model_figure_spec(model, base_spec, limits)
            assert figure_spec["signed_log_limit"] == limits[variable]


@pytest.mark.parametrize(
    ("print_all_time_steps", "expected_dims"),
    [
        (False, ("y", "x")),
        (True, ("time", "y", "x")),
    ],
)
def test_template_output_shapes(print_all_time_steps, expected_dims):
    nsteps = 2
    output = run_model_workflow(
        TEMPLATE_DIR,
        f"_test_output_shape_{str(print_all_time_steps).lower()}",
        {
            "numerics": {
                "print_all_time_steps": print_all_time_steps,
                "nsteps": nsteps,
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
            assert ds.sizes["time"] == nsteps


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

    c_bar = config["TunnelEroder"]["c_bar"]
    l_conc = config["TunnelEroder"]["L_conc"]
    poro = config["TunnelEroder"]["poro"]
    eta = config["TunnelEroder"]["eta"]
    centerline = active & (width > dx)
    e_net_max = (
        discharge[centerline]
        * c_bar
        / (eta * width[centerline] * l_conc * (1 - poro))
    )
    assert np.allclose(net_change[centerline], e_net_max)

    for row in np.where(np.any(net_change > 0, axis=1))[0]:
        positive_cols = np.where(net_change[row] > 0)[0]
        if len(positive_cols) == 3:
            center_col = positive_cols[1]
            side_cols = positive_cols[[0, 2]]
            assert net_change[row, center_col] >= np.nanmax(net_change[row, side_cols])
            assert np.all(net_change[row, side_cols] < net_change[row, center_col])


def test_routing_path_channel_orientation_mode_runs():
    output = run_model_workflow(
        WIDE_CHANNEL_FIXTURE_DIR,
        "_test_routing_path_orientation",
        {
            "TunnelEroder": {
                "channel_orientation": "routing_path",
                "orientation_downstream_cells": 3,
            }
        },
    )

    for _, output_path in output:
        ds = xr.open_dataset(output_path)
        net_change = ds["net_change"].values
        width = ds["width"].values
        assert np.nanmax(width) > 0
        assert np.nanmax(net_change) > 0
        assert np.all(np.isfinite(net_change))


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
