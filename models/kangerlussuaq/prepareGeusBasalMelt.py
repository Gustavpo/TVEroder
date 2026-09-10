#!/usr/bin/env python
"""Remap the GEUS Greenland basal-melt product to the model domain."""

import argparse
import hashlib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import xarray as xr


MODEL_DIR = Path(__file__).resolve().parent
WORKSPACE_DIR = MODEL_DIR.parents[2]
DEFAULT_GEOMETRY = MODEL_DIR / "data" / "Kangerlussuaq_66.88N_51.00W.nc"
DEFAULT_BASAL_SOURCE = (
    WORKSPACE_DIR
    / "scratch"
    / "analyses"
    / "kangerlussuaq"
    / "basal-melt"
    / "raw"
    / "basalmelt_Karlssonetal2021_updated2022.nc"
)
DEFAULT_OUTPUT = (
    MODEL_DIR
    / "data"
    / "Kangerlussuaq_66.88N_51.00W_geus_basal_melt.nc"
)
EXPECTED_SOURCE_MD5 = "c5503e20e064a5e95dc7042948e4a79f"
SOURCE_DOI = "doi:10.22008/FK2/PLNUEO/L7USXP"
DATASET_DOI = "doi:10.22008/FK2/PLNUEO"
SECONDS_PER_YEAR = 365.25 * 24.0 * 60.0 * 60.0


def parse_args():
    parser = argparse.ArgumentParser(
        description="Remap GEUS basal melt and add it to the Kangerlussuaq domain"
    )
    parser.add_argument("--geometry", type=Path, default=DEFAULT_GEOMETRY)
    parser.add_argument("--basal-source", type=Path, default=DEFAULT_BASAL_SOURCE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--surface-melt-rate", type=float, default=1.0e-8)
    parser.add_argument(
        "--skip-checksum",
        action="store_true",
        help="Do not require the published MD5 checksum for the GEUS source",
    )
    parser.add_argument("--force", action="store_true", help="Replace an existing output file")
    return parser.parse_args()


def file_md5(path, chunk_size=1024 * 1024):
    digest = hashlib.md5()  # nosec B324 - verifies the published data checksum
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def polar_stereographic_north(longitude, latitude):
    """Project WGS84 lon/lat to the source polar stereographic grid.

    The GEUS file's CF attributes define longitude of origin -45 degrees and
    standard parallel 70 degrees, equivalent to EPSG:3413.
    """
    longitude = np.deg2rad(np.asarray(longitude, dtype=float))
    latitude = np.deg2rad(np.asarray(latitude, dtype=float))
    if np.any(~np.isfinite(longitude)) or np.any(~np.isfinite(latitude)):
        raise ValueError("target longitude and latitude must be finite")
    if np.any(np.abs(latitude) >= np.pi / 2.0):
        raise ValueError("target latitude must lie strictly between -90 and 90 degrees")

    semi_major_axis = 6378137.0
    inverse_flattening = 298.257223563
    flattening = 1.0 / inverse_flattening
    eccentricity = np.sqrt(2.0 * flattening - flattening**2)
    standard_parallel = np.deg2rad(70.0)
    central_meridian = np.deg2rad(-45.0)

    def t_value(angle):
        sine = np.sin(angle)
        return np.tan(np.pi / 4.0 - angle / 2.0) / (
            (1.0 - eccentricity * sine) / (1.0 + eccentricity * sine)
        ) ** (eccentricity / 2.0)

    t_standard = t_value(standard_parallel)
    m_standard = np.cos(standard_parallel) / np.sqrt(
        1.0 - eccentricity**2 * np.sin(standard_parallel) ** 2
    )
    radius = semi_major_axis * m_standard * t_value(latitude) / t_standard
    longitude_difference = longitude - central_meridian
    x = radius * np.sin(longitude_difference)
    y = -radius * np.cos(longitude_difference)
    return x, y


def _increasing_regular_axis(values, name):
    values = np.asarray(values, dtype=float)
    if values.ndim != 1 or values.size < 2 or np.any(~np.isfinite(values)):
        raise ValueError(f"source {name} must be a finite one-dimensional coordinate")
    differences = np.diff(values)
    if np.all(differences < 0.0):
        reverse = True
    elif np.all(differences > 0.0):
        reverse = False
    else:
        raise ValueError(f"source {name} must be strictly monotonic")
    spacing = np.median(np.abs(differences))
    if not np.allclose(np.abs(differences), spacing):
        raise ValueError(f"source {name} must be regularly spaced")
    return (values[::-1] if reverse else values), reverse


def masked_bilinear(values, source_x, source_y, target_x, target_y):
    """Bilinearly interpolate while renormalizing weights around NaN cells."""
    source_x, reverse_x = _increasing_regular_axis(source_x, "x")
    source_y, reverse_y = _increasing_regular_axis(source_y, "y")
    values = np.asarray(values, dtype=float)
    if values.shape != (source_y.size, source_x.size):
        raise ValueError("source field shape does not match its coordinates")
    if reverse_y:
        values = values[::-1, :]
    if reverse_x:
        values = values[:, ::-1]

    target_x = np.asarray(target_x, dtype=float)
    target_y = np.asarray(target_y, dtype=float)
    if target_x.shape != target_y.shape:
        raise ValueError("target x and y arrays must have the same shape")

    x_fraction = (target_x - source_x[0]) / (source_x[1] - source_x[0])
    y_fraction = (target_y - source_y[0]) / (source_y[1] - source_y[0])
    x_index = np.floor(x_fraction).astype(int)
    y_index = np.floor(y_fraction).astype(int)
    inside = (
        (x_index >= 0)
        & (x_index < source_x.size - 1)
        & (y_index >= 0)
        & (y_index < source_y.size - 1)
    )
    if not np.all(inside):
        raise ValueError("target grid extends beyond the GEUS source grid")

    x_weight = x_fraction - x_index
    y_weight = y_fraction - y_index
    corner_weights = (
        (1.0 - x_weight) * (1.0 - y_weight),
        x_weight * (1.0 - y_weight),
        (1.0 - x_weight) * y_weight,
        x_weight * y_weight,
    )
    corners = (
        values[y_index, x_index],
        values[y_index, x_index + 1],
        values[y_index + 1, x_index],
        values[y_index + 1, x_index + 1],
    )
    support = np.zeros(target_x.shape, dtype=float)
    numerator = np.zeros(target_x.shape, dtype=float)
    for weight, corner in zip(corner_weights, corners):
        valid = np.isfinite(corner)
        support += weight * valid
        numerator += weight * np.where(valid, corner, 0.0)
    interpolated = np.divide(
        numerator,
        support,
        out=np.zeros_like(numerator),
        where=support > 0.0,
    )
    return interpolated, support


def _require_source_metadata(source):
    required = ("x", "y", "gfmelt", "fricmelt", "crs")
    missing = [name for name in required if name not in source]
    if missing:
        raise ValueError(f"GEUS source is missing: {', '.join(missing)}")
    for name in ("gfmelt", "fricmelt"):
        if source[name].dims != ("y", "x"):
            raise ValueError(f"{name} must have dimensions ('y', 'x')")
        if str(source[name].attrs.get("units", "")).lower() != "metres per year":
            raise ValueError(f"{name} must have units 'metres per year'")
    crs = source["crs"].attrs
    expected = {
        "grid_mapping_name": "polar_stereographic",
        "standard_parallel": 70,
        "straight_vertical_longitude_from_pole": -45,
        "semi_major_axis": 6378137,
    }
    for name, value in expected.items():
        matches = (
            crs.get(name) == value
            if isinstance(value, str)
            else name in crs and np.allclose(crs[name], value)
        )
        if not matches:
            raise ValueError(f"unexpected GEUS CRS attribute {name}")


def build_forcing(geometry, basal_source, surface_melt_rate):
    if surface_melt_rate < 0.0:
        raise ValueError("surface melt rate must be nonnegative")
    if "ice_thickness" not in geometry or "lon" not in geometry or "lat" not in geometry:
        raise ValueError("geometry must contain ice_thickness, lon, and lat")
    _require_source_metadata(basal_source)

    common_valid = np.isfinite(basal_source["gfmelt"].values) & np.isfinite(
        basal_source["fricmelt"].values
    )
    if np.any(basal_source["gfmelt"].values[common_valid] < 0.0) or np.any(
        basal_source["fricmelt"].values[common_valid] < 0.0
    ):
        raise ValueError("GEUS source contains negative melt rates")

    target_x, target_y = polar_stereographic_north(
        geometry["lon"].values, geometry["lat"].values
    )
    components = {}
    support = None
    for source_name, output_name in (
        ("gfmelt", "basal_melt_geothermal"),
        ("fricmelt", "basal_melt_friction"),
    ):
        source_values = np.where(common_valid, basal_source[source_name].values, np.nan)
        remapped, component_support = masked_bilinear(
            source_values,
            basal_source["x"].values,
            basal_source["y"].values,
            target_x,
            target_y,
        )
        if support is None:
            support = component_support
        elif not np.allclose(support, component_support):
            raise ValueError("GEUS component coverage differs unexpectedly")
        components[output_name] = remapped / SECONDS_PER_YEAR

    active = geometry["ice_thickness"].values > 0.0
    dataset = geometry.copy(deep=True)
    coords = {"y": geometry["y"], "x": geometry["x"]}
    surface = np.where(active, surface_melt_rate, 0.0)
    geothermal = np.where(active, components["basal_melt_geothermal"], 0.0)
    friction = np.where(active, components["basal_melt_friction"], 0.0)
    basal = geothermal + friction
    support = np.where(active, support, 0.0)

    dataset["surface_melt_rate"] = xr.DataArray(
        surface.astype(np.float32), dims=("y", "x"), coords=coords
    )
    dataset["basal_melt_rate"] = xr.DataArray(
        basal.astype(np.float32), dims=("y", "x"), coords=coords
    )
    dataset["basal_melt_geothermal"] = xr.DataArray(
        geothermal.astype(np.float32), dims=("y", "x"), coords=coords
    )
    dataset["basal_melt_friction"] = xr.DataArray(
        friction.astype(np.float32), dims=("y", "x"), coords=coords
    )
    dataset["basal_melt_source_support"] = xr.DataArray(
        support.astype(np.float32), dims=("y", "x"), coords=coords
    )

    dataset["surface_melt_rate"].attrs = {
        "long_name": "Distributed surface meltwater input to the ice-sheet bed",
        "units": "m s-1",
        "source": "constant value assigned by prepareGeusBasalMelt.py",
        "description": f"{surface_melt_rate:.8g} m/s on ice-covered cells; zero otherwise",
    }
    component_attrs = {
        "basal_melt_geothermal": "GEUS basal melt from geothermal heating",
        "basal_melt_friction": "GEUS basal melt from friction heating",
    }
    for name, long_name in component_attrs.items():
        dataset[name].attrs = {
            "long_name": long_name,
            "units": "m s-1",
            "geus_source_units": "metres per year",
            "remapping": "mask-normalized bilinear interpolation in EPSG:3413",
        }
    dataset["basal_melt_rate"].attrs = {
        "long_name": "Total basal meltwater input from geothermal and friction heating",
        "units": "m s-1",
        "geus_source_units": "metres per year",
        "components": "basal_melt_geothermal + basal_melt_friction",
        "remapping": "mask-normalized bilinear interpolation in EPSG:3413",
        "missing_data_policy": "zero where the GEUS valid-data mask has no support",
    }
    dataset["basal_melt_source_support"].attrs = {
        "long_name": "Bilinear weight supported by valid GEUS source cells",
        "units": "1",
        "valid_range": np.asarray([0.0, 1.0], dtype=np.float32),
        "description": "zero denotes no source support; values below one touch the source mask",
    }
    return dataset


def main():
    args = parse_args()
    if args.output.exists() and not args.force:
        raise FileExistsError(f"output already exists: {args.output}; use --force to replace it")
    source_md5 = file_md5(args.basal_source)
    if not args.skip_checksum and source_md5 != EXPECTED_SOURCE_MD5:
        raise ValueError(
            f"GEUS source MD5 is {source_md5}, expected {EXPECTED_SOURCE_MD5}"
        )

    with xr.open_dataset(args.geometry) as geometry_source:
        geometry = geometry_source.load()
    with xr.open_dataset(args.basal_source) as basal_source_dataset:
        forcing = build_forcing(geometry, basal_source_dataset, args.surface_melt_rate)

    timestamp = datetime.now(timezone.utc).isoformat()
    old_history = str(forcing.attrs.get("history", "")).strip()
    history_entry = f"{timestamp}: remapped GEUS basal melt with prepareGeusBasalMelt.py"
    forcing.attrs.update(
        {
            "history": f"{old_history}\n{history_entry}".strip(),
            "derived_from": args.geometry.name,
            "forcing_generated_by": "prepareGeusBasalMelt.py",
            "basal_melt_source_file": args.basal_source.name,
            "basal_melt_source_md5": source_md5,
            "basal_melt_source_file_doi": SOURCE_DOI,
            "basal_melt_dataset_doi": DATASET_DOI,
            "basal_melt_source_license": "CC-BY 4.0",
            "basal_melt_source_citation": (
                "Karlsson, Nanna B, 2021, Greenland Ice Sheet Basal Melt, "
                "GEUS Dataverse, V2"
            ),
        }
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    encoding = {
        name: {"zlib": True, "complevel": 4, "shuffle": True}
        for name in forcing.data_vars
        if forcing[name].dims == ("y", "x")
    }
    forcing.to_netcdf(args.output, mode="w", encoding=encoding)

    active = forcing["ice_thickness"].values > 0.0
    support = forcing["basal_melt_source_support"].values
    basal = forcing["basal_melt_rate"].values
    print(f"Wrote {args.output}")
    print(f"Verified source MD5: {source_md5}")
    print(f"Ice-covered cells: {active.sum()}")
    print(f"Full source support: {np.sum(active & np.isclose(support, 1.0))}")
    print(f"Partial source support: {np.sum(active & (support > 0.0) & (support < 1.0))}")
    print(f"No source support (assigned zero): {np.sum(active & (support == 0.0))}")
    print(
        "Basal melt over ice (m/s): "
        f"min={basal[active].min():.8g}, mean={basal[active].mean():.8g}, "
        f"max={basal[active].max():.8g}"
    )


if __name__ == "__main__":
    main()
