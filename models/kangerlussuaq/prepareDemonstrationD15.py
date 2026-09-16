#!/usr/bin/env python
"""Add a synthetic, spatial D15 example without changing the GEUS forcing source."""

import argparse
from pathlib import Path

import numpy as np
import xarray as xr


MODEL_DIR = Path(__file__).resolve().parent
DEFAULT_SOURCE = MODEL_DIR / "data" / "Kangerlussuaq_66.88N_51.00W_geus_basal_melt.nc"
DEFAULT_OUTPUT = MODEL_DIR / "data" / "Kangerlussuaq_66.88N_51.00W_geus_basal_melt_d15_demo.nc"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--force", action="store_true", help="Replace the selected output")
    return parser.parse_args()


def main():
    args = parse_args()
    if args.output.exists() and not args.force:
        raise FileExistsError(f"output already exists: {args.output}; use --force to replace it")
    with xr.open_dataset(args.source) as source:
        dataset = source.load()
    coordinate_attrs = {axis: dataset.coords[axis].attrs.copy() for axis in ("x", "y")}
    if "d15" in dataset:
        raise ValueError("source already contains d15")

    # Demonstration only: a west-to-east gradient from 0.08 to 0.30 mm.
    fraction = (dataset.x - dataset.x.min()) / (dataset.x.max() - dataset.x.min())
    gradient = 0.08e-3 + (0.30e-3 - 0.08e-3) * fraction
    d15 = xr.broadcast(dataset.ice_thickness, gradient)[1]
    d15 = xr.where(dataset.ice_thickness > 0.0, d15, 0.0).astype(np.float32)
    d15.attrs = {
        "long_name": "Synthetic 15th-percentile bed-material grain-size diameter",
        "units": "m",
        "source": "Synthetic demonstration; not an observed grain-size dataset",
        "description": "Linear west-to-east gradient from 0.08 to 0.30 mm on ice-covered cells; zero otherwise",
    }
    dataset["d15"] = d15
    for axis, attrs in coordinate_attrs.items():
        dataset.coords[axis].attrs = attrs
    dataset.attrs["d15_demo_derived_from"] = args.source.name
    dataset.attrs["d15_demo_generated_by"] = "prepareDemonstrationD15.py"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    dataset.to_netcdf(args.output, encoding={"d15": {"zlib": True, "complevel": 4}})
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
