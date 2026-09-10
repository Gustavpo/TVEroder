#!/usr/bin/env python
import argparse
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import xarray as xr


MODEL_DIR = Path(__file__).resolve().parent
DEFAULT_SOURCE = MODEL_DIR / "data" / "Kangerlussuaq_66.88N_51.00W.nc"
DEFAULT_OUTPUT = MODEL_DIR / "data" / "Kangerlussuaq_66.88N_51.00W_constant_melt.nc"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Add constant surface and basal melt fields to the Kangerlussuaq domain"
    )
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--surface-melt-rate", type=float, default=1.0e-8)
    parser.add_argument("--basal-melt-rate", type=float, default=0.0)
    parser.add_argument("--force", action="store_true", help="Replace an existing output file")
    return parser.parse_args()


def main():
    args = parse_args()
    if args.output.exists() and not args.force:
        raise FileExistsError(f"output already exists: {args.output}; use --force to replace it")
    if args.surface_melt_rate < 0.0 or args.basal_melt_rate < 0.0:
        raise ValueError("melt rates must be nonnegative")

    with xr.open_dataset(args.source) as source:
        dataset = source.load()
    if "ice_thickness" not in dataset:
        raise ValueError("source dataset does not contain ice_thickness")

    active = dataset["ice_thickness"] > 0.0
    surface = xr.where(active, args.surface_melt_rate, 0.0).astype(np.float32)
    basal = xr.where(active, args.basal_melt_rate, 0.0).astype(np.float32)
    surface.name = "surface_melt_rate"
    basal.name = "basal_melt_rate"
    surface.attrs = {
        "long_name": "Distributed surface meltwater input to the ice-sheet bed",
        "units": "m s-1",
        "source": "constant value assigned by prepareDomainForcing.py",
        "description": (
            f"{args.surface_melt_rate:.8g} m/s on cells with positive ice thickness; "
            "zero on ice-free cells"
        ),
    }
    basal.attrs = {
        "long_name": "Basal meltwater input",
        "units": "m s-1",
        "source": "constant value assigned by prepareDomainForcing.py",
        "description": (
            f"{args.basal_melt_rate:.8g} m/s on cells with positive ice thickness; "
            "zero on ice-free cells"
        ),
    }
    dataset["surface_melt_rate"] = surface
    dataset["basal_melt_rate"] = basal

    timestamp = datetime.now(timezone.utc).isoformat()
    history_entry = (
        f"{timestamp}: added surface_melt_rate={args.surface_melt_rate:.8g} m/s "
        f"and basal_melt_rate={args.basal_melt_rate:.8g} m/s with "
        "prepareDomainForcing.py"
    )
    old_history = str(dataset.attrs.get("history", "")).strip()
    dataset.attrs["history"] = f"{old_history}\n{history_entry}".strip()
    dataset.attrs["derived_from"] = args.source.name
    dataset.attrs["forcing_generated_by"] = "prepareDomainForcing.py"

    args.output.parent.mkdir(parents=True, exist_ok=True)
    encoding = {
        name: {"zlib": True, "complevel": 4, "shuffle": True}
        for name in (
            "topography",
            "ice_thickness",
            "surface_melt_rate",
            "basal_melt_rate",
        )
        if name in dataset
    }
    dataset.to_netcdf(args.output, mode="w", encoding=encoding)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
