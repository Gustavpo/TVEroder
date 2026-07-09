#!/usr/bin/env python
from pathlib import Path
import os
import runpy
import yaml


model_dir = Path(__file__).resolve().parent
project_root = model_dir.parents[1]
with (model_dir / "config.yaml").open("r") as f:
    config = yaml.safe_load(f)
output_folder = config.get("paths", {}).get("output_folder", "output")
matplotlib_config_dir = model_dir / output_folder / ".matplotlib"
matplotlib_config_dir.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(matplotlib_config_dir))

os.chdir(model_dir)
runpy.run_path(str(project_root / "models" / "template" / "inspectModel.py"), run_name="__main__")
