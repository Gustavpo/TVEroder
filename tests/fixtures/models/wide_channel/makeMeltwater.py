#!/usr/bin/env python
from pathlib import Path
import os
import runpy


model_dir = Path(__file__).resolve().parent
project_root = model_dir.parents[1]

os.chdir(model_dir)
runpy.run_path(
    str(project_root / "models" / "template" / "makeMeltwater.py"),
    run_name="__main__",
)
