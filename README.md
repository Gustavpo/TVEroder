# TVEroder

TVEroder is an iterative tunnel valley erosion model written in Python.

## Setup

Create and activate a virtual environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
```

Install runtime dependencies:

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

Install test dependencies:

```bash
python -m pip install -r requirements-dev.txt
```

## Run The Template Model

From the repository root, run the full template workflow:

```bash
./runmodel.sh template
```

The script also accepts the same model flag used by the Python entry points:

```bash
./runmodel.sh --model template
```

By default, the script uses `python3`. To run it with a specific interpreter,
set `PYTHON_BIN`:

```bash
PYTHON_BIN=.venv/bin/python ./runmodel.sh --model template
```

If `numerics.inspect` is set to `true` in the model config, the script runs
the model's `inspectModel.py` after the model completes. To skip inspection for
a single run, use:

```bash
./runmodel.sh --model template --no-inspect
```

The equivalent manual steps are:

```bash
python makeInputgrids.py --model template

cd models/template
python makeMeltwater.py
cd ../..

python runmodel.py --model template
```

The model writes output to:

```text
models/template/output/outputfile.nc
```

If `numerics.diagnostics` is set to `true` in `models/template/config.yaml`,
diagnostic figures are written to:

```text
models/template/output/diagnostics/
```

## Run Tests

From the repository root, with the virtual environment activated:

```bash
python -m pytest -q
```

To run only the template workflow smoke tests:

```bash
python -m pytest tests/test_template_workflow.py -q
```

The smoke tests copy models into temporary directories under `models/`, run the
model workflow, inspect the NetCDF output, and remove the temporary directories
afterward.

Temporary test models match this pattern:

```text
models/_test_*/
```

These are ignored by Git.
