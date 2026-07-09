# Frozen Regression Baselines

The paper examples are protected by frozen numerical baselines. These tests are
intended to catch unintended changes in model physics, routing behavior, output
fields, or publication-example configuration.

## Baseline Contents

Baseline files are stored under:

```text
tests/baselines/
```

They include:

- JSON summaries of output dimensions, saved model steps, and field statistics;
- compressed NumPy arrays for selected output variables;
- CSV cross-flow profiles for selected flow-capture time steps.

NetCDF output files are not committed as baselines. They are larger than needed
and contain more data than the regression tests require.

## Frozen Models

The fast regression suite covers all physics examples and short conceptual
examples:

```text
physics_concentration_high
physics_concentration_low
physics_deposition_allow_aggradation
physics_deposition_cap_initial_bed
physics_deposition_zero
physics_grain_coarse
physics_grain_fine
physics_unconstrained
physics_width_narrow
physics_width_wide
concept_distributed_melt_flat
concept_multiple_moulins_d8
concept_multiple_moulins_multiflow
concept_multiple_moulins_multiflow_rough_bed
concept_single_moulin_flat
concept_single_moulin_rough_bed
```

The long flow-capture example is included as an explicit slow regression:

```text
concept_flow_capture_time_evolution
```

## Regression Variables

The frozen output variables are:

```text
erosion_rate
deposition_rate
net_change
erosion_depth
subglacial_discharge
slope
width
```

For `concept_flow_capture_time_evolution`, the baseline stores selected model
steps:

```text
0
8400
14200
19999
```

It also stores profiles at:

```text
y = 15 km
y = 25 km
y = 35 km
```

for:

```text
subglacial_discharge
net_change
erosion_depth
```

## Running Tests

Run the default fast test suite:

```bash
.venv/bin/python -m pytest
```

Run only the model-regression tests:

```bash
.venv/bin/python -m pytest tests/test_model_regression.py
```

The slow flow-capture regression is skipped by default. Run it explicitly with:

```bash
.venv/bin/python -m pytest -m slow tests/test_model_regression.py
```

The slow test reruns the long flow-capture model and can take many minutes.

## Refreshing Baselines

Refresh baselines only after an intentional physics, routing, configuration, or
output-definition change.

First rerun the model outputs that should define the new reference behavior.
Then regenerate baselines with:

```bash
.venv/bin/python freezeModelBaselines.py --group all
```

You can also refresh selected groups:

```bash
.venv/bin/python freezeModelBaselines.py --group physics
.venv/bin/python freezeModelBaselines.py --group conceptual
.venv/bin/python freezeModelBaselines.py --group flow_capture
```

or individual models:

```bash
.venv/bin/python freezeModelBaselines.py --model physics_width_wide
```

Review the resulting changes under `tests/baselines/` before committing them.
Baseline updates should be treated as numerical evidence that the model changed
or that the expected reference outputs were intentionally redefined.

## How The Regression Test Works

`tests/test_model_regression.py` copies each model into a temporary directory
named:

```text
models/_test_regression_<model_name>/
```

The copied config disables diagnostics and inspection so the test focuses on
numerical model output. The workflow then runs:

```text
makeInputgrids.py
makeMeltwater.py
runmodel.py
```

The resulting `output/outputfile.nc` is compared against the stored JSON,
NumPy, and CSV baselines. Temporary regression model directories are removed
after the test finishes.

The source model config hash is stored in the JSON baseline. This allows the
test to detect accidental config changes even though the temporary copied model
has diagnostics and inspection disabled.

