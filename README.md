# TVEroder

TVEroder is an iterative tunnel valley erosion model written in Python.

## Citation

If you use TVEroder in work intended for publication, please cite the following
manuscript, which describes the model theory and conceptual examples:

> Jungdal-Olesen, G., Cohen, D., and Piotrowski, J.: *TVEroder: a new tunnel
> valley erosion model -- Theory and concepts*. Manuscript in preparation for
> submission to *Geoscientific Model Development* (GMD).

A provisional BibTeX entry is:

```bibtex
@unpublished{jungdal_olesen_tveroder,
  author = {Jungdal-Olesen, Gustav and Cohen, Denis and Piotrowski, Jan},
  title  = {{TVEroder}: a new tunnel valley erosion model -- Theory and concepts},
  note   = {Manuscript in preparation for submission to Geoscientific Model Development},
}
```

This citation should be updated with the final year, journal details, and DOI
when the manuscript becomes publicly available.

## Setup

TVEroder requires Python 3.10 or later. Version 1.0.0 is validated with
Python 3.10.12.

### Platform support

TVEroder 1.0.0 is validated on Linux. The documented workflows use Bash and
are currently oriented toward Linux and other Unix-like environments. Native
macOS and Windows support is planned as future portability work, but those
platforms are not tested or supported by this release.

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

For exact reproduction of the Python package versions used to validate
TVEroder 1.0.0, install the combined runtime and test environment instead:

```bash
python -m pip install -r requirements-release.txt
```

`requirements-release.txt` records the complete Python 3.10.12 validation
environment. The shorter `requirements.txt` and `requirements-dev.txt` files
remain the flexible dependency lists for ongoing development.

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

Model output can be controlled from `models/<model_name>/config.yaml` with:

```yaml
numerics:
  output_mode: final      # final, all, or interval
  output_interval: 50     # required only for interval output
```

`final` writes only the final model state as 2D grids. `all` writes every model
step with a `time` dimension. `interval` writes every `output_interval` steps
and always includes the final step, which is useful for long time-evolution
examples. The older `print_all_time_steps` flag is still recognized when
`output_mode` is not set.

For a single run, the shell script can override the config:

```bash
./runmodel.sh --model template --output-mode interval --output-interval 50
./runmodel.sh --model template --output-mode final
```

Models with named scenario files can select one without replacing
`config.yaml`, for example:

```bash
PYTHON_BIN=.venv/bin/python ./runmodel.sh --model kangerlussuaq \
  --config-file config-netcdf-zero-basal.yaml
```

The equivalent manual steps are:

```bash
python makeInputgrids.py --model template

cd models/template
python makeMeltwater.py
cd ../..

python runmodel.py --model template
```

### File-backed model domains

Models can derive their grid geometry, bed topography, and ice thickness from
a committed NetCDF dataset instead of generating them from YAML dimensions.
Configure the model with:

```yaml
grid:
  input_mode: netcdf
  source_file: data/domain.nc
  topography_variable: topography
  ice_thickness_variable: ice_thickness
  x_coordinate: x
  y_coordinate: y
  normalize_coordinates: true
  mask_ice_free_cells: true
```

The source must contain regular, monotonic one-dimensional `x` and `y`
coordinates in metres and finite `(y, x)` topography and nonnegative ice
thickness. Descending coordinates are reordered during import. Grid shape,
spacing, and extent are derived from those coordinates.
The generated solver coordinates start at zero, while original projected
coordinates and available two-dimensional longitude and latitude are retained
as auxiliary coordinates.

`makeInputgrids.py` initializes `input_D15.nc` from the configured
`TunnelEroder.D15` value (metres). For NetCDF geometry inputs, an optional
`d15(y, x)` variable in `grid.source_file` takes precedence and is copied to
`input_D15.nc`; the YAML value remains the fallback when the variable is
absent. Set `grid.d15_variable` only when the source uses a different variable
name; a requested but missing variable is an error. The source field must have
matching coordinates, metre units, and finite, positive values on ice-covered
cells. Ice-free cells are set to zero in the imported field. The solver always
reads the resulting NetCDF grid. The Kangerlussuaq spatial-D15 example is a
synthetic demonstration, not an observed sediment map.

With `mask_ice_free_cells: true`, zero-thickness cells are inactive routing
nodes and adjacent ice-covered cells act as margin outlets. Existing generated
examples retain their legacy rectangular routing behavior unless this option
is enabled.

Surface and basal melt can independently come from configuration or a NetCDF
on the imported geometry grid. For example:

```yaml
meltwater:
  source_file: data/domain_with_melt.nc
  surface_input_type: netcdf
  surface_melt_variable: surface_melt_rate
  basal_input_type: netcdf
  basal_melt_variable: basal_melt_rate
```

Existing `moulin` and `distributed` surface inputs remain available. Basal melt
defaults to the uniform configured `bmr` when `basal_input_type` is omitted.
NetCDF melt-rate units must be convertible to metres per second, coordinates
must match the imported geometry, and negative rates are rejected because
basal freezing is not yet modeled.

The model writes output to:

```text
models/template/output/outputfile.nc
```

## Output Variables

The following definitions are the authoritative output contract for every
model. Rates and state variables other than `erosion_depth` describe the saved
model timestep; `erosion_depth` accumulates bed elevation change from the
initial condition.

| Variable | Units | Definition |
| --- | --- | --- |
| `erosion_rate` | m s-1 | Gross channel-scale erosion rate at routed cells, before deposition, the sediment-flux ceiling, and channel-footprint mapping. |
| `deposition_rate` | m s-1 | Gross channel-scale deposition rate at routed cells, before channel-footprint mapping and deposition-mode rules. |
| `net_change` | m s-1 | Signed raster-cell bed-change rate actually applied after the sediment-flux ceiling, channel-footprint mapping, overlapping-cell contributions, and deposition-mode rules. Positive values lower the bed; negative values aggrade it. |
| `erosion_depth` | m | Cumulative `initial bed elevation - current bed elevation`. Positive values indicate cumulative lowering. Values can be negative with `allow_aggradation`. |
| `subglacial_discharge` | m3 s-1 | Routed subglacial water discharge for the saved timestep. |
| `slope` | dimensionless | Magnitude of hydraulic-head slope along the effective downstream routing direction. |
| `width` | m | Full modeled channel width after applying `Wmax`. |

With `output_mode: final`, the output has no time dimension: all instantaneous
fields are from the final modeled timestep and `erosion_depth` is cumulative
through that timestep. With `all` or `interval`, each saved snapshot follows
the same definitions. The `model_step` coordinate stores the zero-based model
iteration, and the current `time` coordinate is `model_step * dt` seconds.

In particular, `net_change` is not generally equal to `erosion_rate -
deposition_rate`. See `docs/deposition-semantics.md` for the footprint and
deposition rules that produce the applied raster-cell rate.

Numerical time control is configured with:

```yaml
numerics:
  nsteps: 10  # number of model time steps
  dt: 1       # seconds per time step
  maintain_fixed_ice_surface: true
  deposition_mode: "cap_initial_bed"
```

The total modeled duration is `nsteps * dt` seconds.

By default, `maintain_fixed_ice_surface` is true. When erosion lowers the bed,
the local ice thickness increases by the same amount before hydraulic potential
is recalculated. Set the flag to false only for diagnostic comparisons that
intentionally keep the initial ice thickness unchanged.

The `deposition_mode` option controls how negative applied net erosion modifies
the bed:

- `"zero_deposition"` suppresses aggradation and applies erosion only.
- `"cap_initial_bed"` lets deposition refill eroded cells, but not above the
  initial bed elevation. This is the default behavior.
- `"allow_aggradation"` lets deposition raise the bed above its initial
  elevation for diagnostic tests.

The sediment-flux ceiling uses `eta`, the fraction of channel bed actively
eroding over the concentration length scale. Thus, the maximum net erosion
rate is:

```text
e_net_max = c_bar * Q / (eta * W * L_conc * (1 - poro))
```

All included configs use `eta: 1.0` by default.

For diagnostic comparisons, `runmodel.sh` can override these settings without
editing the canonical config:

```bash
PYTHON_BIN=.venv/bin/python ./runmodel.sh \
  --model concept_single_moulin_flat \
  --no-inspect \
  --deposition-mode allow_aggradation \
  --output-folder output_allow_aggradation
```

Publication figures can be generated from the same diagnostic folder with:

```bash
.venv/bin/python makePublicationFigures.py \
  --model concept_single_moulin_flat \
  --output-folder output_allow_aggradation
```

## Ice Thickness And Isostatic Depression

Input grids are built from an initial basal topography and a simple
one-dimensional ice profile. A local Airy-style isostatic correction depresses
the bed under the ice load. The physically meaningful depression ratio is
computed from the density ratio:

```text
isostatic_depression_ratio = rho_ice / rho_mantle
```

With the default values in the model configs, `rho_ice = 920 kg m-3` and
`rho_mantle = 3300 kg m-3`, the final bed depression is about 28% of the final
ice thickness. The code derives the internal preload factor from this ratio, so
users should adjust the density values rather than an opaque loading constant.

## Channel Footprint Mapping

The Parker-Walder erosion calculation gives a channel-scale net erosion rate.
TVEroder maps that finite-width channel footprint onto the raster grid before
updating bed elevation.

For channels narrower than one grid cell, the rate is scaled by the fraction of
the cell occupied by the channel. For channels wider than one grid cell, the
model computes the exact overlap length between the cross-channel transect and
each regular grid cell. Fully covered center cells receive the full
channel-scale net erosion rate, while side cells receive the corresponding
partial-cell fraction.

The cross-channel transect orientation is configured independently of the
Fastscapelib routing used for discharge accumulation. The default is:

```yaml
TunnelEroder:
  channel_orientation: 'routing_path'
  orientation_downstream_cells: 1
```

`routing_path` orients the width perpendicular to a downstream path tangent
traced through the primary receiver for `orientation_downstream_cells` cells.
`hydraulic_gradient` is also available; it orients the channel width
perpendicular to the local negative hydraulic-head gradient, falling back to the
downstream receiver path where needed.

## Manuscript Example Models And Figures

The `models/` directory includes conceptual examples developed for the
in-preparation GMD manuscript cited above:

- `concept_single_moulin_flat`: focused single-moulin forcing over a flat bed.
- `concept_distributed_melt_flat`: distributed surface melt forcing over a flat bed.
- `concept_multiple_moulins_d8`: multiple moulins routed with single-flow D8 routing.
- `concept_multiple_moulins_multiflow`: the same moulins routed with multi-flow routing.
- `concept_multiple_moulins_multiflow_rough_bed`: multiple moulins routed with multi-flow routing over rough basal topography.
- `concept_single_moulin_rough_bed`: focused single-moulin forcing over rough basal topography.
- `concept_flow_capture_time_evolution`: single moulin over a two-trough bed designed to test flow capture through erosion feedback.

It also includes small physics demonstration models based on the template grid:

- `physics_width_narrow`: `Wmax` less than grid spacing.
- `physics_width_wide`: `Wmax` greater than grid spacing.
- `physics_grain_fine`: fine grain-size end member.
- `physics_grain_coarse`: coarse grain-size end member.
- `physics_concentration_low`: strong sediment-flux cap from low `c_bar`.
- `physics_concentration_high`: weaker sediment-flux cap from high `c_bar`.
- `physics_deposition_zero`: one-step mixed erosion/deposition physics with
  negative net change suppressed.
- `physics_deposition_cap_initial_bed`: the same physics with aggradation
  capped at the initial bed elevation.
- `physics_deposition_allow_aggradation`: the same physics with unrestricted
  aggradation.
- `physics_unconstrained`: effectively unconstrained width and sediment-flux cap.

Run any manuscript example with:

```bash
PYTHON_BIN=.venv/bin/python ./runmodel.sh --model <model_name>
```

Run all discovered physics examples and generate publication figures with:

```bash
PYTHON_BIN=.venv/bin/python ./run_physics_examples.sh
```

By default this runs every `models/physics_*` directory, skips inspection, and
writes publication figures. Useful options include:

```bash
./run_physics_examples.sh --list
./run_physics_examples.sh --dry-run
./run_physics_examples.sh --no-figures
./run_physics_examples.sh --inspect
```

Run all discovered conceptual examples and generate publication figures with:

```bash
PYTHON_BIN=.venv/bin/python ./run_conceptual_examples.sh
```

By default this runs every `models/concept_*` directory, skips inspection, and
writes publication figures. Useful options include:

```bash
./run_conceptual_examples.sh --list
./run_conceptual_examples.sh --dry-run
./run_conceptual_examples.sh --no-figures
./run_conceptual_examples.sh --inspect
```

`makePublicationFigures.py` generates the maps used to prepare figures for
*TVEroder: a new tunnel valley erosion model -- Theory and concepts*. It can
also be used to produce consistently styled figures for additional TVEroder
runs. Generate single-panel maps after a model run with:

```bash
.venv/bin/python makePublicationFigures.py --model <model_name>
```

The same script can generate figures for all conceptual or physics examples
that already have model output:

```bash
.venv/bin/python makePublicationFigures.py --group conceptual
.venv/bin/python makePublicationFigures.py --group physics
```

For models that write time-dependent output with `output_mode: all` or
`output_mode: interval`, generate time-evolution discharge and erosion-depth
maps with:

```bash
.venv/bin/python makePublicationFigures.py --model <model_name> --time-panel 4
```

Figures are written as PNG and PDF files to:

```text
models/<model_name>/output/publication/
```

Time-evolution figures are written to:

```text
models/<model_name>/output/publication_time/
```

If `numerics.diagnostics` is set to `true` in `models/template/config.yaml`,
diagnostic figures are written to:

```text
models/template/output/diagnostics/
```

## Regional Model Example

`models/kangerlussuaq` is a repository example for running TVEroder on a
regional, file-backed domain. It is **not** one of the examples presented in
the manuscript. Its NetCDF inputs supply the model domain, present-day bed
topography, ice thickness, and distributed meltwater forcing. The default
configuration uses a constant `1.0e-8 m/s` surface melt field and spatially
varying basal melt remapped from the updated GEUS Greenland product; a
zero-basal control is also available. The scenarios run for one year with
hourly time steps.

The usual grain-size input is the single configured D15 value. A separate
NetCDF and configuration demonstrate an optional, synthetic spatial D15 field;
they do not represent measured regional sediment data. See the
[Kangerlussuaq model README](models/kangerlussuaq/README.md) for scenario
commands, input provenance, masking, and regeneration instructions.

## Run Tests

From the repository root, with the virtual environment activated:

```bash
python -m pytest -q
```

The default test command runs the fast test suite. This includes:

- workflow and plotting smoke tests in `tests/test_template_workflow.py`;
- frozen numerical-regression tests for the physics examples and the short
  conceptual examples in `tests/test_model_regression.py`.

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

The numerical-regression tests compare new model outputs against frozen
baselines in:

```text
tests/baselines/
```

The stored baselines include compact JSON output summaries, compressed NumPy
arrays for the main output fields, and selected CSV profiles for the long
flow-capture model. NetCDF output files are not stored as baselines.

The long `concept_flow_capture_time_evolution` regression is marked as slow and
is skipped by the default test command. Run it explicitly with:

```bash
python -m pytest -m slow tests/test_model_regression.py
```

After an intentional physics or model-configuration change, regenerate the
frozen baselines from the current model outputs with:

```bash
python freezeModelBaselines.py --group all
```

Review the resulting changes under `tests/baselines/` before committing them.

Additional documentation:

- `docs/paper-examples.md` describes the conceptual and physics example models
  used for the paper figures.
- `docs/deposition-semantics.md` explains how signed erosion and deposition
  contributions are combined and how `deposition_mode` changes bed updates.
- `docs/regression-baselines.md` explains the frozen baseline workflow used to
  protect the paper-example numerical outputs.

## License

Copyright © 2026 Gustav Jungdal-Olesen and Denis Cohen-Corticchiato.

TVEroder software is distributed under the GNU General Public License,
version 2 only (`GPL-2.0-only`). See [LICENSE](LICENSE) for the full terms.

The bundled regional NetCDF files contain material derived from third-party
data sources and retain their source-specific reuse and attribution terms.
See [THIRD_PARTY_DATA.md](THIRD_PARTY_DATA.md) and the
[Kangerlussuaq model README](models/kangerlussuaq/README.md#source-attribution-and-use)
for details.
