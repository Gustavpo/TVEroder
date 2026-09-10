# Paper Example Models

The repository includes synthetic publication-oriented model setups and a
regional file-backed example:

- conceptual examples that illustrate how water-input geometry, routing mode,
  and bed roughness affect subglacial discharge and erosion patterns;
- small physics examples that isolate individual model controls on the template
  grid.
- a Kangerlussuaq example whose domain, bed topography, and ice thickness come
  directly from a supplied NetCDF dataset.

All examples live as flat model directories under `models/` and can be run with
the same command-line workflow.

## Running Examples

Run a single example from the repository root:

```bash
PYTHON_BIN=.venv/bin/python ./runmodel.sh --model <model_name>
```

Run all physics examples and generate publication figures:

```bash
PYTHON_BIN=.venv/bin/python ./run_physics_examples.sh
```

Run all conceptual examples and generate publication figures:

```bash
PYTHON_BIN=.venv/bin/python ./run_conceptual_examples.sh
```

Publication figures can also be regenerated from existing model outputs:

```bash
.venv/bin/python makePublicationFigures.py --group physics
.venv/bin/python makePublicationFigures.py --group conceptual
.venv/bin/python makePublicationFigures.py --model <model_name>
```

## Regional File-backed Model

### `kangerlussuaq`

This example reads `models/kangerlussuaq/data/Kangerlussuaq_66.88N_51.00W.nc`
instead of constructing its domain and geometry from `grid.Lx`, `grid.Ly`, and
`grid.topo_type`. The file supplies a 109 by 433 regular grid at 463 m spacing,
present-day sub-ice bed topography, ice thickness, projected coordinates, and
two-dimensional longitude and latitude.

The input workflow normalizes solver coordinates to a local origin while
preserving the source projected and geographic coordinates. Ice-free cells are
excluded from flow routing, and neighboring ice-covered cells are treated as
margin outlets.

The example uses distributed surface melt and runs for one year with hourly
time steps. Its current reproducibly generated forcing NetCDF contains
`surface_melt_rate = 1.0e-8 m/s` over the ice and spatially varying basal melt
remapped from the updated GEUS Greenland product. The earlier constant-forcing
file with zero basal melt remains as a control. See the model-local README for
source provenance, interpolation, mask handling, and regeneration details.
The surface melt rate and physical parameters should be reviewed before
results are incorporated into the manuscript.

Single-panel figures are written to:

```text
models/<model_name>/output/publication/
```

For models that save time-dependent output, time-panel figures are written to:

```text
models/<model_name>/output/publication_time/
```

## Conceptual Models

The conceptual examples use large synthetic domains and are intended to show
first-order routing and forcing behavior.

Most short conceptual examples use:

```text
grid: 20 km x 100 km
dx = dy = 100 m
D15 = 0.1 mm
c_bar = 0.01
Wmax = 1000 m
L_conc = 1000 m
channel_orientation = routing_path
nsteps = 10
dt = 1 s
deposition_mode = cap_initial_bed
```

### `concept_single_moulin_flat`

Single moulin over a flat bed.

Key settings:

```text
topography = flat
surface_input_type = moulin
moulin_discharge = 20 m3/s
routing = single-flow
```

This is the simplest focused-input conceptual baseline.

### `concept_distributed_melt_flat`

Distributed surface melt over a flat bed.

Key settings:

```text
topography = flat
surface_input_type = distributed
surface_melt_rate = 1.0e-8 m/s
routing = single-flow
```

The distributed melt rate is applied directly over ice-covered cells. It is
chosen so the integrated downstream flux is comparable to the 20 m3/s
single-moulin examples.

### `concept_multiple_moulins_d8`

Four moulins over a flat bed with single-flow routing.

Key settings:

```text
topography = flat
surface_input_type = moulin
number_of_moulins = 4
moulin_discharge = 20 m3/s per moulin
routing = single-flow
```

This example isolates the effect of multiple focused water inputs when each
cell routes to one receiver.

### `concept_multiple_moulins_multiflow`

Four moulins over a flat bed with multi-flow routing.

Key settings:

```text
topography = flat
surface_input_type = moulin
number_of_moulins = 4
moulin_discharge = 20 m3/s per moulin
routing = multi-flow
```

Comparing this model with `concept_multiple_moulins_d8` shows how multi-flow
routing distributes discharge across a broader drainage pattern.

### `concept_multiple_moulins_multiflow_rough_bed`

Four moulins with multi-flow routing over rough gaussian basal topography.

Key settings:

```text
topography = gaussian
surface_input_type = moulin
number_of_moulins = 4
moulin_discharge = 20 m3/s per moulin
routing = multi-flow
```

This combines distributed routing pathways from multi-flow routing with basal
roughness, producing more spatially complex discharge and erosion patterns than
the flat-bed equivalent.

### `concept_single_moulin_rough_bed`

Single moulin over rough gaussian basal topography.

Key settings:

```text
topography = gaussian
surface_input_type = moulin
moulin_discharge = 20 m3/s
routing = single-flow
```

This isolates the effect of rough basal topography for the single focused-input
case.

### `concept_flow_capture_time_evolution`

Long time-evolution example over a synthetic two-trough bed. It is designed to
illustrate erosion feedback and flow capture: erosion can deepen one branch,
redirect discharge, and reduce flow in a formerly active branch.

Key settings:

```text
grid: 12 km x 40 km
dx = dy = 100 m
topography = two_trough
surface_input_type = moulin
moulin_discharge = 20 m3/s
routing = multi-flow
c_bar = 0.02
Wmax = 1000 m
L_conc = 500 m
nsteps = 20000
dt = 21600 s
output_mode = interval
output_interval = 200
deposition_mode = zero_deposition
```

This model is intentionally longer and more expensive than the other conceptual
examples. It writes sparse time output so publication figures can show the
evolving discharge and erosion fields without storing every timestep.

Generate time-panel figures with:

```bash
.venv/bin/python makePublicationFigures.py \
  --model concept_flow_capture_time_evolution \
  --time-panel 8
```

## Physics Demonstration Models

The physics examples use a small template-scale grid:

```text
grid: 1.2 km x 2.0 km
dx = dy = 100 m
topography = flat
surface_input_type = moulin
moulin_discharge = 20 m3/s
nsteps = 1
dt = 1 s
channel_orientation = routing_path
```

They are intended to isolate one physical or numerical control at a time.

### Width Controls

```text
physics_width_narrow
physics_width_wide
```

`physics_width_narrow` uses:

```text
Wmax = 50 m
```

Because `Wmax` is smaller than grid spacing, the modeled channel remains
sub-grid and the applied erosion rate is scaled by the channel footprint
fraction within the center cell.

`physics_width_wide` uses:

```text
Wmax = 1000 m
```

This allows channel widths larger than grid spacing. The channel footprint is
rasterized laterally across intersected grid cells.

### Grain-Size Controls

```text
physics_grain_fine
physics_grain_coarse
```

`physics_grain_fine` uses:

```text
D15 = 0.08 mm
```

`physics_grain_coarse` uses:

```text
D15 = 0.30 mm
```

These examples show sensitivity to the grain-size parameter in the
Parker-Walder erosion calculation.

### Sediment-Concentration Controls

```text
physics_concentration_low
physics_concentration_high
```

`physics_concentration_low` uses:

```text
c_bar = 0.002
```

`physics_concentration_high` uses:

```text
c_bar = 0.02
```

These examples demonstrate the sediment-flux ceiling. Larger `c_bar` permits a
larger sediment flux and therefore a larger capped net erosion rate, all else
equal.

### Deposition-Mode Controls

```text
physics_deposition_zero
physics_deposition_cap_initial_bed
physics_deposition_allow_aggradation
```

These examples use the same one-step physical setup but different
`deposition_mode` values:

```text
zero_deposition
cap_initial_bed
allow_aggradation
```

They are designed to exercise cells with both positive and negative raw
erosion-minus-deposition balance. See `docs/deposition-semantics.md` for the
meaning of each mode and the distinction between raw erosion balance and
grid-applied `net_change`.

### Unconstrained End Member

```text
physics_unconstrained
```

This example uses:

```text
Wmax = 1000000000 m
c_bar = 0.05
L_conc = 0.001 m
```

It is an effectively unconstrained Parker-Walder end member for comparison
against width-limited and sediment-flux-limited cases.

## Interpreting Example Output

Publication figures include maps of input geometry, water input, hydraulic
head, discharge, slope, width, erosion rate, deposition rate, grid-applied net
change, and cumulative erosion depth.

The `net_change` field is the bed-change rate after finite-width mapping and
`deposition_mode` rules have been applied. It is not always identical to the
raw difference `erosion_rate - deposition_rate`. For details, see:

```text
docs/deposition-semantics.md
```

Numerical reference outputs for these examples are frozen under
`tests/baselines/` and checked by regression tests. For details, see:

```text
docs/regression-baselines.md
```
