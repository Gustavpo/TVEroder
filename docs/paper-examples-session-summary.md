# Paper Examples Session Summary

Created: 2026-06-29

## Purpose

This session shifted the repository from integration/refactoring work toward
publication-oriented model examples and small physics demonstrations. The main
goals were to:

- make meltwater forcing semantics explicit,
- add paper-scale examples described in the manuscript draft,
- add small template-scale examples that isolate core physics controls,
- improve finite-width channel rasterization,
- make channel-width orientation configurable without changing Fastscapelib
  routing.

## Current Branch State

Relevant commits created during this work:

```text
030584d Support explicit meltwater forcing modes
5f4a39f Add paper and physics example models
96898dd Use exact overlap for wide-channel rasterization
0cb1c00 Add configurable channel orientation
```

At the end of the session, the only untracked paths were local/session material:

```text
.codex/
tmp/
```

Generated model artifacts remain ignored under model `input/` and `output/`
directories.

## Meltwater Forcing Changes

The ambiguous `meltwater.smr` key was removed. New configs use explicit forcing
keys:

```yaml
meltwater:
  surface_input_type: 'moulin'
  moulin_discharge: 20.0 # m3/s per moulin
```

or:

```yaml
meltwater:
  surface_input_type: 'distributed'
  surface_melt_rate: 1.0e-8 # m/s over ice-covered cells
```

For moulin forcing:

- `moulin_discharge` may be a scalar applied to every moulin.
- `moulin_discharge` may also be a list matching the moulin coordinate lists.
- `number_of_moulins`, `moulin_position_x`, `moulin_position_y`, and list-valued
  `moulin_discharge` must have matching lengths.
- Each moulin discharge is converted to the model's surface melt grid by
  dividing by cell area: `q_moulin / (dx * dy)`.

For distributed forcing:

- `surface_melt_rate` is already a rate in `m/s`.
- It is applied directly to cells where `input_icethickness.nc > 0`.
- No cell-area division is applied.

The model-local `makeMeltwater.py` scripts now support:

- single moulin,
- multiple moulins,
- scalar per-moulin discharge,
- list-valued per-moulin discharge,
- distributed surface melt rate.

`models/template/inspectModel.py` now reads the generated
`input/input_smeltrate.nc` instead of reconstructing a single moulin internally.

## Time-Stepping Schema Change

The numerical config keys were renamed for clarity:

```yaml
numerics:
  nsteps: 10
  dt: 1
```

Meaning:

- `nsteps`: number of model time steps / loop iterations.
- `dt`: seconds per time step.
- total modeled duration is `nsteps * dt` seconds.

This replaced the previous misleading names:

```yaml
runtime
timestep
```

Code and tests now use `nsteps` and `dt` throughout.

## Paper Example Models

The paper-oriented examples are flat model directories under `models/` so they
continue to work with the existing CLI:

```bash
PYTHON_BIN=.venv/bin/python ./runmodel.sh --model <model_name>
```

### `concept_single_moulin_flat`

Flat-bed single-moulin baseline. This replaced the former `experiment1` name.

Main characteristics:

- grid: `20 km x 100 km`, `dx = dy = 100 m`
- topography: flat
- forcing: one moulin
- `moulin_discharge: 20.0 m3/s`
- routing: single-flow

### `concept_distributed_melt_flat`

Flat-bed distributed water input.

Main characteristics:

- same large synthetic grid as `concept_single_moulin_flat`
- topography: flat
- forcing: uniform distributed surface melt over ice-covered cells
- `surface_melt_rate: 1.0e-8 m/s`, about `0.86 mm/day`
- total input is about `20.1 m3/s` on the current grid
- routing: single-flow

### `concept_multiple_moulins_d8`

Four-moulin forcing with single-flow routing.

Main characteristics:

- same large synthetic grid
- four fixed moulins
- `moulin_discharge: 20.0 m3/s` per moulin
- total moulin input: `80 m3/s`
- routing: single-flow

### `concept_multiple_moulins_multiflow`

Same forcing as `concept_multiple_moulins_d8`, but using multi-flow routing.

Main characteristics:

- four fixed moulins
- `moulin_discharge: 20.0 m3/s` per moulin
- total moulin input: `80 m3/s`
- routing: multi-flow

### `concept_multiple_moulins_multiflow_rough_bed`

Same four-moulin multi-flow forcing as `concept_multiple_moulins_multiflow`,
but over perturbed gaussian basal topography.

Main characteristics:

- same large synthetic grid
- topography: gaussian
- `mean: 0.0`
- `stdev: 5.0`
- four fixed moulins
- `moulin_discharge: 20.0 m3/s` per moulin
- total moulin input: `80 m3/s`
- routing: multi-flow

### `concept_single_moulin_rough_bed`

Single-moulin forcing over perturbed gaussian basal topography.

Main characteristics:

- same large synthetic grid
- topography: gaussian
- `mean: 0.0`
- `stdev: 5.0`
- one moulin with `20.0 m3/s`
- routing: single-flow

### `concept_flow_capture_time_evolution`

Single-moulin multi-flow experiment over a synthetic two-trough bed designed to
test whether erosion feedback can capture flow into one path and abandon a
formerly active path.

Main characteristics:

- grid: `12 km x 40 km`, `dx = dy = 100 m`
- topography: `two_trough`
- troughs diverge downstream from the moulin position
- one moulin at `(6000, 5000) m`
- `moulin_discharge: 20.0 m3/s`
- routing: multi-flow
- `c_bar: 0.02`
- `Wmax: 1000`
- `L_conc: 500 m`
- `nsteps: 5000`
- `dt: 3600 s`
- `output_mode: interval`
- `output_interval: 50`
- final output step is also saved

## Physics Demonstration Models

Small physics models were added under `models/physics_*`. These are based on the
template grid and are intended to isolate one parameter pair at a time.

All use:

- grid: `1.2 km x 2.0 km`, `dx = dy = 100 m`
- topography: flat
- one moulin at the template position
- `moulin_discharge: 20.0 m3/s`
- `nsteps: 1`
- `dt: 1`

### Width Pair

```text
physics_width_narrow
physics_width_wide
```

`physics_width_narrow`:

```yaml
Wmax: 50.0
```

This is less than grid spacing, so channels remain sub-grid in width and
erosion is scaled by channel footprint fraction within the center cell.

`physics_width_wide`:

```yaml
Wmax: 1000.0
```

This allows channels wider than grid spacing. Erosion is mapped laterally across
all grid cells intersected by the channel-width transect.

### Grain-Size Pair

```text
physics_grain_fine
physics_grain_coarse
```

`physics_grain_fine`:

```yaml
D15: 0.08e-3
```

`physics_grain_coarse`:

```yaml
D15: 0.30e-3
```

These span the approximate Parker-Walder grain-size range discussed in the
manuscript.

### Sediment-Concentration Pair

```text
physics_concentration_low
physics_concentration_high
```

`physics_concentration_low`:

```yaml
c_bar: 0.002
```

`physics_concentration_high`:

```yaml
c_bar: 0.02
```

These demonstrate the sediment-flux cap. In the latest checked run, total
positive net erosion differed by a factor of 10 between the low and high
concentration cases.

### Unconstrained End Member

```text
physics_unconstrained
```

This model uses the template-scale setup with very large `Wmax`, elevated
`c_bar`, and very small `L_conc`:

```yaml
Wmax: 1000000000.0
c_bar: 0.05
L_conc: 0.001
```

It is intended as an effectively unconstrained Parker-Walder end member for
comparison against the width-limited and sediment-cap-limited physics examples.
Very high `c_bar` alone is not appropriate because it also increases deposition;
the small `L_conc` is what makes the sediment-flux cap nonlimiting here.

## Channel Footprint Rasterization

The model computes a channel-scale net erosion rate:

```python
net_erosion = min(E - D, e_net_max)
```

where:

```text
e_net_max = Q * c_bar / (eta * W * L_conc * (1 - poro))
```

This channel-scale rate must be mapped onto the regular raster grid before bed
elevation is updated.

For narrow channels:

- if `W <= dx`, the center cell receives the channel-scale rate multiplied by
  the footprint fraction `W / dx`.

For wide channels:

- if `W > dx`, the model builds a cross-channel transect perpendicular to the
  channel flow direction,
- computes exact segment-cell overlap lengths between that transect and the
  regular grid,
- assigns each intersected cell:

```text
cell net_change = channel net_erosion * min(overlap_length / dx, 1)
```

This replaced the previous sample-based approximation. The important verified
behavior is:

- fully covered center cells receive exactly `e_net_max` when sediment-cap
  limited,
- side cells receive partial fractions,
- the `physics_width_wide` centerline satisfies `center net_change == e_net_max`
  to floating-point roundoff.

The exact overlap logic lives in:

```text
src/TVEroder.py
```

Function:

```python
rasterize_segment_overlap_weights(...)
```

It is used inside `TunnelEroder` when processing `wide_mask` cells.

## Channel-Width Orientation

Fastscapelib routing remains the authoritative routing/discharge calculation.
The new orientation options affect only the direction of the cross-channel
transect used to map finite channel width onto the raster grid.

All configs currently default to:

```yaml
TunnelEroder:
  channel_orientation: 'routing_path'
  orientation_downstream_cells: 1
```

Supported options:

### `routing_path`

Traces the primary downstream receiver path for
`orientation_downstream_cells` cells and uses that path tangent as the
downstream channel direction. The cross-channel transect is perpendicular to
that direction.

With:

```yaml
orientation_downstream_cells: 1
```

this is equivalent to one-cell downstream receiver orientation.

Larger values can smooth cell-to-cell direction jitter in the width-orientation
field without changing routing itself.

### `hydraulic_gradient`

Uses the local negative hydraulic-head gradient as the downstream channel
direction, with receiver-path fallback where the gradient is unusable.

This mode is available for comparison but is no longer the default.

Implementation details:

- receiver-derived vectors are still used for slope projection,
- channel-width orientation is calculated separately,
- routing/discharge accumulation is unchanged.

Relevant functions in `src/TVEroder.py`:

```python
get_primary_downstream_path_direction(...)
get_channel_orientation_vectors(...)
```

## Testing And Validation

The test suite was expanded to cover:

- required config keys for all real model directories and fixture models,
- moulin/distributed forcing config semantics,
- scalar and list-valued `moulin_discharge`,
- distributed `surface_melt_rate`,
- wide-channel grid redistribution,
- exact centerline equality to `e_net_max`,
- routing-path orientation mode,
- sparse interval output and shell-script output-mode overrides,
- publication time-panel selection from saved model steps.

Latest validation command:

```bash
.venv/bin/python -m pytest -q
```

Latest result:

```text
28 passed, 1 warning
```

Known warning:

```text
RuntimeWarning: numpy.ndarray size changed, may indicate binary incompatibility.
```

This warning was already present in the environment and does not currently fail
tests.

Additional manual smoke checks were run on:

```text
physics_width_narrow
physics_width_wide
physics_grain_fine
physics_grain_coarse
physics_concentration_low
physics_concentration_high
physics_unconstrained
concept_multiple_moulins_multiflow
```

using:

```bash
PYTHON_BIN=.venv/bin/python ./runmodel.sh --model <model_name> --no-inspect
```

## Ice Loading And Isostatic Depression

Input-grid generation now exposes the densities used by the simple local
isostasy correction:

```yaml
grid:
  rho_ice: 920.0
  rho_mantle: 3300.0
```

The bed depression ratio is computed as `rho_ice / rho_mantle`, so the default
final depression is about 28% of final ice thickness. The code still derives an
internal preload factor, but users no longer see or configure the formerly
opaque `0.4` factor directly.

## Notes For Future Work

Likely next useful tasks:

- Compare `routing_path` with `orientation_downstream_cells > 1` on gaussian
  topography and multi-flow routing.
- Add a plotting/summary utility to compare physics pairs side by side.
- Consider replacing repeated model-local wrapper scripts with a shared helper
  once the example set is stable.
- Consider adding an explicit planar-slope topography option if slope
  sensitivity needs to be isolated more cleanly than through the synthetic ice
  profile or `k`.
