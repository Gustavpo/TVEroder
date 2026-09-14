# Erosion And Deposition Semantics

TVEroder computes a signed grid-applied bed-change rate, `net_change`, from the
Parker-Walder erosion and deposition terms. Positive `net_change` lowers the
bed. Negative `net_change` represents aggradation.

The model distinguishes between:

- gross channel-scale erosion and deposition rates computed at routed cells;
- signed channel-scale net rates after the sediment-flux ceiling;
- the raster-cell bed-change rate applied after all channel-footprint
  contributions affecting that cell have been combined for the timestep.

This distinction matters most when the modeled channel is wider than one grid
cell. In that case, the channel footprint is rasterized onto the regular grid,
and several channel transects can contribute to the same cell during one
timestep.

## Deposition Modes

The `numerics.deposition_mode` config option controls how negative applied net
erosion modifies the bed:

```yaml
numerics:
  deposition_mode: "cap_initial_bed"
```

Available values are:

```text
zero_deposition
cap_initial_bed
allow_aggradation
```

### `zero_deposition`

`zero_deposition` is an idealized erosion-only mode. Negative net-change
contributions are ignored before they are accumulated into raster cells. If a
cell receives multiple positive contributions during the same timestep, the
largest positive contribution is retained.

Use this mode for conceptual experiments where the intent is to isolate erosion
feedback without allowing aggradation.

### `cap_initial_bed`

`cap_initial_bed` is the default mode. Signed erosion and deposition
contributions are summed within each timestep. If the resulting bed change is
depositional, the bed can aggrade only up to its initial elevation. It cannot
rise above the initial bed surface.

This mode allows sediment to refill cells that have previously eroded while
preventing artificial construction of bed highs above the starting geometry.

### `allow_aggradation`

`allow_aggradation` sums signed contributions in the same way as
`cap_initial_bed`, but deposition is not capped by the initial bed elevation.
The bed may aggrade above its starting elevation.

This mode is useful for diagnostic and exploratory tests of the sediment
balance. It is not the default behavior.

## Combining Cell Contributions

For `cap_initial_bed` and `allow_aggradation`, all signed contributions to a
raster cell are added before the bed is updated:

```text
final cell bed-change rate = sum(all signed rate contributions during the timestep)
```

This means erosion and deposition contributions can cancel. If the sum is
positive, the cell has net erosion. If the sum is negative, the cell has net
deposition, subject to the selected cap behavior.

For `zero_deposition`, the model instead applies:

```text
final cell bed-change rate = max(positive rate contributions)
```

Negative contributions are ignored in this mode by design.

## Narrow And Wide Channels

For channels narrower than a grid cell, TVEroder scales the channel-scale rate
by the fraction of the cell occupied by the channel. For channels wider than a
grid cell, TVEroder rasterizes a cross-channel footprint and distributes the
channel-scale rate across covered cells.

The wide-channel rasterization can affect:

- the routed center cell;
- neighboring side cells covered by the channel width;
- cells reached by overlapping channel footprints from nearby routed cells.

For signed modes, all of these contributions are summed. For
`zero_deposition`, only the largest positive contribution is retained.

## Choosing A Mode

Use `cap_initial_bed` for most physical simulations. It permits deposition into
previously eroded cells while keeping the initial bed as an upper bound.

Use `zero_deposition` for deliberately erosion-only conceptual experiments or
for comparisons with older idealized behavior.

Use `allow_aggradation` when testing the sediment balance or exploring whether
the model predicts aggradation above the initial bed.

## Interpreting Outputs

The main README's [output-variable table](../README.md#output-variables) is the
authoritative definition of variable units and spatial and temporal meaning.

`net_change` is the grid-applied signed rate after width mapping and
deposition-mode rules have been applied. It is not simply the raw local
difference `erosion_rate - deposition_rate`.

For example, a model can have negative values of `erosion_rate -
deposition_rate` but still show no negative `net_change` if
`deposition_mode: "cap_initial_bed"` is used and the bed has not yet eroded
below its initial elevation.

For `output_mode: final`, `erosion_rate`, `deposition_rate`, `net_change`,
`subglacial_discharge`, `slope`, and `width` describe the final modeled
timestep. `erosion_depth` is cumulative and is calculated as initial bed
elevation minus current bed elevation. Consequently, despite its name,
`erosion_depth` can be negative where `allow_aggradation` raises the bed above
its initial elevation. The same instantaneous-versus-cumulative distinction
applies to every saved snapshot under `output_mode: all` or `interval`.
