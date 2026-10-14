# Changelog

This file records notable changes to TVEroder beginning with its first
archived release.

## 1.0.0 - Unreleased

### Model and workflows

- Provide the time-dependent TVEroder model for routing subglacial meltwater
  and calculating tunnel-valley erosion and deposition on regular raster
  grids.
- Provide configuration-driven input generation, model execution, inspection,
  and final, interval, or all-timestep NetCDF output.
- Map finite-width channels onto raster cells using exact transect overlap and
  configurable routing-path or hydraulic-gradient orientation.
- Support fixed-ice-surface evolution, a sediment-flux ceiling, configurable
  maximum channel width, and scalar or spatial D15 grain size.
- Define signed grid-applied bed change through the `zero_deposition`,
  `cap_initial_bed`, and `allow_aggradation` modes documented in
  [deposition semantics](docs/deposition-semantics.md).

### Examples and figures

- Include a runnable template, compact physics demonstrations, conceptual
  manuscript examples, and a long flow-capture experiment.
- Include consistent publication-figure generation for individual models and
  the conceptual and physics example groups.
- Include a file-backed Kangerlussuaq regional demonstration with selectable
  configured, NetCDF, GEUS basal-melt, and synthetic spatial-D15 scenarios.
  This example demonstrates input capabilities and is not a calibrated
  regional prediction.

### Validation and reproducibility

- Protect the physics and conceptual examples with compact frozen numerical
  baselines, including selected states and profiles from the long flow-capture
  experiment.
- Test input generation, model execution, NetCDF contracts, regional geometry
  and forcing, plotting, routing, deposition modes, and numerical baselines.
- Record the exact Python 3.10.12 release-validation environment in
  `requirements-release.txt` and provide a manually triggered Linux release
  validation workflow.

### Documentation and attribution

- Document setup, execution, configuration, output units and temporal meaning,
  example interpretation, deposition behavior, and baseline maintenance.
- Provide software citation metadata and declare the software license as
  `GPL-2.0-only`.
- Record source-specific attribution and reuse terms for the bundled GEBCO- and
  GEUS-derived regional data in
  [the third-party data notice](THIRD_PARTY_DATA.md).
