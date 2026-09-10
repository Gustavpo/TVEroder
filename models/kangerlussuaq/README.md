# Kangerlussuaq Regional Example

This model reads its domain geometry from
`data/Kangerlussuaq_66.88N_51.00W.nc`. Unlike the synthetic examples, grid
shape, spacing, extent, bed topography, and ice thickness are derived from the
NetCDF file rather than generated from YAML grid dimensions.

The source contains present-day sub-ice bedrock topography and ice thickness
on a regular 463 m grid, with projected coordinates and two-dimensional
longitude and latitude. `makeInputgrids.py` normalizes the solver coordinates
to a local origin while retaining the source coordinates and geolocation as
auxiliary coordinates.

Ice-free cells are excluded from the routing domain. Ice-covered cells next to
the ice-free mask are treated as fixed-value margin outlets.

The example runs for one year with hourly time steps. Its current forcing is
read from `data/Kangerlussuaq_66.88N_51.00W_constant_melt.nc`, which contains
`surface_melt_rate = 1.0e-8 m/s` over ice-covered cells and
`basal_melt_rate = 0 m/s`. Regenerate that file from the geometry-only source
with:

```bash
.venv/bin/python models/kangerlussuaq/prepareDomainForcing.py --force
```

The current melt rate and physical parameters should still be reviewed before
using results in the manuscript.

A future forcing file may replace the zero basal field with spatially varying
Greenland basal melt interpolated onto this domain. NetCDF and
configuration-based forcing can be selected independently for surface and
basal inputs.

## Preparing Greenland basal melt

Keep the untouched downloaded dataset outside the repository initially, under
`scratch/analyses/kangerlussuaq/basal-melt/raw/`. Before processing it, record
its variable definitions, CRS, grid, time coverage, units, sign convention,
fill values, ice- versus water-equivalent convention, citation, license, and
redistribution terms.

For a steady one-year experiment, derive a documented annual mean and convert
it explicitly to metres per second. Reproject it to this model's LAEA grid and
remap it conservatively when source cell bounds permit; otherwise use a
justified continuous-field interpolation and quantify the change in integrated
basal flux. Apply the model ice mask, inspect gaps rather than silently filling
them with zero, and reject or explicitly preprocess negative freezing rates
because TVEroder currently accepts nonnegative water inputs only.

Quality control should include maps of the source and remapped fields, coverage
and extrapolation masks, summary statistics, and integrated flux before and
after remapping. Store the processing in a reproducible script and write source
filenames, checksums, units, interpolation method, creation time, citation, and
license information into the derived NetCDF. Run the zero-basal and remapped-
basal cases into distinct output folders for comparison.

The NetCDF metadata attributes the geometry to GEBCO 2026 and includes source
citations. Verify citation wording, DOI information, and redistribution terms
against the source dataset documentation before publishing or distributing a
code archive.
