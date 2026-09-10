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

The example uses spatially uniform distributed surface melt over ice-covered
cells and runs for one year with hourly time steps. The current melt rate and
physical parameters should still be reviewed before using results in the
manuscript.

A future domain dataset may supply spatially varying surface and basal melt
rates alongside geometry. The file-backed input design should be extended to
import those optional fields when present, while retaining configuration-based
forcing as the fallback.

The NetCDF metadata attributes the geometry to GEBCO 2026 and includes source
citations. Verify citation wording, DOI information, and redistribution terms
against the source dataset documentation before publishing or distributing a
code archive.
