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
read from `data/Kangerlussuaq_66.88N_51.00W_geus_basal_melt.nc`. The file
contains `surface_melt_rate = 1.0e-8 m/s` over ice-covered cells and a spatially
varying basal melt field derived from the updated GEUS Greenland basal-melt
product. The basal rate is the sum of that file's geothermal (`gfmelt`) and
friction (`fricmelt`) components. The updated source does not contain the
viscous-heating component described for the original 2021 product.

The earlier zero-basal control remains available as
`data/Kangerlussuaq_66.88N_51.00W_constant_melt.nc`. Regenerate it from the
geometry-only source with:

```bash
.venv/bin/python models/kangerlussuaq/prepareDomainForcing.py --force
```

NetCDF and configuration-based forcing can be selected independently for
surface and basal inputs. The current surface melt rate and physical parameters
should still be reviewed before using results in the manuscript.

## Preparing Greenland basal melt

The untouched 225.3 MiB source remains outside the repository at
`scratch/analyses/kangerlussuaq/basal-melt/raw/basalmelt_Karlssonetal2021_updated2022.nc`.
Its published MD5 is `c5503e20e064a5e95dc7042948e4a79f`. The source is on a
1 km polar stereographic grid (EPSG:3413), expresses `gfmelt` and `fricmelt` in
metres per year, and is distributed under CC-BY 4.0 as part of GEUS Dataverse
dataset `doi:10.22008/FK2/PLNUEO`; the individual file DOI is
`doi:10.22008/FK2/PLNUEO/L7USXP`.

Regenerate the repository-sized forcing file with:

```bash
.venv/bin/python models/kangerlussuaq/prepareGeusBasalMelt.py --force
```

`prepareGeusBasalMelt.py` verifies the source checksum, projects the target
longitude and latitude to EPSG:3413, applies mask-normalized bilinear
interpolation, converts rates using 365.25 days per year, and zeros all
ice-free model cells. Of 37,691 ice-covered model cells, 35,331 have full
source support, 596 touch the GEUS valid-data boundary, and 1,764 have no GEUS
support. The last group is assigned zero rather than extrapolating source rates
as far as approximately 40 km across the source mask. The derived file retains
the two components and `basal_melt_source_support` so this choice is explicit
and mappable. The remapped basal input integrates to 4.851 m3/s over the model
ice mask; nearest-neighbor sampling of the same source would give 4.832 m3/s,
a 0.39% difference.

Run the zero-basal and remapped-basal cases into distinct output folders for
comparison. Quality control should include maps of the two components, total
basal melt, source support, and differences in discharge and erosion.

The NetCDF metadata attributes the geometry to GEBCO 2026 and includes source
citations. Verify citation wording, DOI information, and redistribution terms
against the source dataset documentation before publishing or distributing a
code archive.
