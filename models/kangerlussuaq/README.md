# Kangerlussuaq Regional Example

This model reads its domain geometry from
`data/Kangerlussuaq_66.88N_51.00W.nc`. Unlike the synthetic examples, grid
shape, spacing, extent, bed topography, and ice thickness are derived from the
NetCDF file rather than generated from YAML grid dimensions. Optional surface
melt, basal melt, and D15 fields can also be read from NetCDF.

The source contains present-day sub-ice bedrock topography and ice thickness
on a regular 463 m grid, with projected coordinates and two-dimensional
longitude and latitude. Its metadata identifies GEBCO_2026 under-ice
topography as the bed source and defines ice thickness as the difference
between GEBCO_2026 ice-surface and under-ice elevations. `makeInputgrids.py`
normalizes the solver coordinates to a local origin while retaining the source
coordinates and geolocation as auxiliary coordinates.

## Optional spatial grain size

The standard scenarios use the configured `TunnelEroder.D15 = 0.1e-3 m` at
every cell. `makeInputgrids.py` creates `input_D15.nc` from that scalar when
the geometry source has no `d15` variable. If `d15(y, x)` is present in the
geometry NetCDF, it is used instead; it must have matching coordinates, metre
units, and positive finite values on ice-covered cells. Invalid data cause an
error rather than a return to the scalar.

`config-spatial-d15-demo.yaml` selects a separate NetCDF containing the same
geometry and GEUS-forced melt rates as `config.yaml`, plus a **synthetic**
west-to-east `d15` gradient from 0.08 to 0.30 mm on ice-covered cells. This is
an input-path demonstration, **not** a measured Kangerlussuaq grain-size map or
a calibrated regional scenario. Recreate the file without touching the
original GEUS input using:

```bash
.venv/bin/python models/kangerlussuaq/prepareDemonstrationD15.py
```

Select the demonstration with `config-spatial-d15-demo.yaml` as shown below.

Ice-free cells are excluded from the routing domain. Ice-covered cells next to
the ice-free mask are treated as fixed-value margin outlets.

## Four regional scenarios

All four scenarios run for one year with hourly time steps and use the same
domain, numerics, and physical parameters apart from D15. The first three
compare meltwater inputs with a uniform D15; the fourth retains the default
GEUS meltwater forcing but uses the synthetic spatial D15 field:

| Configuration | Surface input | Basal input | D15 input |
| --- | --- | --- | --- |
| `config-configured-melt.yaml` | Configured distributed `1.0e-8 m/s` | Configured uniform zero | Configured uniform `0.1e-3 m` |
| `config-netcdf-zero-basal.yaml` | NetCDF distributed `1.0e-8 m/s` | NetCDF zero field | Configured uniform `0.1e-3 m` |
| `config.yaml` | NetCDF distributed `1.0e-8 m/s` | NetCDF spatial GEUS field | Configured uniform `0.1e-3 m` |
| `config-spatial-d15-demo.yaml` | NetCDF distributed `1.0e-8 m/s` | NetCDF spatial GEUS field | Synthetic spatial `d15(y, x)` |

`config.yaml` is the default and most data-rich forcing scenario. The
configured and NetCDF zero-basal scenarios produce bit-for-bit identical model
results and test the two input paths independently.

From the repository root, run a scenario by naming its configuration:

```bash
PYTHON_BIN=.venv/bin/python ./runmodel.sh --model kangerlussuaq \
  --config-file config-configured-melt.yaml

PYTHON_BIN=.venv/bin/python ./runmodel.sh --model kangerlussuaq \
  --config-file config-netcdf-zero-basal.yaml

PYTHON_BIN=.venv/bin/python ./runmodel.sh --model kangerlussuaq \
  --config-file config.yaml

PYTHON_BIN=.venv/bin/python ./runmodel.sh --model kangerlussuaq \
  --config-file config-spatial-d15-demo.yaml
```

Each command writes to the ignored `models/kangerlussuaq/output/` directory and
therefore replaces the preceding run. Regenerate figures for the most recently
completed run with:

```bash
.venv/bin/python makePublicationFigures.py --model kangerlussuaq
```

The default forcing is read from
`data/Kangerlussuaq_66.88N_51.00W_geus_basal_melt.nc`. The file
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
surface and basal inputs. The Kangerlussuaq scenarios illustrate TVEroder's
NetCDF input options; they are not intended to make regional predictions.

## Preparing Greenland basal melt

The untouched 225.3 MiB source remains outside the repository at
`scratch/analyses/kangerlussuaq/basal-melt/raw/basalmelt_Karlssonetal2021_updated2022.nc`.
Its published MD5 is `c5503e20e064a5e95dc7042948e4a79f`. The source is on a
1 km polar stereographic grid (EPSG:3413), expresses `gfmelt` and `fricmelt` in
metres per year, and is distributed under CC-BY 4.0 as part of GEUS Dataverse
dataset `doi:10.22008/FK2/PLNUEO`; the individual file DOI is
`doi:10.22008/FK2/PLNUEO/L7USXP`.

### Download and recover the derived forcing

Starting from the repository root, these commands download the source with
resume and retry support. Repeating the `curl` command resumes an interrupted
`.part` file:

```bash
mkdir -p ../scratch/analyses/kangerlussuaq/basal-melt/raw

curl --location --fail --show-error \
  --continue-at - \
  --retry 100 \
  --retry-delay 10 \
  --retry-all-errors \
  --connect-timeout 30 \
  --speed-limit 1024 \
  --speed-time 120 \
  --output ../scratch/analyses/kangerlussuaq/basal-melt/raw/basalmelt_Karlssonetal2021_updated2022.nc.part \
  'https://dataverse.geus.dk/api/access/datafile/37717'

md5sum ../scratch/analyses/kangerlussuaq/basal-melt/raw/basalmelt_Karlssonetal2021_updated2022.nc.part

mv ../scratch/analyses/kangerlussuaq/basal-melt/raw/basalmelt_Karlssonetal2021_updated2022.nc.part \
  ../scratch/analyses/kangerlussuaq/basal-melt/raw/basalmelt_Karlssonetal2021_updated2022.nc
```

The `md5sum` command must report:

```text
c5503e20e064a5e95dc7042948e4a79f
```

If the raw NetCDF is already present, recover the repository-sized forcing
file by copying and pasting:

```bash
.venv/bin/python models/kangerlussuaq/prepareGeusBasalMelt.py \
  --basal-source ../scratch/analyses/kangerlussuaq/basal-melt/raw/basalmelt_Karlssonetal2021_updated2022.nc \
  --output models/kangerlussuaq/data/Kangerlussuaq_66.88N_51.00W_geus_basal_melt.nc \
  --force

ncdump -h models/kangerlussuaq/data/Kangerlussuaq_66.88N_51.00W_geus_basal_melt.nc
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

## Source attribution and use

The geometry file's metadata identifies **GEBCO_2026**. GEBCO's
[2026 grid documentation](https://www.gebco.net/data-products-gridded-bathymetry-data/gebco2026-grid)
confirms that this release provides both ice-surface elevation and under-ice
topography for Greenland. Its recommended dataset attribution is to the GEBCO
Bathymetric Compilation Group 2026 (2026), *The GEBCO_2026 Grid*,
[doi:10.5285/4f68d5c7-45eb-f999-e063-7086abc036fa](https://doi.org/10.5285/4f68d5c7-45eb-f999-e063-7086abc036fa).
The regional NetCDF is a reprojected subset derived with
`RegionalDataFetch.ipynb`; its ice thickness is calculated from the difference
between the two elevation products. `RegionalDataFetch.ipynb` is not included
in the TVEroder repository distribution; the derived regional NetCDF is.

GEBCO [places its grid and derived information products in the public domain](https://www.gebco.net/data-products/gridded-bathymetry/terms-of-use)
and permits copying, adaptation, and redistribution. Its terms require source
acknowledgment, prohibit implying GEBCO/IHO/IOC endorsement, and prohibit
misrepresenting the source. GEBCO also disclaims suitability for navigation.
These GEBCO terms apply to the geometry source; they are not a license for the
separate basal-melt data.

The remapped basal-melt fields derive from Karlsson, N. B. (2021),
[*Greenland Ice Sheet Basal Melt*](https://doi.org/10.22008/FK2/PLNUEO),
GEUS Dataverse, version 2.1 (updated source file from 2022). The
[GEUS dataset page](https://dataverse.geus.dk/dataset.xhtml?persistentId=doi:10.22008/FK2/PLNUEO)
lists [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for that
dataset. The regional NetCDF retains regridded geothermal and friction melt
components, not the untouched GEUS source. Reusers should credit Karlsson and
GEUS, link to the dataset and license, and indicate the remapping and other
changes when distributing the derived file. Neither source endorses TVEroder
or its regional results.
