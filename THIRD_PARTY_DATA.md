# Third-Party Data Notice

This notice records the sources and reuse conditions for third-party data
contained in the committed regional example files. The `GPL-2.0-only` software
license does not replace the source-specific terms for material embedded in
these NetCDF files.

| File | Third-party content |
| --- | --- |
| `models/kangerlussuaq/data/Kangerlussuaq_66.88N_51.00W.nc` | GEBCO_2026 ice-surface and under-ice elevations, reprojected and subset to the example domain; ice thickness is their difference. |
| `models/kangerlussuaq/data/Kangerlussuaq_66.88N_51.00W_constant_melt.nc` | The same GEBCO-derived geometry, with TVEroder demonstration melt fields added. |
| `models/kangerlussuaq/data/Kangerlussuaq_66.88N_51.00W_geus_basal_melt.nc` | The same GEBCO-derived geometry and remapped GEUS Greenland basal-melt fields. |
| `models/kangerlussuaq/data/Kangerlussuaq_66.88N_51.00W_geus_basal_melt_d15_demo.nc` | The same GEBCO-derived geometry and remapped GEUS fields, with a synthetic TVEroder D15 demonstration field added. |

## GEBCO_2026 geometry

The regional geometry is derived from the GEBCO Compilation Group (2026),
*The GEBCO_2026 Grid*,
[doi:10.5285/4f68d5c7-45eb-f999-e063-7086abc036fa](https://doi.org/10.5285/4f68d5c7-45eb-f999-e063-7086abc036fa).

GEBCO places its grid and derived information products in the public domain
and permits copying, adaptation, and redistribution. Its
[terms of use](https://www.gebco.net/data-products/gridded-bathymetry/terms-of-use)
require acknowledgment of the source, prohibit implying endorsement by
GEBCO, IHO, or IOC, and prohibit misrepresentation of the source. GEBCO also
states that the grid must not be used for navigation.

The files distributed here contain a reprojected regional subset. Ice
thickness was calculated as the difference between the GEBCO_2026 ice-surface
and under-ice elevations. Neither GEBCO, IHO, nor IOC endorses TVEroder or its
results.

## GEUS basal melt

The two files with `geus_basal_melt` in their names contain fields derived
from Karlsson, N. B. (2021), *Greenland Ice Sheet Basal Melt*, GEUS
Dataverse, version 2.1, updated source file from 2022:

- dataset DOI: [10.22008/FK2/PLNUEO](https://doi.org/10.22008/FK2/PLNUEO)
- source-file DOI: [10.22008/FK2/PLNUEO/L7USXP](https://doi.org/10.22008/FK2/PLNUEO/L7USXP)
- license: [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/) (`CC BY 4.0`)

TVEroder converts the source geothermal and friction melt components from
metres per year to metres per second, remaps them to the regional example
grid using mask-normalized bilinear interpolation, and assigns zero where the
source mask provides no support. These are modified, regional derivatives,
not copies of the untouched GEUS source. Redistribution must credit Karlsson
and GEUS, link to the source dataset and `CC BY 4.0`, and identify the
remapping and other changes. GEUS does not endorse TVEroder or its results.

See the
[Kangerlussuaq model README](models/kangerlussuaq/README.md#source-attribution-and-use)
for complete provenance, source checksums, processing details, regeneration
commands, and the scientific limitations of this illustrative regional
example.
