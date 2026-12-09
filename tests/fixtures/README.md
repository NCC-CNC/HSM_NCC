# Test fixtures

Small input data for the smoke test (`tests/test-smoke.R`), built by `tests/make_fixtures.R` from the full data folder (`C:/HSM_NCC`). Do not edit by hand; rebuild with the script, then update the reference (`tests/update_reference.R`).

These are the only data files committed to the repository (exception to the "never commit data" rule in CLAUDE.md). They are allowed because:
- Both species are non-sensitive: not species at risk, not flagged by `Source`, `Threat` or `COSEWIC_ID`. The script stops if a flagged species is listed.
- The predictors are clipped and coarsened derivatives of public datasets.

| Species | Raw records | Thinned points | Used by ENMeval (5 km) | Partitions | Study area |
|---|---|---|---|---|---|
| Lepus europaeus | 43 | 42 | 37 | random k-fold (3 folds in test mode) | MCP + 100 km (real rule) |
| Lomatium brandegeei | 133 | 18 | 11 | jackknife | **synthetic** range map |

The thinned count sets the feature classes and partition method. ENMeval then drops points with NA predictors and duplicates within a cell, more of them at 5 km than at 1 km. (In the full 1 km run, Lepus keeps 38 of its 42 thinned points after section 6 NA removal.)

Each `<species>/data/` folder mirrors the data folder layout, so the pipeline runs unchanged with `SDM_DATA_DIR` pointing at it:
- `Data/species_list/updated_species_list_taxonomy.csv`: the species' real row, except that `Range` is set by the fixture (`Yes` for Lomatium).
- `Data/2026_01_21_CA_GBIF_List/<species>.csv`: copy of the GBIF occurrence file.
- `Data/ECCC_Polygons/Lomatium brandegeei.shp`: **synthetic, not an ECCC range map**. It is the convex hull of the cleaned points, buffered 50 km. It exists so that the range-map branch (section 3.2) is tested, because every species with a real ECCC range map is a species at risk.
- Predictors, clipped to the study area plus a 1° margin and aggregated from ~1 km to ~5 km (mean):
  - topography, BIOCLIM 1–19, fPAR bands 1–3 for every year
  - the 8 landcover classes for the species' landcover year
- Lakes: aggregated from 100 m to 500 m, scaled so that the pipeline's `aggregate(fact = 10, fun = sum)` still gives a percentage per cell.
- `constant_grid.tif`: a 10 × 10 cell corner of the national grid (only its CRS is used).

Results from the fixtures are for testing the code only. They are not habitat models of these species.
