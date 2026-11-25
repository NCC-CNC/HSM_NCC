# Changelog

## Baseline: 2024 run
- Environment: see docs/vm_environment.md and docs/vm_packages.csv
- Old outputs: C:/HSM_NCC/Results_2024/Continuous_Results and C:/HSM_NCC/Results_2024/Binary_Results
- Cross-validation actually used in 2024 (found in step 0): jackknife for <=25 thinned points, **random 5-fold** for >25. The script built 10-fold user groups, but with ENMeval 2.0.4 the `method = meth` argument overrode `partitions = 'user'`, so ENMeval's own partitions (default `kfolds = 5`) replaced them. Checked against the ENMeval 2.0.4 source and a synthetic run on toy data (`method` given: `randomkfold`, 5 folds; not given: `user`, 10 folds). The README said 10 folds.

## Changes since the 2024 run

### Step 0: running on current packages (2026-11)
- **R / packages**: R 4.6.2 (was 4.3.2 on the VM). Key versions (VM → now): ENMeval 2.0.4 → 2.0.6, terra 1.7-55 → 1.9-60, raster 3.6-26 → 3.6-32, sp 2.1-3 → 2.2-4, sf 1.0-14 → 1.1-3, dismo 1.3-14 → 1.3-16, predicts (new) 0.2-2, virtualspecies 1.6 → 1.6.1, CoordinateCleaner 3.0.1 (same), spThin 0.2.0 (same), adehabitatHR 0.4.21 → 0.4.22, rJava 1.0-6 → 1.0-18. Java 1.8.0_421 locally (VM: 11). Full list: docs/local_packages_step0.csv.
- **spThin::thin**: terra 1.9 exports its own `thin()`, which masked spThin's because terra is attached later (via virtualspecies). The cleanup file now calls `spThin::thin()` explicitly. No change to outputs.
- **ENMeval 2.0.5+ (may change results)**: uses terra/predicts instead of raster/dismo, so maxent.jar is now run through `predicts::MaxEnt`. If a model fails on any fold, all its CV statistics are now NA (2.0.4 averaged the remaining folds). Predictors are passed with `terra::rast()`, and predictions are converted back with `raster::raster()`.
- **Partitioning**: `method = meth` (removed in ENMeval 2.0.5) was replaced with `partitions = meth`. This keeps the 2024 behaviour (jackknife / random 5-fold). The unused 10-fold `get.randomkfold` call was removed. No `set.seed()` yet, so folds are random in both versions.
- **Species table**: now `Data/species_list/updated_species_list_taxonomy.csv` (4,889 rows, has `TAX_GROUP`). The base `updated_species_list.csv` (4,883 rows) has no `TAX_GROUP` column, which the birds month filter needs.
- **maxent.jar**: the 2024 jar from the R 4.2 dismo library, copied into predicts/java and dismo/java. Version 3.4.3 (sha256 prefix a4146134), as reported by ENMeval at run time.
- **Regularization multiplier grid (methods change, changes results)**: rm `c(0.05, 0.5, 1)` → `c(0.5, 1, 2)` for the main ENMevaluate tuning. The uncertainty refits still use rm = 1. Approved 2026-11-25 after a test on Lepus europaeus (38 thinned points, 26–80 point band), with the same seed for both grids. Both grids selected fc L / rm 1, giving identical AUC (0.838), OR (0.204) and maps. ENMevaluate time went from 13.2 to 10.2 min. rm 0.05 overfit (H/QH omission rate 0.74–0.76). Not tested on the ≤25 or >80 point bands, so species that selected rm 0.05 in 2024 may now get a different model.
- **Results CSV header**: `Reported_model_results.csv` now gets a header row when it is created, with the same column names as the 9 script-produced columns of `Results_2024/Model_stats/Reported_model_results.csv`. The 2024 file's extra `sci name for vm` and `Date` columns were added after the run and are not produced by the script.
- **No change to outputs**: the cleanup functions are sourced from the repo (identical code to `Species_data_cleanup_functions_new.R`). `setwd` was removed from the cleanup file. Outputs go to one configurable folder. WorldClimTiles/devtools/usethis were removed (only `tile_name()` was used, and its result was not).
