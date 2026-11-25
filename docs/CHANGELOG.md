# Changelog

## Baseline: 2024 run
- Environment: see docs/vm_environment.md and docs/vm_packages.csv
- Old outputs: C:/HSM_NCC/Results_2024/Continuous_Results and C:/HSM_NCC/Results_2024/Binary_Results
- Cross-validation actually used in 2024 (found in step 0): jackknife for <=25 thinned points, **random 5-fold** for >25. The script built 10-fold user groups, but with ENMeval 2.0.4 the `method = meth` argument overrode `partitions = 'user'`, so ENMeval's own partitions (default `kfolds = 5`) replaced them. Checked against the ENMeval 2.0.4 source and a synthetic run on toy data (`method` given: `randomkfold`, 5 folds; not given: `user`, 10 folds). The README said 10 folds.

## Changes since the 2024 run

### Step 0: running on current packages (2026-11)
- **R / packages**: R 4.6.2 (was 4.3.2 on the VM). ENMeval 2.0.6 (was 2.0.4). Full list: docs/local_packages_step0.csv (added after install).
- **ENMeval 2.0.5+ (may change results)**: uses terra/predicts instead of raster/dismo, so maxent.jar is now run through `predicts::MaxEnt`. If a model fails on any fold, all its CV statistics are now NA (2.0.4 averaged the remaining folds). Predictors are passed with `terra::rast()`, and predictions are converted back with `raster::raster()`.
- **Partitioning**: `method = meth` (removed in ENMeval 2.0.5) was replaced with `partitions = meth`. This keeps the 2024 behaviour (jackknife / random 5-fold). The unused 10-fold `get.randomkfold` call was removed. No `set.seed()` yet, so folds are random in both versions.
- **Species table**: now `Data/species_list/updated_species_list_taxonomy.csv` (4,889 rows, has `TAX_GROUP`). The base `updated_species_list.csv` (4,883 rows) has no `TAX_GROUP` column, which the birds month filter needs.
- **maxent.jar**: the 2024 jar from the R 4.2 dismo library, copied into predicts/java. Version: to be recorded after install.
- **No change to outputs**: the cleanup functions are sourced from the repo (identical code to `Species_data_cleanup_functions_new.R`). `setwd` was removed from the cleanup file. Outputs go to one configurable folder. WorldClimTiles/devtools/usethis were removed (only `tile_name()` was used, and its result was not).
