# CLAUDE.md

Guidance for Claude Code when working in this repository.

## What this is

R scripts that build Habitat Suitability Models (HSMs / SDMs) for Canadian species for the Nature Conservancy of Canada (with McGill). Each species gets a MaxEnt model (`ENMeval`, `algorithm = "maxent.jar"`) trained on GBIF occurrences and ~1 km environmental predictors, producing continuous, binary and uncertainty rasters. Methods are described in [README.md](README.md). No package structure or linter yet; testthat unit tests and a smoke test live in `tests/` (see Testing).

Last run about two years ago on Linux VMs on Google Cloud Compute Engine (up to 16 in parallel). It is being modernized and migrated to Cloud Batch before it is run again. Local development is on Windows.

## Current status

Goal: produce updated results with current R packages, a new GBIF download and updated predictors where newer versions exist. The 2024 outputs are a sanity check, not a reference to match. Work happens on the `batch-automation` branch.

Roadmap (tick off as completed):
0. [x] Record the old VM environment; locate old outputs; check the pipeline runs locally on current R packages and list what breaks
1. [x] TEST_MODE flag + testthat unit tests + smoke test with fixed seed and reference outputs
2. [x] Species chosen by index/argument instead of hardcoded vector; skip completed species; CI on pull requests
3. [x] Profile: timing logs per numbered section; report where time and memory go (docs/experiments/profiling_step3.md)
4. [x] Refactor: split the main loop into functions, one per section (see Code quality goals). Outputs must be identical. Done 2026-12-08: `run_species()` in R/run_species.R, main script `run_pipeline.R` (see Pipeline architecture).
5. [x] Speed up the slowest sections found in step 3 (docs/experiments/profiling_step3.md). Each item must pass the smoke test unchanged; report before/after timings on Vireo philadelphicus. raster → terra only if I approve it separately.
   - [x] 5.1 Main model and refits: run ENMevaluate on point values (no raster), then predict only the selected model (and each refit) once. Reproduce ENMeval exactly: drop same-cell duplicates, then NA points; clamp the layers with `ENMeval::clamp.vars()` to the occurrence (before NA removal) and background ranges and predict with MaxEnt's clamping off. Removes ENMeval's 30 full-extent predictions in the main model (cloglog maps and raw maps for AICc; AICc is not used). Tested on Vireo philadelphicus: main model 126.6 → 26.3 min, refit 3.8 → 2.7 min, memory about half, maps and statistics identical (docs/experiments/finding2_timing.md). Done 2026-12-08 (`point_values()`, `predict_clamped()`): full Vireo run 143.7 → 35.7 min, process peak 31 → 20 GB, all outputs identical to the step 3 run.
   - [x] 5.2 fPAR: read each file once for all three bands and crop before averaging, instead of reading every file three times (fPAR was the slowest predictor step: 10 min and 11 GB of temp files for Salix arctica). Done: identical layers; fPAR 1.69 → 0.98 min on Vireo.
   - [x] 5.3 Uncertainty CV with terra (approved 2026-12-08): `coefficient_of_variation()` = 100 * sample sd / mean via `terra::stdev`/`terra::mean`, 0.01 min instead of 1–3 min on Vireo; differs from `raster::cv` only by rounding (≤ 8.5e-14). Projections stay on `raster::projectRaster`: `terra::project` gives a different grid and different bilinear values (up to 0.3 in 2.7M cells, NA edge in 81k cells on Vireo), which would change the delivered maps; it would save only ~0.4 min on Vireo.
   - [ ] 5.4 Collinearity check memory (37 GB peak for Salix arctica): same correlations computed in blocks, only if the step 8 machine size needs it. No sampling of cells (that would change results). Deferred (5.5): the process peak is now in sections 9-10 (prediction and clamping, ~42 GB R for Salix arctica), so this alone would not lower it.
   - [x] 5.5 Re-profile Lepus europaeus, Vireo philadelphicus and Salix arctica; update the profiling report and the Batch machine size / disk notes. Done 2026-12-08 (docs/experiments/profiling_step5.md): outputs identical to step 3 for all three; Salix arctica 11.9 h -> 1.5 h (peak 53 -> 51.5 GB), Vireo 2.4 h -> 34 min (31 -> 20 GB); Lepus unchanged within laptop noise.
5b. [x] Methods step: implement the decided methods changes (see Open methods questions: binary threshold, second binary map (max sensitivity + specificity), model-selection tie-break, NA removal for all species, same-cell duplicates), decide the remaining open questions, and fix the known bugs that change outputs or labels (BIOCLIM names, model-selection ties, NA AUC/OR). Rebuild the smoke-test reference once, saying why; log everything in docs/CHANGELOG.md. Done 2026-12-09 (5b.1-5b.6; TAX_GROUP NA left as a known issue by decision); effect on Lepus europaeus and Vireo philadelphicus in docs/CHANGELOG.md.
6. [x] Dockerfile + renv; CI builds image and pushes to Artifact Registry tagged with commit SHA. Done 2026-12-09 (image 4.3 GB; CI build 7.5 min uncached, 1 min cached; whole check ~6 min): `renv.lock` (194 packages from the Windows library; renv not activated locally), `Dockerfile` (rocker/r-ver 4.6.2 = Ubuntu 26.04, Ubuntu GDAL/PROJ/GEOS, Java, maxent.jar), CI builds the image and runs lint, unit and smoke tests inside it; `image.yaml` pushes after a push to `batch-automation` once the GCP setup in docs/gcp_image_push_setup.md is done (until then it builds, tests and skips the push).
7. [ ] Predictor prep script: review each source for newer versions (landcover after 2022, DHI/fPAR, WorldClim); build the first versioned set as aligned COGs in GCS with manifest.csv
8. [ ] Batch job config + submit script; copy predictors to local disk per task. Size machines from the step 3/5 profiles: memory grows with study-area cells (Salix arctica 51.5 GB process peak after step 5, in sections 9-10; Lepus ~3 GB), and raster temp files need up to ~12 GB of local disk per task (plan >= 15 GB). 2024 pattern (confirmed 2026-12-09): each 128 GB VM ran its own species list one at a time in a single R session; plan the same (a task runs a short list in sequence), with machines sized by study area.
9. [ ] Checkpointing, then Spot VMs

Current step: 7

## Working rules

**Methods and results**
- **Do not change modelling methods or results without asking me first.** This includes cleaning filters, thinning distance, buffer distance, background point proportions and sampling, feature classes, the rm grid, partitioning, model selection criteria, uncertainty runs, thresholds and predictor sources.
- Raise the "Open methods questions" below with me; never fix them silently.
- Refactoring (steps 4–5) must produce identical smoke-test outputs compared with the baseline set in step 1.
- In step 0, make only the smallest fixes needed to run on current packages. List each one, and ask before anything larger (such as replacing raster/sp code).
- Record every methods or data change compared with the 2024 run in docs/CHANGELOG.md (package versions, predictor versions, landcover year range, GBIF download DOI, bug fixes that change results or output labels).

**Git and workflow**
- Work one roadmap step at a time. Commit after each working change with a clear message.
- Do not push to or merge into `main`. Push `batch-automation` only when I ask.
- Run the tests before saying a change is done (once tests exist).
- When behaviour, paths or how-to-run change, update this file and README.md in the same commit.
- When a roadmap step or known issue is completed, tick it off here and update "Current step" in the same commit.
- If a value in this file is still a `<placeholder>`, ask me instead of guessing.

**Data safety**
- Never commit data, outputs or secrets: GBIF CSVs, rasters, RDS files, results folders, `.Renviron`, key files. `.gitignore` blocks rasters, RDS, shapefiles and `.Renviron`.
- The one exception (decided 2026-12-02): `tests/fixtures/` and `tests/reference/`. These are small test inputs and outputs for two non-sensitive species, built by `tests/make_fixtures.R` and `tests/update_reference.R`. Never add a sensitive species there; the fixture script refuses species flagged by `Source`, `Threat` or `COSEWIC_ID`.
- Some species are species at risk. Don't print, paste or log occurrence coordinates in chat, commit messages, test output or docs. Use only non-sensitive species for fixtures and examples. Logs may report counts, not locations.
- Never write to `C:/HSM_NCC/Results_2024` (the 2024 outputs; `sdm_config()` refuses it). Local runs write to `C:/HSM_dev_outputs` (the default `SDM_OUTPUT_DIR`).

**Environment**
- Local development is on Windows (VS Code, PowerShell). Production is a Linux container on Cloud Batch. Code must work on both: `file.path()` and forward slashes, no `\\`, no drive letters outside config, no Windows-only tools.
- Give terminal commands for PowerShell (e.g. `$env:SDM_DATA_DIR = "C:/HSM_NCC"`).
- `gcloud` is not installed yet; I use the GCP console. Give console steps for anything in GCP until I say it's installed.
- GCP: read-only actions are fine. Ask before anything that creates, changes or deletes resources or costs money.

## Code quality goals

Cleaner:
- The main loop becomes `run_species(species, config)`, calling one function per section, e.g. `clean_occurrences()`, `build_study_area()`, `prepare_predictors()`, `sample_background()`, `fit_model()`, `estimate_uncertainty()`, `write_outputs()`.
- Functions live in `R/` files grouped by section; the main script only reads config and calls `run_species()`.
- Functions take inputs as arguments and return results. No global variables, `setwd()` or hardcoded paths.
- Repeated blocks become loops or helpers (19 BIOCLIM layers, 8 landcover classes, 3 fPAR bands, the "write issue row and skip" block).
- Remove dead code (unused WorldClimTiles calls, stray `R.Version()`/print lines, plots inside the loop); snake_case naming; short *why* comments; keep section numbers.
- `HSM_example.Rmd` reads saved outputs instead of the global environment, so it knits on its own.

More efficient:
- Optimize only what profiling (step 3) shows is slow. Report before/after timings.
- Step 3 result ([docs/experiments/profiling_step3.md](docs/experiments/profiling_step3.md)): MaxEnt (sections 8 and 10) is 94–96% of run time; predictor prep is under 4%. For large study areas time and memory grow with the number of cells (likely ENMeval predicting all 15 candidate models over the study area). Salix arctica (20.7M cells): 11.9 h, 53 GB process peak, 12 GB raster temp files. Lepus europaeus (150k cells): 22 min, 3.3 GB. After step 5 ([docs/experiments/profiling_step5.md](docs/experiments/profiling_step5.md)): Salix arctica 1.5 h, 51.5 GB (peak now in the selected-model prediction and refits); Vireo philadelphicus 34 min, 20 GB. Laptop timings vary 25-50% between days: compare runs made back to back.
- Run MaxEnt sequentially: keep ENMeval `parallel = FALSE` and the uncertainty refits one after another, and run one pipeline R process per machine. Parallel MaxEnt runs cause Java `OutOfMemoryError`; ENMeval then records failed folds as NA statistics, so the run can finish with wrong results. Parallelism comes from running many species at once, one species per Batch task/VM.
- Speed up by avoiding repeated raster reads, crops and resamples instead.
- Watch memory: each R process sets a 64 GB Java heap. When testing, check logs for `OutOfMemoryError` or `OpenBLAS error` before trusting results.

## Target environment

- GCP project: `hip-computer-400213`; region: `northamerica-northeast2` (Toronto; old VMs in zone `northamerica-northeast2-b`)
- Bucket: `gs://ncc-hsm-sdm/` (name chosen 2026-12-09, not created yet: step 7; region `northamerica-northeast2`) with `config/`, `occurrences/`, `predictors/vYYYY-MM/`, `outputs/`
- Artifact Registry image: `northamerica-northeast2-docker.pkg.dev/hip-computer-400213/sdm/sdm:<commit-sha>`
- Current predictor version: `<vYYYY-MM>`
- Container (`Dockerfile`): `rocker/r-ver:4.6.2` (Ubuntu 26.04) with Ubuntu's GDAL/PROJ/GEOS and the other system libraries (`tools/install_system_deps.sh`, list from `renv::sysreqs`), Java, R packages restored from `renv.lock` (Posit Package Manager binaries for the image's Ubuntu release; `tools/check_lockfile.R` checks them at build time), maxent.jar 3.4.3 (pinned commit + sha256), the code, species lists and tests. Not `rocker/geospatial`: its own GDAL build can't load the binary packages. Build args set `SDM_GIT_COMMIT` and `SDM_IMAGE`. Default command `Rscript run_pipeline.R`; inputs/outputs via `SDM_DATA_DIR` / `SDM_OUTPUT_DIR`. No package installs at run time. Images are built only in GitHub Actions (no Docker on the laptop).
- Machine type: >64 GB RAM for the Java heap (old VMs: `e2-highmem-16`, 16 vCPUs, 128 GB)
- 2024 VM environment: `docs/vm_environment.md` and `docs/vm_packages.csv`
- Species to run: 4,883; up to ~20 h each. Before any full Batch run, estimate the cost and ask me. A GCP budget alert must be set up first.

## Paths and configuration (migration target)

Done in step 1: `R/config.R` (`sdm_config()`) reads `SDM_DATA_DIR`, `SDM_OUTPUT_DIR`, `SDM_SEED`, `SDM_BG_COUNT`, `SDM_JAVA_HEAP` and `SDM_TEST_MODE`. The code has no drive letters (input paths are relative to the data dir), and each species writes `Run_metadata/<species>_run_metadata.json`. Still to do:
- `SDM_PREDICTOR_VERSION`; Linux paths are case-sensitive.
- Inputs (species table, occurrences, predictors, range maps) live under the data dir; all outputs under the output dir.
- Done in step 2: each species writes its own results or issues file (`Model_stats/species/`, `Model_issues/species/`); `combine_outputs.R` combines them. Parallel tasks never append to a shared file.
- `run_metadata.json` records the image (`container_image`, from `SDM_IMAGE`; NA outside a container) since step 6; still lacks predictor version and GBIF DOI. In a container without `.git`, set `SDM_GIT_COMMIT`.

## Testing

Run in PowerShell from the repo root (testthat 3.3.2):
- Unit tests, about 1 min: `& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" -e "testthat::test_dir('tests')"`
- Unit tests plus the smoke test, about 3 min: `$env:SDM_RUN_SMOKE = "true"`, then the same command. Run the smoke test before saying a change to the pipeline is done.
- Lint (lintr 3.4.0, config in `.lintr`), about 30 s: `& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" -e "lintr::lint_dir('.')"`. Must report no lints. It checks everything except `gbif_backbone_species_pull.R` (a one-off that needs a GBIF login to test) and the test fixtures. `object_usage_linter` is off: `R/` files are sourced, not a package, so it can't see functions defined in other files. Line length 120. Use `# nolint: <linter>.` only with a reason.

What the tests cover:
- Unit tests (`tests/test-*.R`, synthetic data and made-up coordinates): `sdm_config`, `seed_step`, `valid_predictor_cells`, `sample_background`, `select_noncollinear`, `clean_gbif_data`, `thin_data`, `convert_spatial_points`, species selection (`parse_cli_args`, `read_species_list`, `select_species`) and the per-species outcome files (`write_issue`, `write_species_results`, `species_completed`, `combine_species_files`) and profiling (`section_profiler`, `read_profiles`, `summarize_profile`). Since step 4 also the section rules: `mode_year`, `landcover_year`, `filter_birds`, `prepare_occurrences` issues, `build_study_area` (MCP), `bioclim_layer_names` (WorldClim names), `stack_predictors`, `read_landcover`, `model_settings` (every band edge), `select_best_model` (tie-break, issue if no model evaluated), `remove_na_occurrences` (NA and same-cell points, any count), `refit_background_count`, `quality_label`, `binarize`, `threshold_10p`, `threshold_sens_spec` (also against `predicts`), `national_grid_template`, `results_row` and `run_species` outcomes (error file, issue, skip, temp cleanup).
- Smoke test (`tests/test-smoke.R`, helpers in `tests/helper-smoke.R`): runs the pipeline per fixture species in a separate `Rscript` process (test mode, seed 2026, output to a temp folder), one at a time. It fails on a non-zero exit or `OutOfMemoryError`/`OpenBLAS error` in the log. It also checks that the species wrote its results file and that a second run in the same output folder skips it (no ENMevaluate). It compares with `tests/reference/<species>/`:
  - Exact: kept predictors, selected fc/rm, point and background counts, partitions/folds, quality label, binary rasters, NA masks, variable-importance order.
  - AUC/OR/threshold: within 1e-6. Continuous/uncertainty rasters: within 1e-5. Importance values: within 1e-4.
- Fixtures (`tests/fixtures/`, see its README): Lepus europaeus (42 thinned points, random k-fold, MCP) and Lomatium brandegeei (18 thinned points, jackknife, **synthetic** range map, because every real ECCC range map is a species at risk). Predictors are clipped and aggregated to ~5 km. Rebuild with `Rscript tests/make_fixtures.R` (reads `C:/HSM_NCC`).
- Updating the reference: `Rscript tests/update_reference.R [species]` runs each species twice and saves only if both runs match. Do this only when outputs are meant to change (methods change or fixture rebuild), and say why in the commit. Refactors (steps 4–5) must pass against the existing reference.
- CI (`.github/workflows/ci.yaml`, GitHub Actions) runs on every pull request and on demand (Actions tab → CI → Run workflow). It calls `build-test.yaml`: builds the Docker image (layer cache in GitHub Actions) and, inside it, checks package versions against `renv.lock`, lint, unit tests and the smoke test; all must pass (the smoke test has blocked since 2026-12-04; since step 6 it runs in the image, Ubuntu 26.04 GDAL, and matches the Windows reference). Smoke logs and fixture outputs are uploaded as the `smoke-outputs` artifact (also on failure). If the image build fails, the install is repeated and its error lines are posted as annotations (readable through the public API). `SDM_SMOKE_DIR` sets where smoke runs write (default: a temp folder).
- **GCP access in CI (decided 2026-12-09):** pull-request CI has no secrets and no GCP access; never add any. Only `.github/workflows/image.yaml` (after a push to `batch-automation`, or run by hand) may push, through Workload Identity Federation (no keys; repository variables `GCP_WIF_PROVIDER`, `GCP_PUSH_SA`; service account can only write to the `sdm` repository). Setup: docs/gcp_image_push_setup.md.
- Package versions: `renv.lock` (local library snapshot; renv is not activated in the repo). `Rscript tools/check_lockfile.R` lists local packages that differ from it. Update deliberately with `Rscript tools/snapshot_lockfile.R`, run the unit and smoke tests, and log the new versions in docs/CHANGELOG.md.

TEST_MODE (`SDM_TEST_MODE=true`; requires `SDM_OUTPUT_DIR`) reduces data size and repetitions only. Cleaning rules, selection criteria and thresholds are unchanged:
- species: every species in the data dir's species table
- background: 500 (`SDM_BG_COUNT` default)
- rm grid `c(1)`; only the first feature class of the point-count band
- 3 random folds instead of 5; jackknife and block partitions unchanged
- 2 uncertainty refits instead of 3
- Java heap 4g (`SDM_JAVA_HEAP` default)

Each species takes about 0.6–0.9 min locally.

## Known issues to fix

Fix without changing methods; log anything that changes outputs or labels in CHANGELOG.md.

Paths and setup:
- [x] Sourced filename mismatch: script sources `Species_data_cleanup_functions_new.R`; repo file is `HSM_species_cleanup_functions.R`
- [x] `setwd("C:/HSM_NCC")` inside the cleanup functions file
- [x] Paths are hardcoded and switched by hand between local and VM. Now data and output dirs come from `SDM_DATA_DIR` / `SDM_OUTPUT_DIR` (step 1). Species are chosen by list file + index or argument (step 2). The predictor version is still open, see Paths and configuration.
- [x] Species table moved from `C:/Results_RDS/` to `Data/species_list/updated_species_list_taxonomy.csv` (the base `updated_species_list.csv` has no `TAX_GROUP`)
- [x] Setup block: `Results/Variable Importance` is created before `Results/` exists; the `Model_issues` branch creates `Model_stats`; `RDS/Occs/` and `RDS/Model Predictions/` are never created (now one `dir.create(recursive = TRUE)` loop under `output_dir`)
- [x] Runtime package installs → renv/Docker (done in step 6). Step 4: the pipeline no longer installs anything at run time (`load_pipeline_packages()` stops if a package is missing) and attaches nothing (every call is `package::function`, checked with codetools). Unused packages removed in step 0 (WorldClimTiles, devtools, usethis, rgbif, geodata, ecospat, spatialEco, rasterVis) and step 4 (virtualspecies, ggplot2).
- [ ] Occurrence files don't match the species table: 2,015 of 4,889 table names have no file in `Data/2026_01_21_CA_GBIF_List/` (509 are ssp./var. names), while 653 files have names not in the table. Only 2,241 species currently reach modelling. Name matching to check before the full run.
- [ ] Some `Sci_Name` values (3) are latin1 with a non-breaking space (e.g. the *Anser* geese), so their occurrence files are not found.
- [ ] 523 species have `TAX_GROUP` = NA, so `if (myspecies_rangemap$TAX_GROUP == "Birds")` (section 2.3) stops with an error instead of skipping the birds filter. If any of them are birds, they would miss the months 4–8 filter. Checked 2026-12-09: 47 of them have occurrence files and 18 of those are birds (GBIF class Aves). Not fixed in 5b (decided 2026-12-09); fix the species table or decide a rule before the full run.
- [ ] GBIF download key hardcoded in `gbif_backbone_species_pull.R`. Move to config; record the DOI in CHANGELOG.md.

Bugs:
- [x] BIOCLIM layer names (fixed in 5b.5, `bioclim_layer_names()`): every `names()` call assigned to `bioclim_1`, so bio_2–19 keep file names and bio_1 ends up "Precipitation of Coldest Quarter". bio_7 is mislabelled (should be Temperature Annual Range). Affects variable importance labels.
- [x] `write_rds()` needed `readr`, loaded only by the cleanup file. Now `readr::write_rds()` (step 4).
- [x] No `set.seed()`: thinning, collinear variable choice (now rule-based, no seed), background sampling and k-fold partitions weren't reproducible. Now seeded per step from `SDM_SEED` (`seed_step()`). Checked on Lepus europaeus: same seed with raster in memory vs forced to disk gives identical models, binary maps, variable importance and AUC/OR; continuous/uncertainty differ only at float32 rounding (≤4e-6).
- [x] RDS model predictions: `write_rds(best_model_prediction)` saved only a pointer when raster held the layer in a temp file, and the temp folder is emptied after each species, so the RDS couldn't be read later (on a VM: whenever raster works on disk, i.e. large species). Now `readAll()` first. Tested on Lepus europaeus with `todisk = TRUE`: in a fresh R session both RDS files load, and the binary map rebuilt from the RDS prediction matches the written binary raster.
- [x] raster temp files defaulted to float32 (`FLT4S`), so results could differ slightly depending on whether raster worked in memory or on disk (seen: up to ~1e-4 in fPAR layers). Now `rasterOptions(datatype = "FLT8S")`; temp files are twice as large.
- [x] Optimal model selection returned several rows if `or.10p.avg` and `auc.val.avg` both tie; `[[optimal_model$tune.args]]` then fails. Fixed in 5b.2 with the decided tie-break (see Open methods questions).
- [x] `model_result` was undefined if AUC or OR is NA, which stopped the run. Since 5b.2 only models with both values are selected; if none has both, the species gets an issue file ("No model could be evaluated").
- [x] Inner uncertainty loop reused `i` (fixed in step 4: `estimate_uncertainty()` has its own loop).

Robustness:
- [x] No `tryCatch`: now `run_species()` writes unexpected errors to `Model_errors/<species>.txt` (not an outcome file, so a retry reruns the species) and `run_pipeline.R` exits non-zero (step 4).
- [x] Shared CSV appends → per-species files (step 2), combined by `combine_outputs.R`.
- [x] Results and issues CSVs have no header row (header now written when each file is created, matching the 2024 column names)
- [x] Temp files were only cleared after a successful species; now cleared on every exit from `run_species()` (step 4).
- [x] Many `plot()` calls inside the loop; removed in step 4 (no `Rplots.pdf` any more).

## Open methods questions (ask me; do not change without approval)

- **Cross-validation folds:** the 2024 run used random 5-fold for >25 points (ENMeval 2.0.4 let `method` override the 10-fold user groups; see docs/CHANGELOG.md). Step 0 keeps 5-fold via `partitions = meth`. Decided 2026-12-09: keep random 5-fold (README corrected).
- **Small study areas (decided 2026-12-02):** no minimum study-area size; species with few valid cells are still modelled. All 75 modellable species under 25,000 cells are `ECCC_SAR` species with range maps (65 under 10,000, smallest 16), and 36 of them have ≤10 thinned points. Their main model uses every valid cell as background.
- **Sampling bias correction (deferred):** decided 2026-12-02 to keep uniform background sampling (bias handled by thinning only) and remove the unused species-own KDE layer. Target-group background (effort layers from all GBIF records per `TAX_GROUP`, used as sampling weights) is a possible later methods test; ask before starting it. (Background method and count decided 2026-12-01; see docs/CHANGELOG.md.)
- **Dropped occurrences and NA removal (decided 2026-12-03, implemented in 5b.1):** section 6 runs for every species: it drops points with any NA predictor and keeps one point per predictor cell, then applies the "<5 points" skip. Feature-class band, partition method, reported point count and thresholds use the points the model gets. (2024: NA removal only for ≤50 points; for larger species ENMeval silently dropped NA points, e.g. 112 of 200 for Mus musculus, and same-cell duplicates for all species.) `run_metadata.json` records `occurrence_points_thinned`, `occurrence_points` (model points) and `occurrence_points_model` (what ENMeval used; equal to `occurrence_points`).
- **MCP buffer (decided 2026-12-03):** keep 100 km, as in 2024. The README's 10 km was wrong and has been corrected.
- **National grid outputs (decided 2026-12-09, implemented in 5b.4):** projected onto the national grid's cells (CRS, 1000 m and origin of `constant_grid.tif`), extent = the species' extent snapped outwards, so species maps stack cell for cell; nothing outside the grid's extent is cut off. Albers outputs keep their own origin.
- **Binary threshold (decided 2026-12-03, implemented in 5b.3):** change to `x < threshold` → 0, so cells equal to the 10th-percentile value become 1 (at least 90% of training points classed as presence). 2024: `x <= threshold` → 0.
- **Model selection (decided 2026-12-09):** keep lowest `or.10p.avg`, then highest `auc.val.avg` (sequential criterion, Radosavljevic & Anderson 2014); AICc is not used. **Implemented in 5b.2:** a third tie-break for models that tie on both, preferring the simpler model: fewest feature classes (e.g. `L` < `LQ` < `LQP`), then highest rm; if still tied, the first in ENMeval's order. Always exactly one model.
- **Second binary map (decided 2026-12-09, implemented in 5b.3, `threshold_sens_spec()`):** keep the 10th-percentile binary map and add a second one thresholded at maximum sensitivity + specificity (maxSSS, Liu et al. 2005/2013) of the selected model's cloglog prediction, using the training presences and the main model's background points (specificity estimated from background, as there are no true absences). Presence = `x >= threshold` (cells at the threshold are presence, as in the 10th-percentile fix). Same file names as the 10th-percentile binaries (`<species>.tif` national grid CRS, `<species>_binary.tif` Albers), both in a new folder `binary_results_sensitivity_specificity/` under the output dir. Threshold in `run_metadata.json` and the results row (column `threshold_sens_spec`, appended after the 2024 columns).

## Running

- Run from the repo root (`R/` is sourced from there): `cd C:\Github\HSM_NCC; & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" run_pipeline.R --species-list=config/species_lists/dev.txt --index=0`.
- Choosing species ([R/species_selection.R](R/species_selection.R)), chosen at the top of the script before packages load:
  - `--species-list=PATH --index=N`: one species, line N of the list counting from 0 (as `BATCH_TASK_INDEX` on Cloud Batch).
  - `--species-list=PATH` alone: every species in the list, in order. `--species="Genus species"` (repeatable): those species; can't be combined with a list or index.
  - Env vars instead of arguments: `SDM_SPECIES_LIST`, `BATCH_TASK_INDEX`. Arguments win. Unknown arguments stop the run.
  - No selection: error in normal mode; in test mode, every species in the data dir's species table (the smoke test relies on this).
  - Lists: UTF-8, one name per line, `#` comments and blank lines skipped, duplicates refused. Relative paths are read from the repo root. Committed lists in `config/species_lists/`: `dev.txt` (Lepus europaeus) and `test_2024.txt` (the 2024 test species minus Salix brachycarpa, which is `NSC_SAR`). Never commit lists with sensitive species.
- Settings are env vars, read by `sdm_config()` in [R/config.R](R/config.R). An empty value counts as unset.
  - `SDM_DATA_DIR`: default `C:/HSM_NCC`; every input path is built from it (no `setwd()`).
  - `SDM_OUTPUT_DIR`: default `C:/HSM_dev_outputs`; required in test mode.
  - `SDM_SEED`, `SDM_BG_COUNT`, `SDM_JAVA_HEAP`: default `64g`.
  - `SDM_TEST_MODE`: see Testing.
  - `SDM_OVERWRITE`: `true` reruns species that already have a results or issues file (same as `--overwrite`).
  - Example in PowerShell: `$env:SDM_OUTPUT_DIR = "C:/HSM_dev_outputs/run1"`.
- Functions per section: see Pipeline architecture below.
- Profiling (step 3, [R/profiling.R](R/profiling.R)): `prof$mark("<section>")` after each numbered section appends a row to `Profiling/<species>_profile.csv` and prints a `[profile]` log line. It only reads counters (no effect on outputs or random draws). Process memory comes from `/proc/self/status` on Linux and the `ps` package on Windows; Java heap is NA until MaxEnt starts Java. Summary: `Rscript profile_summary.R`.
- Background sampling: always uniform over study-area cells with all predictors non-NA, for the main model and the uncertainty refits. Refits draw at most 40% of the valid cells (`refit_bg_share`, a constant near the top of the script). The log prints the valid-cell, main and refit counts per species. The 2024 bounding-box option (`SDM_BG_METHOD=bbox`) was removed on 2026-12-02. Comparison: [docs/experiments/background_sampling.md](docs/experiments/background_sampling.md).
- Background count: env var `SDM_BG_COUNT` = a positive whole number (default `25000`, capped at the valid cells with `study_area`). PowerShell: `$env:SDM_BG_COUNT = "50000"`. The 2024 proportional rule was removed from the code on 2026-12-02 (described in docs/CHANGELOG.md). Test: [docs/experiments/background_count.md](docs/experiments/background_count.md).
- Random seed: env var `SDM_SEED` (default `2026`). The pipeline re-seeds before each random step as `SDM_SEED + offset` (offsets 1, 3, 4 and 10i + 2, 10i + 3 for refit i; 2, 5 and 10i + 1 are retired but not renumbered), so seeds for replicate runs should be at least 60 apart (e.g. 2026, 3026). PowerShell: `$env:SDM_SEED = "3026"`.
- ENMeval >= 2.0.5 runs maxent.jar through `predicts`: `maxent.jar` must be in `system.file("java", package = "predicts")`.
- Java heap comes from `SDM_JAVA_HEAP` (default `64g`), set at the top of the script before `rJava`/`dismo` load. Restart R to change it.
- [HSM_example.Rmd](HSM_example.Rmd): report for one modelled species from its saved outputs. Parameters `species` and `output_dir`, e.g. `rmarkdown::render("HSM_example.Rmd", params = list(species = "Lepus europaeus", output_dir = "C:/HSM_dev_outputs/run1"))` (HTML needs pandoc, included with RStudio). It maps occurrence points: only for non-sensitive species.
- [gbif_backbone_species_pull.R](gbif_backbone_species_pull.R) is a one-off: matches species to the GBIF backbone, submits an `occ_download` (CA/US, uncertainty ≤1000 m, HUMAN_OBSERVATION/OCCURRENCE), and splits the result into one CSV per species.

## Filesystem layout (outside the repo)

Inputs (under `SDM_DATA_DIR`, default `C:/HSM_NCC`, the working directory; `tests/fixtures/<species>/data/` mirrors this layout):
- Species table: `Data/species_list/updated_species_list_taxonomy.csv` (columns used: `Sci_Name`, `TAX_GROUP`, `Range`; `Source`/`Threat`/`COSEWIC_ID` flag at-risk species; `MAJOR_HABITAT` added 2026-11-30, not used by the pipeline)
- Occurrences: `Data/2026_01_21_CA_GBIF_List/<Species name>.csv`
- ECCC range maps: `Data/ECCC_Polygons/<Species name>.shp` (used when `Range == "Yes"`)
- Topography (EarthEnv): `Data/Topographic_Index/{vrm,roughness,slope,eastness,northness}_1KMmn_GMTEDmd.tif`
- WorldClim 2.1 BIOCLIM: `bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_{1..19}.tif`
- DHI / fPAR: all `.tif` in `Data/fpar_can/` (bands 1–3, averaged across files)
- Lakes: `Data/Lakes/Lakes_100_wgs84.tif` (100 m, aggregated to 1 km percentage)
- Landcover: `Data/Landcover/<class>_reclass/landcover_<year>_<class>_resample.tif` (bare_areas, cropland, flooded_vegetation, grassland, other_vegetation, snow_ice, forests, urban; 1992–2022)
- National grid: `Data/national_grid/constant_grid.tif`
- `maxent.jar` 3.4.3: in `predicts`' java folder (`system.file("java", package = "predicts")`), locally in the R 4.6 user library; the Docker image downloads it at build time (pinned commit and sha256).

Outputs:
- `C:/HSM_NCC/Results_2024/`: 2024 outputs. Read-only.
- `C:/HSM_dev_outputs/`: scratch outputs from local development runs. Safe to delete.
- The script writes under `SDM_OUTPUT_DIR` (default `C:/HSM_dev_outputs`): `Continuous_Results/` and `Binary_Results/` (on the national grid's cells), `binary_results_sensitivity_specificity/` (maximum sensitivity + specificity binaries: `<species>.tif` national grid, `<species>_binary.tif` Albers), `Results_for_calculations/` (Albers), `Variable Importance/`, `RDS/Occs/`, `RDS/Model Predictions/`, `Model_stats/species/<species>.csv` and `Model_issues/species/<species>.csv` (one row each; a species has one or the other), `Model_stats/Reported_model_results.csv` and `Model_issues/Reported_model_issues.csv` (built by `combine_outputs.R`), `Model_errors/<species>.txt` (unexpected error: message and last finished section; the species is not complete, so it is retried), `Run_metadata/<species>_run_metadata.json`, `Profiling/<species>_profile.csv` (step 3: one row per section with seconds, peak R memory, Java heap, process memory and temp-folder size; `Rscript profile_summary.R` prints a table and writes `Profiling/profile_summary.csv`).
- `<output_dir>/temp_HMs_to_REMOVE`: raster tmpdir, emptied after each successful species.

On the old Linux VMs: data at `/home/sdm_ncc2023/Documents/HSM_NCC`, outputs at `.../HSM_NCC/Results`. How paths were switched is unknown.

## Pipeline architecture ([run_pipeline.R](run_pipeline.R))

`run_pipeline.R` reads config, chooses species, sets the Java heap, sources `R/`, checks packages (`load_pipeline_packages()`; nothing is attached, every call is `package::function`), runs `setup_run()` (sections 0–1), then calls `run_species(species, cfg, run)` for each species and exits non-zero if any species errored. Section numbers are kept in the code and in the profile rows.

| Section | Function(s) | File |
|---|---|---|
| 0–1 Packages, settings, output folders, raster tmpdir/FLT8S | `load_pipeline_packages()`, `pipeline_settings(cfg)`, `setup_run(cfg)` | [R/setup.R](R/setup.R) |
| Species loop body, outcomes, profiling marks | `run_species()`, `model_species()` | [R/run_species.R](R/run_species.R) |
| 2 Occurrences | `read_species_info()`, `prepare_occurrences()`: `read_occurrences()`, `clean_gbif_data()`, `filter_birds()`, `mode_year()`, `landcover_year()`, `thin_data()`, `convert_spatial_points()` | [R/occurrences.R](R/occurrences.R) |
| 3 Study area | `build_study_area()` | [R/study_area.R](R/study_area.R) |
| 4 Predictors | `prepare_predictors()`: `read_topography()`, `read_bioclim()`, `read_fpar()`, `read_lakes()`, `read_landcover()`, `stack_predictors()`, `select_noncollinear()` | [R/predictors.R](R/predictors.R), [R/sdm_helpers.R](R/sdm_helpers.R) |
| 5–7 NA removal, occurrence table, background | `remove_na_occurrences()`, `occurrence_table()`, `valid_predictor_cells()`, `main_background()` / `sample_background()` | [R/model.R](R/model.R), [R/sdm_helpers.R](R/sdm_helpers.R) |
| 8–9 Main model, selection, importance, prediction | `model_settings()`, `fit_main_model()`, `select_best_model()`, `variable_importance()`, `predict_best_model()` | [R/model.R](R/model.R) |
| 10 Uncertainty | `refit_background_count()`, `estimate_uncertainty()` | [R/uncertainty.R](R/uncertainty.R) |
| 11–12 Threshold, projections, outputs | `write_species_rds()`, `threshold_10p()`, `threshold_sens_spec()`, `binarize()`, `binary_map()`, `project_outputs()`, `national_grid_template()`, `write_output_rasters()`, `quality_label()`, `results_row()`, `write_run_metadata()` | [R/outputs.R](R/outputs.R) |
| Outcome files | `write_issue()`, `write_species_results()`, `species_issue()`, `write_species_error()`, `species_completed()`, `combine_species_files()` | [R/species_outputs.R](R/species_outputs.R) |

What each section does:

2. **Occurrences**: the species table row and species CSV; `clean_gbif_data()` (CoordinateCleaner, uncertainty ≤1 km, basis-of-record, individualCount). Birds limited to months 4–8. Landcover year = mode of observation years, clamped to 1992–2022. Thinned to 1 km (seed step 1).
3. **Study area**: ECCC range map if `Range == "Yes"`, otherwise a 100% MCP buffered 100 km (in Albers), returned in lon-lat (`crs_wgs84`, the `+towgs84` string the 2024 run used).
4. **Predictors** on the VRM grid. Order of operations per group (kept from 2024; it decides edge cells): VRM crop → mask; other topography, fPAR, lakes crop → resample (ngb) → mask; BIOCLIM crop → mask → resample; landcover crop → mask. Stack order: topography, lakes, fPAR b1–b3, BIOCLIM 1–19, landcover (bare, cropland, grassland, flooded, other, snow/ice, tree, urban); fPAR/landcover layers with max 0 dropped. `select_noncollinear()` at 0.70: same groups as `virtualspecies::removeCollinearity`, keeping from each group the variable with the lowest mean |r| with variables outside the group (2024: random pick). BIOCLIM layers carry WorldClim's names (`bioclim_layer_names()`; 2024 mislabelled them).
5. **Background count**: fixed 25,000 (`SDM_BG_COUNT`), capped at the valid cells. (2024 rule, removed: 40% / 20% / 5% / 0.1% of study-area cells; see docs/CHANGELOG.md.)
6. **Model points**: for every species, drops points with any NA predictor and keeps one point per predictor cell; fewer than 5 left → issue.
7. **Background points**: uniform, without replacement, from cells where all predictors are non-NA (seed step 3). Not weighted for sampling effort.
8. **Model**: `ENMevaluate` (`maxent.jar`, `doClamp = TRUE`, `parallel = FALSE`, rm `c(0.5, 1, 2)`; was `c(0.05, 0.5, 1)` in 2024; seed step 4). Feature classes and partitions by points: ≤10 `L`; 11–15 `L, Q, LQ`; 16–25 `L, Q, H, LQ, QH` (all jackknife); 26–80 `L, Q, H, LQ, QH`; >80 `Q, H, LQ, LQP, QPT` (random 5-fold, as in 2024). Best model (always one): among models with both values, lowest `or.10p.avg`, then highest `auc.val.avg`, then fewest feature classes, then highest rm; none with both → issue. Variable importance written to CSV.
9. **Prediction**: cloglog prediction of the best model.
10. **Uncertainty**: 3 refits with resampled background (`fc = "L"`, `rm = 1`, block partitions; seed steps 10k + 2 and 10k + 3); CV across predictions. Refit background = the main count, but at most 40% of valid cells.
11–12. **Thresholds and outputs**: two binary maps, presence = `x >= threshold`: the 10th-percentile training-presence value, and maximum sensitivity + specificity (model points vs the main model's background points; `threshold_sens_spec` column in the results). Continuous/uncertainty (bilinear) and binaries (ngb) projected at 1000 m to Albers and onto the national grid's cells. Writes RDS, rasters, `run_metadata.json` and, last, the one-row results file `Model_stats/species/<species>.csv` (quality label: AUC ≥ 0.75 informative; OR ≤ 0.25 normal, 0.25–0.5 some concern, > 0.5 high concern).

**How a species ends** (`run_species()` returns one of these):
- `completed`: results file written last, so its existence means every output is there.
- `issue`: a section signalled `species_issue()` (fewer than 5 points after export, cleaning, thinning or NA removal, or no model with both AUC and omission rate); `write_issue()` writes `Model_issues/species/<species>.csv`. Counts as complete.
- `error`: any other error; `Model_errors/<species>.txt` (message, last finished section, commit; no coordinates). Not complete, so a rerun or Batch retry tries again; removed when the species later completes or writes an issue. The process exits non-zero at the end.
- `skipped`: a results or issues file already exists (`Skipping <species>: already completed`); `--overwrite` / `SDM_OVERWRITE=true` removes it and reruns.

Raster temp files are cleared every time `run_species()` exits. After the runs, `Rscript combine_outputs.R` (same `SDM_OUTPUT_DIR`) rebuilds the two combined CSVs; it can be rerun at any time.
