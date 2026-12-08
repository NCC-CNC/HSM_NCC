# Habitat Suitability Models (HSMs)
# Nikol Dimitrov, Richard Scuster and Juan Zuloaga
# Pipeline - May 2023 /
# Run from the repo root. Settings come from environment variables (see R/config.R).
script_start <- Sys.time()  # for the profile's "0-1 Packages and settings" row
repo_dir <- getwd()
source(file.path(repo_dir, "R", "config.R"))
cfg <- sdm_config()
# Species to run: from a species list file + index, or --species (see R/species_selection.R).
# Chosen before packages load so a bad argument fails fast.
source(file.path(repo_dir, "R", "species_selection.R"))
cli <- parse_cli_args(commandArgs(trailingOnly = TRUE))
species_to_run <- select_species(
  cli, cfg, base_dir = repo_dir,
  table_species = if (cfg$test_mode) {
    # Test mode with no selection: every species in the fixture data folder's species table
    read.csv(file.path(cfg$data_dir, "Data", "species_list", "updated_species_list_taxonomy.csv"))$Sci_Name
  })
overwrite <- cli$overwrite || cfg$overwrite
message("Species to run: ", length(species_to_run),
        if (length(species_to_run) <= 20) paste0(" (", paste(species_to_run, collapse = ", "), ")"))
# Java heap must be set before rJava/dismo load (SDM_JAVA_HEAP, default 64g)
options(java.parameters = paste0("-Xmx", cfg$java_heap))
gc()
######### START PIPELINE ######################

# 0. Packages ----------
# Fixed settings, output folders, raster options: R/setup.R. Packages must already be installed.
source(file.path(repo_dir, "R", "setup.R"))
load_pipeline_packages()

# 1. Settings ----------
# Inputs are read relative to the data folder (SDM_DATA_DIR); setwd() goes away when the loop becomes
# run_species() (step 4).
setwd(cfg$data_dir)

# All outputs go under one folder (SDM_OUTPUT_DIR). Never Results_2024 (sdm_config() refuses it).
output_dir <- cfg$output_dir
temp_dir <- setup_run(cfg)
settings <- pipeline_settings(cfg)

# Random seed (env var SDM_SEED, default 2026). The seed is set again right before each random
# step (thinning, background points, k-fold partitions, uncertainty refits). Step offsets in use:
# 1 thinning, 3 background, 4 folds; 10*i + 2 background and 10*i + 3 folds for refit i. Retired
# (kept unused so the other draws don't change): 2 and 10*i + 1 (2024 randomPoints call), 5 (random
# collinear pick). One set.seed() per species is not enough: raster names its temp files with
# sample(), so whenever it writes to disk (which depends on free RAM) it uses up random numbers and
# shifts every later draw.
run_seed <- cfg$seed

# Background points are sampled uniformly from study-area cells where every predictor has a value,
# for the main model and the uncertainty refits (see docs/experiments/background_sampling.md).
# Count: SDM_BG_COUNT (default 25000), capped at the number of valid cells; a fixed count keeps map
# stability and uncertainty layers comparable across species (docs/experiments/background_count.md).
bg_count <- cfg$bg_count
refit_bg_share <- settings$refit_bg_share
main_rm <- settings$main_rm
n_refits <- settings$n_refits
test_kfolds <- settings$test_kfolds
wgs84 <- settings$crs_wgs84
aeac <- settings$crs_aeac

# Helpers: seed_step(), valid_predictor_cells(), sample_background(), select_noncollinear()
source(file.path(repo_dir, "R", "sdm_helpers.R"))
# Per-species results/issues files: write_issue(), write_species_results(), species_completed()
source(file.path(repo_dir, "R", "species_outputs.R"))
# Timing and memory per section: section_profiler() writes Profiling/<species>_profile.csv
source(file.path(repo_dir, "R", "profiling.R"))
# Sections 2-3: prepare_occurrences(), build_study_area()
source(file.path(repo_dir, "R", "occurrences.R"))
source(file.path(repo_dir, "R", "study_area.R"))
# Section 4: prepare_predictors()
source(file.path(repo_dir, "R", "predictors.R"))
# Sections 5-9: remove_na_occurrences(), model_settings(), fit_main_model(), select_best_model()
source(file.path(repo_dir, "R", "model.R"))
# Sections 10-12: estimate_uncertainty(), threshold_10p(), project_outputs(), write_output_rasters()
source(file.path(repo_dir, "R", "uncertainty.R"))
source(file.path(repo_dir, "R", "outputs.R"))

# Plots from the loop go to <output_dir>/Rplots.pdf instead of the data folder (the working
# directory), which should stay input-only. Only when not interactive: RStudio keeps its own device.
if (!interactive()) options(device = function(...) grDevices::pdf(file.path(output_dir, "Rplots.pdf"), ...))

# Sections 0-1 run once per R process; their time goes in the first profiled species' file
setup_seconds <- as.numeric(difftime(Sys.time(), script_start, units = "secs"))

for (i in species_to_run){

  # Skip species that already have a results or issues file (a rerun or a Batch retry), unless
  # --overwrite or SDM_OVERWRITE=true. Overwriting first removes the old outcome file.
  if (species_completed(output_dir, i)) {
    if (!overwrite) {
      message("Skipping ", i, ": already completed (results or issues file exists; use --overwrite to rerun)")
      next
    }
    clear_species_outcome(output_dir, i)
  }

  start_time <- Sys.time()

  # Step 3 profiling: one row per section in Profiling/<species>_profile.csv (see R/profiling.R)
  prof <- section_profiler(file.path(output_dir, "Profiling", paste0(i, "_profile.csv")), temp_dir,
                           setup_seconds = setup_seconds)
  setup_seconds <- NULL  # setup is reported once per R process

  # 2. Occurrences ------------
  myspecies <- i
  species_info <- read_species_info(cfg$data_dir, myspecies)
  occ <- tryCatch(prepare_occurrences(myspecies, species_info, cfg$data_dir, settings, run_seed),
                  species_issue = function(e) e)
  if (inherits(occ, "species_issue")) {
    write_issue(output_dir, myspecies, count = occ$count, issue = occ$issue, stage = occ$stage)
    next
  }
  obs_thin <- occ$thinned
  mode_year <- occ$mode_year
  land_year <- occ$land_year
  prof$mark("2 Occurrences")

  # 3. Study area -------------
  box_extent_analysis_bf <- build_study_area(myspecies, species_info, occ$points_sp, cfg$data_dir, settings)
  prof$mark("3 Study area")

  # 4. Predictors ------------
  # Topography, BIOCLIM, fPAR, lakes and landcover cropped to the study area on the VRM grid, stacked,
  # then one predictor per correlated group (R/predictors.R)
  noncollinear_predictors <- prepare_predictors(cfg$data_dir, box_extent_analysis_bf, land_year, settings,
                                                mark = prof$mark)

  # 5. Background count ----------
  # Fixed count (SDM_BG_COUNT, default 25000), capped at the valid cells in section 7. The 2024 run
  # used a share of study-area cells instead (see docs/CHANGELOG.md).
  background_points <- bg_count

  # 6. Occurrences with NA predictors -----------
  # Only for <= 50 thinned points (open methods question; 5b applies it to all). The 2024 KDE "bias
  # layer" was never used as sampling weights and was removed 2026-12-02 (docs/CHANGELOG.md).
  obs_thin <- tryCatch(remove_na_occurrences(obs_thin, noncollinear_predictors, settings$na_removal_max_points,
                                             settings$min_points),
                       species_issue = function(e) e)
  if (inherits(obs_thin, "species_issue")) {
    write_issue(output_dir, myspecies, count = obs_thin$count, issue = obs_thin$issue, stage = obs_thin$stage)
    next
  }
  prof$mark("5-6 NA removal")

  # 7. Occurrence table and background points ------
  occ_tab <- occurrence_table(obs_thin, wgs84)
  occs <- occ_tab$occs
  occs_df <- occ_tab$occs_df
  bg_valid_cells <- valid_predictor_cells(noncollinear_predictors)
  bg_bias <- main_background(background_points, noncollinear_predictors, bg_valid_cells, run_seed)
  prof$mark("7 Background points")

  # 8. Main model (MaxEnt via ENMeval), selection and variable importance ------
  model_set <- model_settings(nrow(occs_df), cfg$test_mode)
  meth <- model_set$partitions
  features <- model_set$features
  envs_terra <- terra::rast(noncollinear_predictors)  # converted before seeding
  model_species <- fit_main_model(occs_df, envs_terra, bg_bias, model_set, main_rm, cfg$test_mode, test_kfolds,
                                  run_seed)
  prof$mark("8 Main model (ENMevaluate)")
  optimal_model <- select_best_model(ENMeval::eval.results(model_species))
  write_variable_importance(variable_importance(model_species, optimal_model), output_dir, myspecies)
  prof$mark("8.2 Model selection, importance")

  # 9. Prediction of the selected model -------
  best_model_prediction <- predict_best_model(model_species, optimal_model)
  prof$mark("9 Predictions")

  # 10. Uncertainty ---------
  refit_bg_points <- refit_background_count(background_points, length(bg_valid_cells), refit_bg_share)
  cat("Background points: valid cells", length(bg_valid_cells), "| main model", nrow(model_species@bg),
      "| each refit", min(refit_bg_points, length(bg_valid_cells)), "\n")
  uncertainty <- estimate_uncertainty(occs_df, envs_terra, noncollinear_predictors, bg_valid_cells,
                                      refit_bg_points, n_refits, run_seed, mark = prof$mark)
  prof$mark("10.3 Uncertainty CV")

  # 11-12. Threshold, projections and outputs -----------
  write_species_rds(occs, best_model_prediction, output_dir, myspecies)
  threshold <- threshold_10p(best_model_prediction, occs)
  binary <- binary_map(best_model_prediction, threshold)
  prof$mark("11-12 Threshold, RDS")
  layers <- project_outputs(best_model_prediction, uncertainty, binary, aeac, national_grid_crs(cfg$data_dir))
  write_output_rasters(layers, output_dir, myspecies)
  prof$mark("11-12 Project, write rasters")

  run_time <- difftime(Sys.time(), start_time, units = "hours")
  date_run <- as.character(Sys.Date())
  auc_value <- optimal_model$auc.val.avg
  or_value <- optimal_model$or.10p.avg
  model_result <- quality_label(auc_value, or_value)
  row <- results_row(species_name = myspecies, common_landcover_year = mode_year, landcover_year_used = land_year,
                     date_run = date_run, data_point_count = nrow(obs_thin), run_time = run_time,
                     auc_value = auc_value, or_value = or_value, model_result = model_result)

  # 12.3. Run metadata (one JSON per species; counts and settings only, no coordinates)
  write_run_metadata(list(
    species = myspecies,
    date_run = date_run,
    git_commit = git_commit(repo_dir),
    test_mode = cfg$test_mode,
    seed = run_seed,
    java_heap = cfg$java_heap,
    r_version = R.version.string,
    packages = package_versions(c("ENMeval", "predicts", "dismo", "raster", "terra", "sf",
                                  "CoordinateCleaner", "spThin", "rJava")),
    landcover_year_mode = mode_year,
    landcover_year_used = land_year,
    occurrence_points = nrow(occs_df),
    # ENMeval drops occurrences with NA predictors and duplicates within a raster cell, so the
    # model can use fewer points than occurrence_points (which sets the feature classes)
    occurrence_points_model = nrow(model_species@occs),
    partitions = meth,
    n_folds = length(unique(model_species@occs.grp)),
    tune_grid = list(fc = features, rm = main_rm),
    predictors_kept = names(noncollinear_predictors),
    background_valid_cells = length(bg_valid_cells),
    background_main = nrow(model_species@bg),
    background_refit = min(refit_bg_points, length(bg_valid_cells)),
    uncertainty_refits = n_refits,
    selected_fc = as.character(optimal_model$fc),
    selected_rm = as.numeric(as.character(optimal_model$rm)),
    threshold_10p = threshold,
    auc_val_avg = auc_value,
    or_10p_avg = or_value,
    quality_label = model_result,
    run_time_hours = as.numeric(run_time)
  ), output_dir, myspecies)

  # 12.4. Results row, written last: its file marks the species as complete, so a rerun or Batch
  # retry skips it. Combine the per-species files with combine_outputs.R.
  write_species_results(output_dir, myspecies, row)
  prof$mark("12.3-12.4 Metadata, results")

  clear_temp_files(temp_dir)
  prof$mark("Temp cleanup")
}
