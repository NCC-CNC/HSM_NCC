# One species from start to finish: run_species() skips completed species, runs sections 2-12 and
# records how the species ended. Outcomes:
#   "completed"  results file written (Model_stats/species/<species>.csv), written last
#   "issue"      too few points at some stage: issues file (Model_issues/species/<species>.csv)
#   "error"      anything else: Model_errors/<species>.txt; the species is not marked complete, so a
#                rerun or Batch retry tries it again
#   "skipped"    already has a results or issues file (unless run$overwrite)
#
# run: list(settings = pipeline_settings(cfg), temp_dir = setup_run(cfg), repo_dir, overwrite).
# setup_seconds: time of sections 0-1, written to this species' profile (first species of a process).
run_species <- function(species, cfg, run, setup_seconds = NULL) {
  output_dir <- cfg$output_dir
  if (species_completed(output_dir, species)) {
    if (!run$overwrite) {
      message("Skipping ", species, ": already completed (results or issues file exists; use --overwrite to rerun)")
      return(invisible("skipped"))
    }
    clear_species_outcome(output_dir, species)
  }
  on.exit(clear_temp_files(run$temp_dir), add = TRUE)  # also after an issue or error

  start_time <- Sys.time()
  prof <- section_profiler(file.path(output_dir, "Profiling", paste0(species, "_profile.csv")), run$temp_dir,
                           setup_seconds = setup_seconds)
  # The last section that finished, for the error file
  progress <- new.env()
  progress$section <- "start"
  mark <- function(section) {
    prof$mark(section)
    progress$section <- section
  }

  status <- tryCatch({
    model_species(species, cfg, run, start_time, mark)
    "completed"
  }, species_issue = function(e) {
    write_issue(output_dir, species, count = e$count, issue = e$issue, stage = e$stage)
    "issue"
  }, error = function(e) {
    write_species_error(output_dir, species, conditionMessage(e), progress$section, git_commit(run$repo_dir))
    message("ERROR in ", species, " after section '", progress$section, "': ", conditionMessage(e))
    "error"
  })
  if (status != "error") clear_species_error(output_dir, species)
  invisible(status)
}

# Sections 2-12. Signals species_issue() for too few points; any other error propagates.
model_species <- function(species, cfg, run, start_time, mark) {
  s <- run$settings
  output_dir <- cfg$output_dir
  seed <- cfg$seed

  # 2. Occurrences
  species_info <- read_species_info(cfg$data_dir, species)
  occ <- prepare_occurrences(species, species_info, cfg$data_dir, s, seed)
  mark("2 Occurrences")

  # 3. Study area
  area <- build_study_area(species, species_info, occ$points_sp, cfg$data_dir, s)
  mark("3 Study area")

  # 4. Predictors: cropped to the study area on the VRM grid, one per correlated group
  predictors <- prepare_predictors(cfg$data_dir, area, occ$land_year, s, mark = mark)

  # 5-6. Background count (fixed, capped at the valid cells in 7); the model's points: no NA predictor,
  # one per cell (every species, step 5b)
  model_points <- remove_na_occurrences(occ$thinned, predictors, s$min_points)
  mark("5-6 NA removal")

  # 7. Occurrence table and background points
  occ_tab <- occurrence_table(model_points, s$crs_wgs84)
  valid_cells <- valid_predictor_cells(predictors)
  bg <- main_background(cfg$bg_count, predictors, valid_cells, seed)
  mark("7 Background points")

  # 8. Main model, selection, variable importance
  model_set <- model_settings(nrow(occ_tab$occs_df), cfg$test_mode)
  envs <- terra::rast(predictors)
  # Point values, not the raster: ENMeval then skips its full-extent predictions of every model (5.1)
  values <- point_values(occ_tab$occs_df, bg, envs)
  model <- fit_main_model(values, model_set, s$main_rm, cfg$test_mode, s$test_kfolds, seed)
  mark("8 Main model (ENMevaluate)")
  best <- select_best_model(ENMeval::eval.results(model), n_points = nrow(occ_tab$occs_df))
  write_variable_importance(variable_importance(model, best), output_dir, species)
  mark("8.2 Model selection, importance")

  # 9. Prediction of the selected model
  prediction <- predict_best_model(model, best, envs, values$clamp_ref)
  mark("9 Predictions")

  # 10. Uncertainty
  refit_bg <- refit_background_count(cfg$bg_count, length(valid_cells), s$refit_bg_share)
  cat("Background points: valid cells", length(valid_cells), "| main model", nrow(model@bg),
      "| each refit", min(refit_bg, length(valid_cells)), "\n")
  uncertainty <- estimate_uncertainty(occ_tab$occs_df, envs, predictors, valid_cells, refit_bg, s$n_refits, seed,
                                      mark = mark)
  mark("10.3 Uncertainty CV")

  # 11-12. Thresholds (10th percentile; maximum sensitivity + specificity against the main model's
  # background points), binary maps, projections, rasters
  write_species_rds(occ_tab$occs, prediction, output_dir, species)
  threshold <- threshold_10p(prediction, occ_tab$occs)
  binary <- binary_map(prediction, threshold)
  threshold_ss <- threshold_sens_spec(prediction, occ_tab$occs, values$bg)
  binary_ss <- binary_map(prediction, threshold_ss)
  mark("11-12 Threshold, RDS")
  layers <- project_outputs(prediction, uncertainty, binary, binary_ss, s$crs_aeac, national_grid(cfg$data_dir))
  write_output_rasters(layers, output_dir, species)
  mark("11-12 Project, write rasters")

  # 12.3-12.4. Metadata, then the results row last (marks the species as complete)
  run_time <- difftime(Sys.time(), start_time, units = "hours")
  date_run <- as.character(Sys.Date())
  label <- quality_label(best$auc.val.avg, best$or.10p.avg)
  write_run_metadata(list(
    species = species,
    date_run = date_run,
    git_commit = git_commit(run$repo_dir),
    container_image = container_image(),
    test_mode = cfg$test_mode,
    seed = seed,
    java_heap = cfg$java_heap,
    r_version = R.version.string,
    packages = package_versions(c("ENMeval", "predicts", "dismo", "raster", "terra", "sf",
                                  "CoordinateCleaner", "spThin", "rJava")),
    landcover_year_mode = occ$mode_year,
    landcover_year_used = occ$land_year,
    occurrence_points_thinned = nrow(occ$thinned),
    # After section 6 (no NA predictor, one per cell): sets the feature classes and partitions
    occurrence_points = nrow(occ_tab$occs_df),
    # What ENMeval used; equals occurrence_points since step 5b (kept as a check)
    occurrence_points_model = nrow(model@occs),
    partitions = model_set$partitions,
    n_folds = length(unique(model@occs.grp)),
    tune_grid = list(fc = model_set$features, rm = s$main_rm),
    predictors_kept = names(predictors),
    background_valid_cells = length(valid_cells),
    background_main = nrow(model@bg),
    background_refit = min(refit_bg, length(valid_cells)),
    uncertainty_refits = s$n_refits,
    selected_fc = as.character(best$fc),
    selected_rm = as.numeric(as.character(best$rm)),
    threshold_10p = threshold,
    threshold_sens_spec = threshold_ss,
    auc_val_avg = best$auc.val.avg,
    or_10p_avg = best$or.10p.avg,
    quality_label = label,
    run_time_hours = as.numeric(run_time)
  ), output_dir, species)
  write_species_results(output_dir, species, results_row(
    species_name = species, common_landcover_year = occ$mode_year, landcover_year_used = occ$land_year,
    date_run = date_run, data_point_count = nrow(model_points), run_time = run_time,
    auc_value = best$auc.val.avg, or_value = best$or.10p.avg, model_result = label,
    threshold_sens_spec = threshold_ss
  ))
  mark("12.3-12.4 Metadata, results")
  invisible(NULL)
}
