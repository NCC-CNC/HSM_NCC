# Sections 5-9: occurrence table, background points, main MaxEnt model (ENMeval), model selection,
# variable importance and the selected model's prediction.

# Section 6: the points the model gets, for every species (step 5b; 2024 did this only up to 50 thinned
# points and left the rest to ENMeval). Drops points with any NA predictor and keeps one point per
# predictor cell (the first, as ENMeval does), so the feature-class band, partitions, the "< min_points"
# check and the reported count all use the model's points. Points sharing a cell have the same values, so
# the order of the two steps doesn't matter. Signals species_issue() if fewer than min_points remain.
remove_na_occurrences <- function(obs_thin, predictors, min_points = 5) {
  obs <- as.data.frame(obs_thin)[, c("Longitude", "Latitude")]
  vals <- raster::extract(predictors, obs)
  cells <- raster::cellFromXY(predictors, as.matrix(obs))
  keep <- stats::complete.cases(vals) & !duplicated(cells)
  z <- obs[keep, , drop = FALSE]
  rownames(z) <- NULL
  if (nrow(z) < min_points) {
    species_issue(nrow(z), "Less than 5 observations - unable to run", "Removal of NA observations")
  }
  z
}

# Section 7.1: the points as sf (lon-lat) and as a Longitude/Latitude table for ENMeval
occurrence_table <- function(obs_thin, crs) {
  occs <- sf::st_as_sf(x = obs_thin, coords = c("Longitude", "Latitude"), crs = crs)
  occs_df <- data.frame(sf::st_coordinates(occs))
  names(occs_df) <- c("Longitude", "Latitude")
  list(occs = occs, occs_df = occs_df)
}

# Section 7.2: background points, uniform over the cells where every predictor has a value (seed step 3)
main_background <- function(n, predictors, valid_cells, seed) {
  bg <- sample_background(n, predictors, valid_cells, seed = seed, step = 3)
  colnames(bg) <- c("Longitude", "Latitude")
  bg
}

# Section 8.1: feature classes and partition method by number of points (2024 bands). Test mode keeps
# only the first feature class of the band.
model_settings <- function(n_points, test_mode = FALSE) {
  if (n_points <= 10) {
    s <- list(partitions = "jackknife", features = "L")
  } else if (n_points <= 15) {
    s <- list(partitions = "jackknife", features = c("L", "Q", "LQ"))
  } else if (n_points <= 25) {
    s <- list(partitions = "jackknife", features = c("L", "Q", "H", "LQ", "QH"))
  } else if (n_points <= 80) {
    s <- list(partitions = "randomkfold", features = c("L", "Q", "H", "LQ", "QH"))
  } else {
    s <- list(partitions = "randomkfold", features = c("Q", "H", "LQ", "LQP", "QPT"))
  }
  if (test_mode) s$features <- s$features[1]
  s
}

# Point values for ENMevaluate (roadmap 5.1). ENMeval is given the predictor values at the points instead
# of the raster, so it no longer predicts every candidate model over the whole study area (twice: cloglog
# maps and raw maps for AICc, which the pipeline doesn't use). This reproduces exactly what ENMevaluate
# does with a raster (ENMeval 2.0.6): drop occurrences sharing a cell (first kept), then occurrences and
# background points with any NA value. `clamp_ref` is what ENMeval clamps the rasters to: occurrence values
# after duplicate removal but before NA removal (its min/max ignore NAs), plus the background values.
# Checked on Vireo philadelphicus: same points, folds, statistics and maps (docs/experiments/finding2_timing.md).
point_values <- function(occs_df, bg, envs) {
  occs_df <- as.data.frame(occs_df)
  bg <- as.data.frame(bg)
  z <- terra::extract(envs, occs_df, cells = TRUE, ID = FALSE)
  keep <- !duplicated(z[, "cell"])
  occs_vals <- z[keep, names(envs), drop = FALSE]
  occs <- cbind(occs_df[keep, , drop = FALSE], occs_vals)
  bg_vals <- terra::extract(envs, bg, ID = FALSE)
  bg <- cbind(bg, bg_vals)
  list(occs = occs[rowSums(is.na(occs)) == 0, , drop = FALSE],
       bg = bg[rowSums(is.na(bg)) == 0, , drop = FALSE],
       clamp_ref = rbind(occs_vals, bg_vals))
}

# Section 8.1.3: the main model, fitted and evaluated on point values (no raster predictions). In the 2024
# run (ENMeval 2.0.4) `method = meth` overrode `partitions = 'user'`, so ENMeval used jackknife for <= 25
# points and random 5-fold for > 25. ENMeval >= 2.0.5 removed `method`; `partitions = <method>` keeps that
# behaviour (docs/CHANGELOG.md).
fit_main_model <- function(values, model_set, rm, test_mode, test_kfolds, seed) {
  # NULL is ENMeval's default (5 random folds); test mode uses fewer folds
  partition_settings <- if (test_mode && model_set$partitions == "randomkfold") list(kfolds = test_kfolds)
  seed_step(seed, 4)  # random k-fold partitions are drawn inside ENMevaluate
  ENMeval::ENMevaluate(occs = values$occs, bg = values$bg, algorithm = "maxent.jar",
                       partitions = model_set$partitions, partition.settings = partition_settings,
                       tune.args = list(fc = model_set$features, rm = rm),
                       parallel = FALSE, doClamp = TRUE, updateProgress = TRUE)
}

# Section 8.2.3: the selected model, always one row. Only models with both an omission rate and a
# validation AUC are considered; if none has both, signals species_issue() (step 5b; 2024 stopped with an
# error). Order: lowest omission rate (or.10p.avg), then highest validation AUC (as in 2024), then the
# simpler model (step 5b, decided 2026-12-09): fewest feature classes, then highest rm, then ENMeval's order.
# n_points: reported in the issue file.
select_best_model <- function(results, n_points = NA) {
  ok <- results[!is.na(results$or.10p.avg) & !is.na(results$auc.val.avg), , drop = FALSE]
  if (nrow(ok) == 0) {
    species_issue(n_points, "No model could be evaluated (omission rate or AUC missing)", "Model evaluation")
  }
  n_features <- nchar(as.character(ok$fc))
  rm <- as.numeric(as.character(ok$rm))
  ok[order(ok$or.10p.avg, -ok$auc.val.avg, n_features, -rm, seq_len(nrow(ok)))[1], , drop = FALSE]
}

# Section 8.2.4: permutation importance of the selected model, highest first
variable_importance <- function(model, best) {
  vi <- as.data.frame(model@variable.importance[[as.vector(best$tune.args[1])]])[, -2]
  dplyr::arrange(vi, dplyr::desc(.data$permutation.importance))
}

write_variable_importance <- function(vi, output_dir, species) {
  utils::write.csv(vi, file = file.path(output_dir, "Variable Importance", paste0(species, "_variable_importance.csv")))
}

# Cloglog prediction of one fitted MaxEnt model over the study area, as ENMevaluate makes it from a raster
# with doClamp = TRUE: the predictor layers clamped to clamp_ref's range (ENMeval::clamp.vars), then
# MaxEnt's own clamping off. Returns a raster layer.
predict_clamped <- function(mod, envs, clamp_ref) {
  clamped <- ENMeval::clamp.vars(orig.vals = envs, ref.vals = clamp_ref, left = names(envs), right = names(envs))
  raster::raster(ENMeval::enm.maxent.jar@predict(mod, clamped, list(pred.type = "cloglog", doClamp = FALSE)))
}

# Section 9: prediction of the selected model, named as ENMeval names its prediction layers
predict_best_model <- function(model, best, envs, clamp_ref) {
  tune <- as.character(best$tune.args)
  prediction <- predict_clamped(model@models[[tune]], envs, clamp_ref)
  names(prediction) <- tune
  prediction
}
