# Sections 5-9: occurrence table, background points, main MaxEnt model (ENMeval), model selection,
# variable importance and the selected model's prediction.

# Section 6: drops thinned points with any NA predictor, only for species with up to max_points thinned
# points (2024 rule; step 5b applies it to every species). Signals species_issue() if fewer than
# min_points remain.
remove_na_occurrences <- function(obs_thin, predictors, max_points = 50, min_points = 5) {
  if (nrow(obs_thin) > max_points) return(obs_thin)
  z <- stats::na.omit(data.frame(obs_thin, raster::extract(predictors, obs_thin)))
  if (nrow(z) < min_points) {
    species_issue(nrow(z), "Less than 5 observations - unable to run", "Removal of NA observations")
  }
  dplyr::select(z, "Longitude", "Latitude")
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

# Section 8.1.3: the main model. In the 2024 run (ENMeval 2.0.4) `method = meth` overrode
# `partitions = 'user'`, so ENMeval used jackknife for <= 25 points and random 5-fold for > 25.
# ENMeval >= 2.0.5 removed `method`; `partitions = <method>` keeps that behaviour (docs/CHANGELOG.md).
# ENMeval >= 2.0.5 only accepts terra SpatRaster predictors.
fit_main_model <- function(occs_df, envs, bg, model_set, rm, test_mode, test_kfolds, seed) {
  # NULL is ENMeval's default (5 random folds); test mode uses fewer folds
  partition_settings <- if (test_mode && model_set$partitions == "randomkfold") list(kfolds = test_kfolds)
  seed_step(seed, 4)  # random k-fold partitions are drawn inside ENMevaluate
  ENMeval::ENMevaluate(occs = occs_df, envs = envs, bg = bg, algorithm = "maxent.jar",
                       partitions = model_set$partitions, partition.settings = partition_settings,
                       tune.args = list(fc = model_set$features, rm = rm),
                       parallel = FALSE, doClamp = TRUE, updateProgress = TRUE)
}

# Section 8.2.3: lowest omission rate (or.10p.avg), ties broken by highest validation AUC. Ties on both
# still return several rows (known issue, fixed in step 5b).
select_best_model <- function(results) {
  best <- dplyr::filter(results, !is.na(.data$or.10p.avg))
  best <- dplyr::filter(best, .data$or.10p.avg == min(.data$or.10p.avg))
  dplyr::filter(best, .data$auc.val.avg == max(.data$auc.val.avg))
}

# Section 8.2.4: permutation importance of the selected model, highest first
variable_importance <- function(model, best) {
  vi <- as.data.frame(model@variable.importance[[as.vector(best$tune.args[1])]])[, -2]
  dplyr::arrange(vi, dplyr::desc(.data$permutation.importance))
}

write_variable_importance <- function(vi, output_dir, species) {
  utils::write.csv(vi, file = file.path(output_dir, "Variable Importance", paste0(species, "_variable_importance.csv")))
}

# Section 9: cloglog prediction of the selected model, as a raster layer. The layer name selects the
# same layer the 2024 factor index did.
predict_best_model <- function(model, best) {
  raster::raster(ENMeval::eval.predictions(model)[[as.character(best$tune.args)]])
}
