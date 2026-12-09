# Section 10: uncertainty. The model is refitted n_refits times with a new background draw each time
# (fc = "L", rm = 1, block partitions); uncertainty is the coefficient of variation across the refits'
# predictions.

# Refit background: the main-model count, but at most `share` of the valid cells, so refits differ even
# when the main model uses every valid cell
refit_background_count <- function(bg_count, n_valid_cells, share = 0.40) {
  min(bg_count, round(share * n_valid_cells))
}

# Each refit is fitted on point values and predicted once, clamped to its own points' range, exactly as
# ENMevaluate does with a raster (point_values(), predict_clamped(); roadmap 5.1). ENMevaluate's default
# doClamp = TRUE applies, as in 2024. Seeds: background draw seed + 10k + 2, partitions seed + 10k + 3 for
# refit k (as in 2024). mark(section) is called after each refit (profiling).
estimate_uncertainty <- function(occs_df, envs, predictors, valid_cells, n_bg, n_refits, seed,
                                 mark = function(section) NULL) {
  predictions <- vector("list", n_refits)
  for (k in seq_len(n_refits)) {
    cat(paste0("Testing background points_model_", k), "\n")
    bg <- sample_background(n_bg, predictors, valid_cells, seed = seed, step = 10 * k + 2)
    colnames(bg) <- colnames(occs_df)
    values <- point_values(occs_df, bg, envs)
    seed_step(seed, 10 * k + 3)
    model <- ENMeval::ENMevaluate(occs = values$occs, bg = values$bg, algorithm = "maxent.jar",
                                  partitions = "block", tune.args = list(fc = "L", rm = 1),
                                  parallel = FALSE, updateProgress = TRUE)
    predictions[[k]] <- predict_clamped(model@models[[1]], envs, values$clamp_ref)
    mark(paste("10 Uncertainty refit", k))
  }
  coefficient_of_variation(predictions)
}

# Coefficient of variation (%) across layers, cell by cell: 100 * sample sd / mean; NA if any layer is NA.
# Same as raster::cv(na.rm = FALSE) up to floating-point rounding (max 8.5e-14 on Vireo philadelphicus),
# but computed by terra in C++: 0.01 min instead of 1-3 min (roadmap 5.3). Returns a raster layer.
coefficient_of_variation <- function(layers) {
  s <- terra::rast(lapply(layers, terra::rast))
  raster::raster(100 * terra::stdev(s, pop = FALSE) / terra::mean(s))
}
