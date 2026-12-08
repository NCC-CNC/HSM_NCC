# Section 10: uncertainty. The model is refitted n_refits times with a new background draw each time
# (fc = "L", rm = 1, block partitions); uncertainty is the coefficient of variation across the refits'
# predictions.

# Refit background: the main-model count, but at most `share` of the valid cells, so refits differ even
# when the main model uses every valid cell
refit_background_count <- function(bg_count, n_valid_cells, share = 0.40) {
  min(bg_count, round(share * n_valid_cells))
}

# Seeds: background draw seed + 10k + 2, partitions seed + 10k + 3 for refit k (as in 2024).
# mark(section) is called after each refit (profiling).
estimate_uncertainty <- function(occs_df, envs, predictors, valid_cells, n_bg, n_refits, seed,
                                 mark = function(section) NULL) {
  models <- vector("list", n_refits)
  for (k in seq_len(n_refits)) {
    cat(paste0("Testing background points_model_", k), "\n")
    bg <- sample_background(n_bg, predictors, valid_cells, seed = seed, step = 10 * k + 2)
    colnames(bg) <- colnames(occs_df)
    seed_step(seed, 10 * k + 3)
    models[[k]] <- ENMeval::ENMevaluate(occs = occs_df, envs = envs, bg = bg, algorithm = "maxent.jar",
                                        partitions = "block", tune.args = list(fc = "L", rm = 1),
                                        parallel = FALSE, updateProgress = TRUE)
    mark(paste("10 Uncertainty refit", k))
  }
  predictions <- raster::stack(lapply(models, function(m) raster::raster(ENMeval::eval.predictions(m))))
  raster::cv(predictions, na.rm = FALSE)
}
