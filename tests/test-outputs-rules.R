# Section 10-12 rules (R/uncertainty.R, R/outputs.R), on made-up data.

test_that("refit_background_count caps the refit background at 40% of the valid cells", {
  expect_equal(refit_background_count(25000, 1e6), 25000)
  expect_equal(refit_background_count(25000, 10000), 4000)
  expect_equal(refit_background_count(500, 1001, share = 0.4), 400)
})

test_that("quality_label covers all six AUC/OR combinations and the boundary values", {
  expect_equal(quality_label(0.75, 0.25), "model informative, no issues")
  expect_equal(quality_label(0.9, 0.5), "AUC normal, OR value between 0.25-0.5 - some concern in model predictions")
  expect_equal(quality_label(0.7, 0.3),
               "AUC below 0.75 - not informative, OR value between 0.25-0.5 - some concern in model predictions")
  expect_equal(quality_label(0.8, 0.51), "AUC normal, OR value greater than 0.5 - high concern in model predictions")
  expect_equal(quality_label(0.6, 0.9),
               "AUC below 0.75 - not informative, OR value greater than 0.5 - high concern in model predictions")
  expect_equal(quality_label(0.74, 0.25), "AUC below 0.75 - not informative, OR normal")
  # NA stops with an error (cannot reach here: select_best_model() requires both values)
  expect_error(quality_label(NA, 0.3))
})

test_that("binarize: at or below the threshold is 0, above is 1, NA stays NA", {
  expect_equal(binarize(c(0.1, 0.3, 0.30001, NA), 0.3), c(0, 0, 1, NA))
})

test_that("threshold_10p is the value at position ceiling(10%) of the sorted predictions at the points", {
  r <- make_layer(rep(seq(0.05, 1, by = 0.05), each = 20))  # rows of equal value, 0.05 (north) to 1 (south)
  # 12 points on 12 different rows (row values 0.05 .. 0.6), one point outside the raster
  pts <- data.frame(x = -100.5, y = 56 - (0:11 + 0.5) * 0.05)
  pts <- rbind(pts, data.frame(x = -50, y = 0))
  occs <- sf::st_as_sf(pts, coords = c("x", "y"), crs = 4326)
  # 12 values (NA dropped), ceiling(1.2) = 2nd smallest
  expect_equal(threshold_10p(r, occs), 0.10)
})

test_that("results_row has the 2024 column names, all as text", {
  row <- results_row("Genus species", 2015, 2015, "2026-12-08", 40, as.difftime(0.5, units = "hours"), 0.8, 0.2,
                     "model informative, no issues")
  expect_named(row, c("species_name", "common_landcover_year", "landcover_year_used", "date_run",
                      "data_point_count", "run_time", "auc_value", "or_value", "model_result"))
  expect_true(all(vapply(row, is.character, logical(1))))
  expect_equal(row$run_time, "0.5")
})

test_that("coefficient_of_variation matches raster::cv (sample sd, NA if any layer is NA)", {
  a <- make_layer(c(NA, seq(0.1, 0.9, length.out = 399)))
  layers <- list(a, a * 0.8 + 0.1, a * 1.2)
  ref <- raster::values(raster::cv(raster::stack(layers), na.rm = FALSE))
  got <- raster::values(coefficient_of_variation(layers))
  expect_equal(is.na(got), is.na(ref))
  expect_lt(max(abs(got - ref), na.rm = TRUE), 1e-10)
})
