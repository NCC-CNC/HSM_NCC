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

test_that("binarize: below the threshold is 0, at or above is 1, NA stays NA", {
  expect_equal(binarize(c(0.1, 0.29999, 0.3, 0.30001, NA), 0.3), c(0, 0, 1, 1, NA))
})

# Points on the rows of a layer whose rows have values 0.05 (north) .. 1 (south)
row_layer <- function() make_layer(rep(seq(0.05, 1, by = 0.05), each = 20))
points_at <- function(values) data.frame(Longitude = -100.5, Latitude = 56 - (round(values / 0.05) - 0.5) * 0.05)

test_that("threshold_sens_spec maximizes sensitivity + specificity, ties to the lowest threshold", {
  r <- row_layer()
  occs <- sf::st_as_sf(points_at(c(0.4, 0.45, 0.5, 0.55, 0.6)), coords = c("Longitude", "Latitude"), crs = 4326)
  bg <- points_at(seq(0.05, 0.5, by = 0.05))
  # t = 0.40: sensitivity 5/5, specificity 7/10 (best); t = 0.45: 4/5 + 8/10; t = 0.35: 5/5 + 6/10
  expect_equal(threshold_sens_spec(r, occs, bg), 0.40)
  # t = 0.5 and t = 0.6 both give 1.5: the lower wins
  occs <- sf::st_as_sf(points_at(c(0.5, 0.6)), coords = c("Longitude", "Latitude"), crs = 4326)
  expect_equal(threshold_sens_spec(r, occs, points_at(c(0.4, 0.55))), 0.5)
})

test_that("threshold_sens_spec matches predicts::pa_evaluate's max_spec_sens within its 1e-4 offset", {
  set.seed(1)
  r <- make_layer(stats::runif(400))
  cells <- sample(400, 260)
  xy <- raster::xyFromCell(r, cells)
  pts <- data.frame(Longitude = xy[, 1], Latitude = xy[, 2])
  occs <- sf::st_as_sf(pts[1:60, ], coords = c("Longitude", "Latitude"), crs = 4326)
  bg <- pts[61:260, ]
  ref <- predicts::pa_evaluate(raster::extract(r, occs), raster::extract(r, as.matrix(bg)))@thresholds$max_spec_sens
  expect_lt(abs(threshold_sens_spec(r, occs, bg) - ref), 1.0001e-4)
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

test_that("results_row has the 2024 column names then threshold_sens_spec, all as text", {
  row <- results_row("Genus species", 2015, 2015, "2026-12-08", 40, as.difftime(0.5, units = "hours"), 0.8, 0.2,
                     "model informative, no issues", 0.42)
  expect_named(row, c("species_name", "common_landcover_year", "landcover_year_used", "date_run",
                      "data_point_count", "run_time", "auc_value", "or_value", "model_result", "threshold_sens_spec"))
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

test_that("national_grid_template lines up with the national grid's cells and covers the layer", {
  # A 10 x 10 corner of the grid (as in the fixtures): only CRS, resolution and origin matter
  nat <- raster::raster(nrows = 10, ncols = 10, xmn = -2500000, xmx = -2490000, ymn = 4890000, ymx = 4900000,
                        crs = "+proj=aea +lat_0=40 +lon_0=-96 +lat_1=50 +lat_2=70 +x_0=0 +y_0=0 +datum=WGS84 +units=m")
  r <- make_layer(seq_len(400))  # 1 x 1 degree near 55.5 N, 100.5 W: far outside that corner
  t <- national_grid_template(r, nat)
  expect_equal(raster::res(t), c(1000, 1000))
  expect_equal(raster::origin(t), raster::origin(nat))
  expect_true(raster::compareCRS(t, nat))
  covered <- raster::extent(raster::projectExtent(r, raster::crs(nat)))
  expect_true(raster::xmin(t) <= raster::xmin(covered) && raster::xmax(t) >= raster::xmax(covered) &&
                raster::ymin(t) <= raster::ymin(covered) && raster::ymax(t) >= raster::ymax(covered))
  expect_lt(raster::xmax(t) - raster::xmax(covered), 1000)  # snapped by less than one cell
})
