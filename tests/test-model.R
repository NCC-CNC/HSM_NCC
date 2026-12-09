# Section 5-9 rules (R/model.R), on made-up data. The MaxEnt fit itself is covered by the smoke test.

test_that("model_settings uses the 2024 feature-class and partition bands at every edge", {
  band <- function(n) {
    s <- model_settings(n)
    paste(s$partitions, paste(s$features, collapse = ","))
  }
  expect_equal(band(5), "jackknife L")
  expect_equal(band(10), "jackknife L")
  expect_equal(band(11), "jackknife L,Q,LQ")
  expect_equal(band(15), "jackknife L,Q,LQ")
  expect_equal(band(16), "jackknife L,Q,H,LQ,QH")
  expect_equal(band(25), "jackknife L,Q,H,LQ,QH")
  expect_equal(band(26), "randomkfold L,Q,H,LQ,QH")
  expect_equal(band(80), "randomkfold L,Q,H,LQ,QH")
  expect_equal(band(81), "randomkfold Q,H,LQ,LQP,QPT")
})

test_that("model_settings in test mode keeps only the band's first feature class", {
  expect_equal(model_settings(100, test_mode = TRUE)$features, "Q")
  expect_equal(model_settings(100, test_mode = TRUE)$partitions, "randomkfold")
  expect_equal(model_settings(12, test_mode = TRUE)$features, "L")
})

test_that("select_best_model takes the lowest omission rate, then the highest AUC, ignoring NA", {
  res <- data.frame(tune.args = c("a", "b", "c", "d", "e"), fc = c("L", "LQ", "L", "LQ", "L"),
                    rm = factor(c(1, 1, 1, 1, 1)), or.10p.avg = c(0.2, 0.1, NA, 0.1, 0.05),
                    auc.val.avg = c(0.9, 0.7, 0.99, 0.8, NA))
  expect_equal(select_best_model(res)$tune.args, "d")  # "e" has no AUC, "c" no OR
})

test_that("select_best_model breaks ties on OR and AUC by the simpler model, and returns one row", {
  res <- data.frame(tune.args = c("LQH_0.5", "LQ_0.5", "LQ_2", "Q_1", "H_1"),
                    fc = factor(c("LQH", "LQ", "LQ", "Q", "H")), rm = factor(c(0.5, 0.5, 2, 1, 1)),
                    or.10p.avg = c(0.1, 0.1, 0.1, 0.1, 0.1), auc.val.avg = c(0.8, 0.8, 0.8, 0.7, 0.8))
  # Q_1 has a lower AUC; of the rest, H_1 has the fewest feature classes
  expect_equal(select_best_model(res)$tune.args, "H_1")
  res <- res[1:3, ]  # same OR and AUC: LQ beats LQH, then rm 2 beats rm 0.5
  expect_equal(select_best_model(res)$tune.args, "LQ_2")
  res$rm <- factor(c(0.5, 2, 2))  # identical in every rule: the first in ENMeval's order
  expect_equal(select_best_model(res)$tune.args, "LQ_0.5")
})

test_that("select_best_model signals an issue when no model has both OR and AUC", {
  res <- data.frame(tune.args = c("a", "b"), fc = c("L", "L"), rm = c(1, 2), or.10p.avg = c(NA, 0.1),
                    auc.val.avg = c(0.8, NA))
  e <- tryCatch(select_best_model(res, n_points = 12), species_issue = function(e) e)
  expect_s3_class(e, "species_issue")
  expect_equal(e$count, 12)
  expect_equal(e$stage, "Model evaluation")
})

test_that("remove_na_occurrences drops NA points and same-cell duplicates for any number of points", {
  r <- make_layer(c(rep(NA, 200), rep(1, 200)))  # northern half NA (rows fill from north)
  pts <- data.frame(Longitude = rep(-100.5, 8), Latitude = c(55.1, 55.2, 55.3, 55.4, 55.6, 55.7, 55.8, 55.9))
  kept <- remove_na_occurrences(pts, r, min_points = 3)
  expect_equal(kept, pts[1:4, ])
  # 60 points (above the old 50-point limit): 30 in the NA half are dropped too
  many <- data.frame(Longitude = -100.975 + 0.05 * rep(0:19, 3)[1:60],
                     Latitude = rep(c(55.125, 55.375, 55.875), each = 20))
  expect_equal(nrow(remove_na_occurrences(many, r)), 40)
  # Same cell (0.05 degree cells): first point kept, extra columns dropped
  dup <- data.frame(Longitude = c(-100.51, -100.52, -100.41), Latitude = c(55.11, 55.12, 55.11), id = 1:3)
  kept <- remove_na_occurrences(dup, r, min_points = 1)
  expect_equal(kept, data.frame(Longitude = c(-100.51, -100.41), Latitude = c(55.11, 55.11)))
  e <- tryCatch(remove_na_occurrences(pts, r, min_points = 5), species_issue = function(e) e)
  expect_s3_class(e, "species_issue")
  expect_equal(e$count, 4)
  expect_equal(e$stage, "Removal of NA observations")
})

test_that("occurrence_table returns sf points and a Longitude/Latitude table", {
  t <- occurrence_table(data.frame(Longitude = c(-100.5, -100.4), Latitude = c(55.3, 55.4)), crs_wgs84)
  expect_s3_class(t$occs, "sf")
  expect_equal(t$occs_df, data.frame(Longitude = c(-100.5, -100.4), Latitude = c(55.3, 55.4)))
})

test_that("point_values drops same-cell duplicates then NA points, and keeps NA rows in the clamp reference", {
  a <- terra::rast(make_layer(c(seq_len(200), rep(NA, 200))))  # southern half NA in layer a (rows fill from north)
  b <- terra::rast(make_layer(seq_len(400) * 10))
  envs <- c(a, b)
  names(envs) <- c("a", "b")
  occs <- data.frame(Longitude = c(-100.52, -100.521, -100.32, -100.52),
                     Latitude = c(55.92, 55.921, 55.82, 55.12))  # 2nd shares the 1st's cell; 4th has a = NA
  bg <- matrix(c(-100.22, -100.62, 55.72, 55.22), ncol = 2, dimnames = list(NULL, c("Longitude", "Latitude")))
  v <- point_values(occs, bg, envs)
  expect_equal(nrow(v$occs), 2)                       # duplicate and NA point removed
  expect_equal(names(v$occs), c("Longitude", "Latitude", "a", "b"))
  expect_equal(nrow(v$bg), 1)                         # background point with a = NA removed
  expect_equal(nrow(v$clamp_ref), 3 + 2)              # 3 occurrences after duplicate removal + 2 background
  expect_true(anyNA(v$clamp_ref$a))
  expect_equal(max(v$clamp_ref$b), max(terra::extract(envs, occs, ID = FALSE)$b))
})
