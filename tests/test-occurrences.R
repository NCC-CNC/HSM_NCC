# Section 2-3 rules (R/occurrences.R, R/study_area.R, species_issue in R/species_outputs.R).
# Made-up data only.

test_that("mode_year picks the most frequent year, ties to the year seen first", {
  expect_equal(mode_year(c(2001, 2005, 2005, 2010)), 2005)
  expect_equal(mode_year(c(2010, 2001, 2001, 2010)), 2010)
  expect_equal(mode_year(2015), 2015)
})

test_that("landcover_year clamps the mode to 1992-2022", {
  expect_equal(landcover_year(1980), 1992)
  expect_equal(landcover_year(1992), 1992)
  expect_equal(landcover_year(2010), 2010)
  expect_equal(landcover_year(2022), 2022)
  expect_equal(landcover_year(2025), 2022)
})

test_that("filter_birds keeps months 4-8 for birds only, and stops on NA TAX_GROUP as in 2024", {
  d <- data.frame(month = 1:12)
  expect_equal(filter_birds(d, "Birds")$month, 4:8)
  expect_equal(filter_birds(d, "Mammals")$month, 1:12)
  expect_error(filter_birds(d, NA))
})

test_that("species_issue signals a condition with count, issue and stage", {
  e <- tryCatch(species_issue(3, "Less than 5 observations - unable to run", "Thinning of species data"),
                species_issue = function(e) e)
  expect_s3_class(e, "species_issue")
  expect_equal(e$count, 3)
  expect_equal(e$stage, "Thinning of species data")
  expect_match(conditionMessage(e), "Thinning of species data")
})

test_that("prepare_occurrences signals an issue when a stage leaves fewer than 5 points", {
  dir <- withr::local_tempdir()
  occ_dir <- file.path(dir, "Data", "2026_01_21_CA_GBIF_List")
  dir.create(occ_dir, recursive = TRUE)
  utils::write.csv(data.frame(scientificName = "Testus fixturus", decimalLongitude = -100.5,
                              decimalLatitude = 55.3, countryCode = "CA", year = 2015, month = 6),
                   file.path(occ_dir, "Testus fixturus.csv"), row.names = FALSE)
  e <- tryCatch(suppressMessages(prepare_occurrences("Testus fixturus", data.frame(TAX_GROUP = "Mammals"), dir,
                                                     pipeline_settings(list(test_mode = TRUE)), 2026)),
                species_issue = function(e) e)
  expect_s3_class(e, "species_issue")
  expect_equal(e$count, 1)
  expect_equal(e$stage, "GBIF export")
})

test_that("build_study_area buffers the 100% MCP by 100 km when there is no range map", {
  pts <- convert_spatial_points(data.frame(Longitude = c(-100.5, -100.3, -100.4, -100.45, -100.35),
                                           Latitude = c(55.3, 55.3, 55.5, 55.4, 55.35)))
  settings <- pipeline_settings(list(test_mode = TRUE))
  area <- suppressWarnings(build_study_area("Testus fixturus", data.frame(Range = "No"), pts, tempdir(), settings))
  expect_s3_class(area, "sf")
  # The buffered polygon reaches ~100 km (~0.9 degrees of latitude) beyond the points
  bb <- sf::st_bbox(area)
  expect_gt(bb[["ymax"]], 55.5 + 0.85)
  expect_lt(bb[["ymin"]], 55.3 - 0.85)
})
