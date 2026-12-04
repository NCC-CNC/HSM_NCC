# Occurrence cleaning, thinning and conversion (HSM_species_cleanup_functions.R).
# All coordinates here are made up: a small grid in an empty part of northern Manitoba.
invisible(capture.output(suppressMessages(suppressWarnings(
  source(file.path(repo_root, "HSM_species_cleanup_functions.R"))
))))

fake_records <- function(n) {
  data.frame(
    id = seq_len(n),
    scientificName = "Testus fixturus",
    decimalLongitude = -100.5 + 0.05 * ((seq_len(n) - 1) %% 5),
    decimalLatitude = 55.3 + 0.05 * ((seq_len(n) - 1) %/% 5),
    countryCode = "CA",
    coordinateUncertaintyInMeters = 30,
    basisOfRecord = "HUMAN_OBSERVATION",
    individualCount = 1,
    year = 2015,
    month = 6
  )
}

test_that("clean_gbif_data applies the coordinate, uncertainty, basis and count filters", {
  d <- fake_records(20)
  d$decimalLatitude[2] <- NA                       # incomplete coordinates
  d$coordinateUncertaintyInMeters[3] <- 5000       # > 1 km
  d$coordinateUncertaintyInMeters[4] <- NA         # unknown uncertainty is kept
  d$coordinateUncertaintyInMeters[10] <- 1000      # exactly 1 km is kept
  d$basisOfRecord[5] <- "PRESERVED_SPECIMEN"
  d$basisOfRecord[11] <- "OCCURRENCE"
  d$individualCount[6] <- 0
  d$individualCount[7] <- 99
  d$individualCount[8] <- 98
  d$individualCount[9] <- NA
  cl <- suppressMessages(suppressWarnings(clean_gbif_data(d)))
  expect_setequal(cl$id, setdiff(1:20, c(2, 3, 5, 6, 7)))
})

test_that("clean_gbif_data works when optional columns are missing", {
  d <- fake_records(12)[, c("id", "scientificName", "decimalLongitude", "decimalLatitude", "countryCode")]
  cl <- suppressMessages(suppressWarnings(clean_gbif_data(d)))
  expect_equal(nrow(cl), 12)
})

test_that("thin_data keeps one of each cluster closer than 1 km, and is reproducible", {
  d <- fake_records(4)
  d$decimalLongitude <- c(-100.5, -100.3, -100.1, -99.9)  # ~13 km apart
  d$decimalLatitude <- 55.3
  # two more records within ~100 m of the first one
  near <- d[c(1, 1), ]
  near$decimalLongitude <- near$decimalLongitude + c(0.001, 0.0015)
  d <- rbind(d, near)

  set.seed(1)
  t1 <- suppressMessages(thin_data(d))
  set.seed(1)
  t2 <- suppressMessages(thin_data(d))
  expect_equal(nrow(t1), 4)
  expect_identical(t1, t2)
  expect_named(t1, c("Longitude", "Latitude"))
})

test_that("convert_spatial_points returns lon-lat SpatialPoints", {
  pts <- convert_spatial_points(data.frame(Longitude = c(-100.5, -100.4), Latitude = c(55.3, 55.4)))
  expect_s4_class(pts, "SpatialPoints")
  expect_equal(length(pts), 2)
  expect_true(grepl("longlat", sp::proj4string(pts)))
})
