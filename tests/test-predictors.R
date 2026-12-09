# Section 4 helpers (R/predictors.R), on small made-up rasters.

named_layer <- function(value, name) {
  r <- make_layer(rep(value, 400))
  names(r) <- name
  r
}

test_that("BIOCLIM names are WorldClim's names for bio_1 .. bio_19 (2024 bug fixed in step 5b)", {
  n <- bioclim_layer_names()
  expect_length(unique(n), 19)
  expect_equal(n[c(1, 7, 12, 19)], c("Annual_Mean_Temperature", "Temperature_Annual_Range", "Annual_Precipitation",
                                     "Precipitation_of_Coldest_Quarter"))
  expect_equal(make.names(n), n)  # valid names: raster and MaxEnt keep them as they are
})

test_that("stack_predictors keeps the 2024 order and drops all-zero fPAR and landcover layers", {
  topo <- lapply(c("Vector_Ruggedness_Measure", "Roughness", "Slope", "Eastness", "Northness"),
                 function(n) named_layer(1, n))
  lakes <- named_layer(0, "Lakes_percentage")  # lakes are kept even when 0 everywhere
  fpar <- list(named_layer(2, "fpar_b1"), named_layer(0, "fpar_b2"), named_layer(3, "fpar_b3"))
  bio <- lapply(paste0("bio", 1:19), function(n) named_layer(4, n))
  lc <- lapply(landcover_stack_order, function(n) named_layer(if (n == "Snow_and_ice") 0 else 1, n))
  s <- stack_predictors(topo, lakes, fpar, bio, lc)
  expect_equal(names(s), c("Vector_Ruggedness_Measure", "Roughness", "Slope", "Eastness", "Northness",
                           "Lakes_percentage", "fpar_b1", "fpar_b3", paste0("bio", 1:19),
                           setdiff(landcover_stack_order, "Snow_and_ice")))
})

test_that("read_landcover reads the landcover year's files and returns them in stack order", {
  dir <- withr::local_tempdir()
  for (k in seq_len(nrow(landcover_layers))) {
    cls <- landcover_layers$class[k]
    d <- file.path(dir, "Data", "Landcover", paste0(cls, "_reclass"))
    dir.create(d, recursive = TRUE)
    raster::writeRaster(make_layer(rep(k, 400)), file.path(d, paste0("landcover_2005_", cls, "_resample.tif")))
  }
  bbox <- sf::st_bbox(c(xmin = -100.9, xmax = -100.1, ymin = 55.1, ymax = 55.9), crs = sf::st_crs(4326))
  area <- sf::st_as_sf(sf::st_as_sfc(bbox))
  lc <- suppressWarnings(read_landcover(dir, area, 2005))
  expect_equal(vapply(lc, names, character(1)), landcover_stack_order)
  # each layer carries its own file's value
  expect_equal(raster::maxValue(lc[[3]]), which(landcover_layers$name == "Grassland"))
})
