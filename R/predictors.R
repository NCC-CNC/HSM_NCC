# Section 4: predictors, cropped and masked to the study area on the VRM grid (~1 km). The order of
# crop / mask / resample differs between groups, as in 2024; keep it, because it decides which edge
# cells have values:
#   VRM (the template):          crop -> mask
#   other topography, fPAR, lakes: crop -> resample (nearest neighbour, to VRM) -> mask
#   BIOCLIM: crop, then mask, then resample
#   landcover:                   crop -> mask (files are already on the 1 km grid)

topography_layers <- data.frame(
  file = c("roughness", "slope", "eastness", "northness"),
  name = c("Roughness", "Slope", "Eastness", "Northness")
)
fpar_layers <- data.frame(
  band = 1:3,
  name = c("Cummulative_annual_productivity_b1", "Minimum_annual_productivity_b2", "Variation_annual_productivity_b3")
)
# Read order of the landcover files; the stack uses landcover_stack_order (both as in 2024)
landcover_layers <- data.frame(
  class = c("bare_areas", "cropland", "flooded_vegetation", "grassland", "other_vegetation", "snow_ice", "forests",
            "urban"),
  name = c("Bare_areas", "Cropland", "Flooded_vegetation", "Grassland", "Other_vegetation", "Snow_and_ice",
           "Tree_cover", "Urban_areas")
)
landcover_stack_order <- c("Bare_areas", "Cropland", "Grassland", "Flooded_vegetation", "Other_vegetation",
                           "Snow_and_ice", "Tree_cover", "Urban_areas")
# BIOCLIM layer names: WorldClim's names for bio_1 .. bio_19 (step 5b). The 2024 code assigned every name
# to bio_1, so bio_1 was labelled "Precipitation of Coldest Quarter", bio_2-19 kept their file names, and
# bio_7 was listed as "Min Temperature of Coldest Month" instead of Temperature Annual Range.
bioclim_layer_names <- function() {
  c("Annual_Mean_Temperature", "Mean_Diurnal_Range", "Isothermality", "Temperature_Seasonality",
    "Max_Temperature_of_Warmest_Month", "Min_Temperature_of_Coldest_Month", "Temperature_Annual_Range",
    "Mean_Temperature_of_Wettest_Quarter", "Mean_Temperature_of_Driest_Quarter",
    "Mean_Temperature_of_Warmest_Quarter", "Mean_Temperature_of_Coldest_Quarter", "Annual_Precipitation",
    "Precipitation_of_Wettest_Month", "Precipitation_of_Driest_Month", "Precipitation_Seasonality",
    "Precipitation_of_Wettest_Quarter", "Precipitation_of_Driest_Quarter", "Precipitation_of_Warmest_Quarter",
    "Precipitation_of_Coldest_Quarter")
}

crop_mask <- function(r, area) raster::mask(raster::crop(r, area), area)
crop_resample_mask <- function(r, area, template) {
  raster::mask(raster::resample(raster::crop(r, area), template, method = "ngb"), area)
}

# 4.1 Topography. Returns VRM (the template for the other groups) first.
read_topography <- function(data_dir, area) {
  path <- function(f) file.path(data_dir, "Data", "Topographic_Index", paste0(f, "_1KMmn_GMTEDmd.tif"))
  vrm <- crop_mask(raster::raster(path("vrm")), area)
  names(vrm) <- "Vector_Ruggedness_Measure"
  others <- lapply(seq_len(nrow(topography_layers)), function(k) {
    r <- crop_resample_mask(raster::raster(path(topography_layers$file[k])), area, vrm)
    names(r) <- topography_layers$name[k]
    r
  })
  c(list(vrm), others)
}

# 4.2 WorldClim 2.1 BIOCLIM 1-19
read_bioclim <- function(data_dir, area, template) {
  layers <- lapply(1:19, function(k) {
    f <- file.path(data_dir, "bioclim_t", "climate", "wc2.1_30s", paste0("wc2.1_30s_bio_", k, ".tif"))
    r <- raster::resample(crop_mask(raster::raster(f), area), template, method = "ngb")
    names(r) <- bioclim_layer_names()[k]
    r
  })
  layers
}

# 4.3 fPAR / DHI: each band averaged over all files in Data/fpar_can. Each file is read and cropped once
# for all its bands (roadmap 5.2; 2024 read every file once per band). Cropping a multi-band file and then
# taking one band gives the same values as cropping that band.
read_fpar <- function(data_dir, area, template) {
  files <- list.files(file.path(data_dir, "Data", "fpar_can"), pattern = ".tif$", full.names = TRUE)
  cropped <- lapply(files, function(f) raster::crop(raster::brick(f), area))
  lapply(seq_len(nrow(fpar_layers)), function(k) {
    bands <- raster::stack(lapply(cropped, function(b) b[[fpar_layers$band[k]]]))
    r <- raster::mask(raster::resample(raster::calc(bands, mean), template, method = "ngb"), area)
    names(r) <- fpar_layers$name[k]
    r
  })
}

# 4.4 Lakes: 100 m lake cells summed to 1 km (percentage of the cell)
read_lakes <- function(data_dir, area, template) {
  lakes_100m <- raster::crop(raster::raster(file.path(data_dir, "Data", "Lakes", "Lakes_100_wgs84.tif")), area)
  r <- raster::mask(raster::resample(raster::aggregate(lakes_100m, fact = 10, fun = sum), template, method = "ngb"),
                    area)
  names(r) <- "Lakes_percentage"
  r
}

# 4.5 Landcover classes for the landcover year. Returned in stack order.
read_landcover <- function(data_dir, area, land_year) {
  layers <- lapply(seq_len(nrow(landcover_layers)), function(k) {
    cls <- landcover_layers$class[k]
    f <- file.path(data_dir, "Data", "Landcover", paste0(cls, "_reclass"),
                   paste0("landcover_", land_year, "_", cls, "_resample.tif"))
    r <- crop_mask(raster::raster(f), area)
    names(r) <- landcover_layers$name[k]
    r
  })
  names(layers) <- landcover_layers$name
  unname(layers[landcover_stack_order])
}

# 4.6 Stack in the 2024 order: topography, lakes, fPAR, BIOCLIM, landcover. fPAR and landcover layers
# that are 0 everywhere in the study area are dropped.
stack_predictors <- function(topography, lakes, fpar, bioclim, landcover) {
  nonzero <- function(layers) Filter(function(r) raster::maxValue(r) != 0, layers)
  raster::stack(c(topography, list(lakes), nonzero(fpar), bioclim, nonzero(landcover)))
}

# Section 4 for one species: all predictors, then one per correlated group (4.7, select_noncollinear()).
# mark(section) is called after each step (profiling).
prepare_predictors <- function(data_dir, area, land_year, settings, mark = function(section) NULL) {
  topography <- read_topography(data_dir, area)
  template <- topography[[1]]
  mark("4.1 Topography")
  bioclim <- read_bioclim(data_dir, area, template)
  mark("4.2 BIOCLIM")
  fpar <- read_fpar(data_dir, area, template)
  mark("4.3 fPAR")
  lakes <- read_lakes(data_dir, area, template)
  mark("4.4 Lakes")
  landcover <- read_landcover(data_dir, area, land_year)
  mark("4.5 Landcover")
  predictors <- stack_predictors(topography, lakes, fpar, bioclim, landcover)
  rm(topography, bioclim, fpar, lakes, landcover)
  gc()
  mark("4.6 Stack predictors")
  keep <- select_noncollinear(predictors, cutoff = settings$collinearity_cutoff)
  noncollinear <- raster::stack(raster::subset(predictors, keep))
  mark("4.7 Collinearity")
  noncollinear
}
