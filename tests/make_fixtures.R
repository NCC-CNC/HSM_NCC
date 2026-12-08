# Builds the smoke-test fixtures in tests/fixtures/<species>/data/ from the full data folder.
# Run once by hand from the repo root (re-run only to rebuild the fixtures, then update the reference):
#   Rscript tests/make_fixtures.R
# Reads SDM_DATA_DIR (default C:/HSM_NCC) and SDM_SEED (default 2026).
#
# Each fixture folder mirrors the data folder layout, so the pipeline runs unchanged with
# SDM_DATA_DIR pointing at it. Predictors are clipped to the species' study area (plus a margin)
# and aggregated from ~1 km to ~5 km so a test-mode run takes minutes.
#
# Only non-sensitive species (not flagged by Source, Threat or COSEWIC_ID) may be used: fixtures
# are committed to git. Nothing here prints occurrence coordinates.

source(file.path("R", "config.R"))
source(file.path("R", "sdm_helpers.R"))
source(file.path("R", "setup.R"))
source(file.path("R", "occurrences.R"))  # clean_gbif_data(), thin_data()
suppressPackageStartupMessages({
  library(sf)
  library(adehabitatHR)
})

cfg <- sdm_config(c(Sys.getenv(), SDM_OUTPUT_DIR = tempdir()))
data_dir <- cfg$data_dir
fixture_root <- file.path("tests", "fixtures")

aeac <- "+proj=aea +lat_1=50 +lat_2=70 +lat_0=40 +lon_0=-96 +x_0=0 +y_0=0 +ellps=GRS80 +datum=NAD83 +units=m +no_defs"
agg_factor <- 5        # ~1 km -> ~5 km
margin_deg <- 1        # extra margin around the study area bounding box, degrees

# study_area: "mcp" uses the real MCP rule (100% MCP of the points, buffered 100 km).
# "synthetic_range" writes a made-up range polygon (convex hull of the cleaned points buffered 50 km)
# and marks the species Range = "Yes", so the range-map branch is tested without a species at risk.
fixture_species <- list(
  list(name = "Lepus europaeus", study_area = "mcp"),
  list(name = "Lomatium brandegeei", study_area = "synthetic_range")
)

species_table <- read.csv(file.path(data_dir, "Data/species_list/updated_species_list_taxonomy.csv"))

is_sensitive <- function(row) {
  row$Source %in% c("ECCC_SAR", "ECCC_CH", "NSC_SAR", "NSC_END") ||
    !(is.na(row$COSEWIC_ID) || row$COSEWIC_ID %in% c("", "NA")) ||
    !(is.na(row$Threat) || row$Threat %in% c("", "NA", "LC"))
}

write_tif <- function(x, path, ...) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  raster::writeRaster(x, path, datatype = "FLT4S", options = c("COMPRESS=DEFLATE"), overwrite = TRUE, ...)
}

# Crops a ~1 km layer to the fixture extent and aggregates it to ~5 km (mean of non-NA cells)
clip_agg <- function(x, ext) {
  raster::aggregate(raster::crop(x, ext), fact = agg_factor, fun = mean, na.rm = TRUE)
}

for (sp_def in fixture_species) {
  sp_name <- sp_def$name
  cat("\n== Fixture:", sp_name, "\n")
  row <- species_table[species_table$Sci_Name == sp_name, ]
  if (nrow(row) != 1) stop("Expected one species-table row for ", sp_name)
  if (is_sensitive(row)) stop(sp_name, " is flagged as sensitive; it must not be used as a fixture")

  out <- file.path(fixture_root, sp_name, "data")
  unlink(out, recursive = TRUE)
  dir.create(file.path(out, "Data", "species_list"), recursive = TRUE)

  # Occurrences: copy of the species file
  occ_rel <- file.path("Data", "2026_01_21_CA_GBIF_List", paste0(sp_name, ".csv"))
  dir.create(file.path(out, dirname(occ_rel)), recursive = TRUE)
  file.copy(file.path(data_dir, occ_rel), file.path(out, occ_rel))

  # Same cleaning and landcover-year rule as the pipeline (sections 2.3-2.4)
  occ <- suppressMessages(readr::read_csv(file.path(data_dir, occ_rel), show_col_types = FALSE))
  cl <- clean_gbif_data(occ)
  if (row$TAX_GROUP %in% "Birds") cl <- dplyr::filter(cl, month %in% 4:8)
  uniq <- unique(cl$year)
  mode_year <- uniq[which.max(tabulate(match(cl$year, uniq)))]
  land_year <- min(max(mode_year, 1992), 2022)
  cat("Cleaned records:", nrow(cl), "| landcover year:", land_year, "\n")

  pts <- st_as_sf(cl, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)

  # Study area, to set the clip extent
  if (sp_def$study_area == "synthetic_range") {
    range_poly <- pts |>
      st_transform(aeac) |>
      st_union() |>
      st_convex_hull() |>
      st_buffer(50000) |>
      st_simplify(dTolerance = 5000) |>
      st_transform(4326)
    range_sf <- st_sf(note = "SYNTHETIC test fixture, not an ECCC range map", geometry = range_poly)
    dir.create(file.path(out, "Data", "ECCC_Polygons"), recursive = TRUE)
    st_write(range_sf, file.path(out, "Data", "ECCC_Polygons", paste0(sp_name, ".shp")), quiet = TRUE)
    row$Range <- "Yes"
    study_area <- range_sf
  } else {
    row$Range <- "No"
    # Unthinned points: their MCP contains the MCP of any thinned subset
    sp_pts <- sp::SpatialPoints(cbind(cl$decimalLongitude, cl$decimalLatitude),
                                proj4string = sp::CRS("+proj=longlat +datum=WGS84"))
    study_area <- mcp(sp_pts, percent = 100) |>
      st_as_sf() |>
      st_transform(aeac) |>
      st_buffer(100000) |>
      st_transform(4326)
  }
  bb <- st_bbox(study_area)
  ext <- raster::extent(bb["xmin"] - margin_deg, bb["xmax"] + margin_deg,
                        bb["ymin"] - margin_deg, bb["ymax"] + margin_deg)

  write.csv(row, file.path(out, "Data", "species_list", "updated_species_list_taxonomy.csv"), row.names = FALSE)

  # Topography: VRM is the pipeline's template grid
  topo <- c("vrm", "roughness", "slope", "eastness", "northness")
  for (t in topo) {
    rel <- file.path("Data", "Topographic_Index", paste0(t, "_1KMmn_GMTEDmd.tif"))
    write_tif(clip_agg(raster::raster(file.path(data_dir, rel)), ext), file.path(out, rel))
  }
  template <- raster::raster(file.path(out, "Data", "Topographic_Index", "vrm_1KMmn_GMTEDmd.tif"))

  # BIOCLIM 1-19
  for (b in 1:19) {
    rel <- file.path("bioclim_t", "climate", "wc2.1_30s", paste0("wc2.1_30s_bio_", b, ".tif"))
    write_tif(clip_agg(raster::raster(file.path(data_dir, rel)), ext), file.path(out, rel))
  }

  # DHI / fPAR: every .tif, bands 1-3 (the only bands the pipeline reads)
  for (f in list.files(file.path(data_dir, "Data", "fpar_can"), pattern = ".tif$")) {
    rel <- file.path("Data", "fpar_can", f)
    bands <- raster::stack(lapply(1:3, function(k) raster::raster(file.path(data_dir, rel), band = k)))
    write_tif(clip_agg(bands, ext), file.path(out, rel))
  }

  # Lakes: 100 m -> 500 m, scaled so that the pipeline's aggregate(fact = 10, fun = sum) still gives
  # the share of lake cells per (now 5 km) cell: a 500 m cell holds (lake 100 m cells) / 25, and
  # 100 of them summed give (lake cells) / 2500 * 100.
  rel <- file.path("Data", "Lakes", "Lakes_100_wgs84.tif")
  lakes <- raster::crop(raster::raster(file.path(data_dir, rel)), ext)
  # raster::aggregate passes na.rm to fun, so the argument keeps that name
  lakes <- raster::aggregate(lakes, fact = 5, fun = function(x, na.rm = TRUE) {  # nolint: object_name_linter.
    if (all(is.na(x))) NA else sum(x, na.rm = TRUE) / 25
  })
  write_tif(lakes, file.path(out, rel))

  # Landcover: the 8 classes for this species' landcover year. The pipeline stacks them without
  # resampling, so they must land on the same grid as the template.
  classes <- c("bare_areas", "cropland", "flooded_vegetation", "grassland", "other_vegetation",
               "snow_ice", "forests", "urban")
  for (cls in classes) {
    rel <- file.path("Data", "Landcover", paste0(cls, "_reclass"),
                     paste0("landcover_", land_year, "_", cls, "_resample.tif"))
    lc <- clip_agg(raster::raster(file.path(data_dir, rel)), ext)
    if (!raster::compareRaster(lc, template, stopiffalse = FALSE)) stop("Landcover grid differs from VRM: ", rel)
    write_tif(lc, file.path(out, rel))
  }

  # National grid: only its CRS is used, so a 10 x 10 cell corner is enough
  rel <- file.path("Data", "national_grid", "constant_grid.tif")
  nat <- raster::raster(file.path(data_dir, rel))
  write_tif(raster::crop(nat, raster::extent(nat, 1, 10, 1, 10)), file.path(out, rel))

  size_mb <- sum(file.info(list.files(out, recursive = TRUE, full.names = TRUE))$size) / 1e6
  cat("Template grid:", raster::nrow(template), "x", raster::ncol(template), "cells | fixture size:",
      round(size_mb, 1), "MB\n")
}
