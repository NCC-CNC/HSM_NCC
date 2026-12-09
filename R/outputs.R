# Sections 11-12: thresholds, binary maps, projections, written rasters and RDS files, quality label,
# results row and run metadata.

# 10th-percentile training-presence value: the prediction at the occurrence points, sorted, value number
# ceiling(10% of the points). At least 90% of the points have a value at or above it.
threshold_10p <- function(prediction, occs) {
  vals <- raster::extract(prediction, occs)
  vals <- vals[!is.na(vals)]
  sort(vals)[ceiling(length(vals) * 0.1)]
}

# Maximum sensitivity + specificity (maxSSS; Liu et al. 2005, 2013), decided 2026-12-09. Sensitivity: share
# of the model's occurrence points with prediction >= t; specificity: share of the main model's background
# points with prediction < t (no true absences). Every observed prediction value is a candidate t; ties go
# to the lowest t. Same rule as predicts::pa_evaluate()'s max_spec_sens, but exact (predicts shifts the
# candidates by 1e-4 and uses quantiles above 1000 points). bg: Longitude/Latitude table.
threshold_sens_spec <- function(prediction, occs, bg) {
  p <- raster::extract(prediction, occs)
  a <- raster::extract(prediction, as.matrix(as.data.frame(bg)[, c("Longitude", "Latitude")]))
  p <- sort(p[!is.na(p)])
  a <- sort(a[!is.na(a)])
  t <- sort(unique(c(p, a)))
  # findInterval(left.open = TRUE) counts the values strictly below each t
  sens <- 1 - findInterval(t, p, left.open = TRUE) / length(p)
  spec <- findInterval(t, a, left.open = TRUE) / length(a)
  t[which.max(sens + spec)]
}

# Presence (1) at or above the threshold, 0 below, NA stays NA (step 5b; 2024 classed cells equal to the
# threshold as 0)
binarize <- function(x, threshold) {
  ifelse(x >= threshold, 1, 0)
}

binary_map <- function(prediction, threshold) {
  raster::calc(prediction, fun = function(x) binarize(x, threshold))
}

# RDS copies of the occurrence points and the selected model's prediction. readAll: if raster holds the
# layer in a temp file, the RDS would store only a pointer to it, and the temp folder is emptied after
# each species.
write_species_rds <- function(occs, prediction, output_dir, species) {
  readr::write_rds(occs, file.path(output_dir, "RDS", "Occs", species))
  readr::write_rds(if (raster::fromDisk(prediction)) raster::readAll(prediction) else prediction,
                   file.path(output_dir, "RDS", "Model Predictions", species))
}

# Continuous (bilinear) and binary (nearest neighbour) layers reprojected at 1000 m: to Albers for
# calculations, and onto the national grid's cells for delivery (step 5b, decided 2026-12-09: same CRS,
# resolution and cell origin as Data/national_grid/constant_grid.tif, extent = the species' extent snapped
# outwards to those cells, so maps of different species stack cell for cell; nothing outside the grid's own
# extent is cut off). binary: 10th-percentile map; binary_ss: maximum sensitivity + specificity map.
project_outputs <- function(prediction, uncertainty, binary, binary_ss, crs_aeac, nat_grid) {
  proj <- function(r, crs, method) raster::projectRaster(r, crs = crs, res = 1000, method = method)
  template <- national_grid_template(prediction, nat_grid)
  to_grid <- function(r, method) raster::projectRaster(r, to = template, method = method)
  list(continuous_aeac = proj(prediction, crs_aeac, "bilinear"),
       uncertainty_aeac = proj(uncertainty, crs_aeac, "bilinear"),
       binary_aeac = proj(binary, crs_aeac, "ngb"),
       binary_ss_aeac = proj(binary_ss, crs_aeac, "ngb"),
       continuous_nat = to_grid(prediction, "bilinear"),
       uncertainty_nat = to_grid(uncertainty, "bilinear"),
       binary_nat = to_grid(binary, "ngb"),
       binary_ss_nat = to_grid(binary_ss, "ngb"))
}

# Empty layer on the national grid's cells covering r's extent (projected to the grid's CRS)
national_grid_template <- function(r, nat_grid) {
  ext <- raster::extent(raster::projectExtent(r, raster::crs(nat_grid)))
  raster::raster(raster::alignExtent(ext, nat_grid, snap = "out"), res = raster::res(nat_grid),
                 crs = raster::crs(nat_grid))
}

# The national grid (header only; its values are not read)
national_grid <- function(data_dir) {
  raster::raster(file.path(data_dir, "Data", "national_grid", "constant_grid.tif"))
}

# Continuous and uncertainty as float32 (as in 2024), binary as unsigned integer
write_output_rasters <- function(layers, output_dir, species) {
  out <- function(dir, suffix) file.path(output_dir, dir, paste0(species, suffix, ".tif"))
  write <- function(r, file, type) {
    raster::writeRaster(r, filename = file, options = c("TFW = YES"), datatype = type, overwrite = TRUE)
  }
  write(layers$continuous_nat, out("Continuous_Results", "_continuous"), "FLT4S")
  write(layers$uncertainty_nat, out("Continuous_Results", "_uncertainty"), "FLT4S")
  write(layers$binary_nat, out("Binary_Results", ""), "INT4U")
  write(layers$continuous_aeac, out("Results_for_calculations", "_continuous"), "FLT4S")
  write(layers$uncertainty_aeac, out("Results_for_calculations", "_uncertainty"), "FLT4S")
  write(layers$binary_aeac, out("Results_for_calculations", "_binary"), "INT4U")
  # Sensitivity + specificity binaries: same names as the 10th-percentile ones, both in one folder
  write(layers$binary_ss_nat, out(binary_ss_dir, ""), "INT4U")
  write(layers$binary_ss_aeac, out(binary_ss_dir, "_binary"), "INT4U")
}

# Quality label from validation AUC and omission rate. AUC >= 0.75 is informative; OR <= 0.25 normal,
# 0.25-0.5 some concern, > 0.5 high concern. NA AUC or OR stops with an error; it cannot happen, because
# select_best_model() only selects models with both values (step 5b).
quality_label <- function(auc, or) {
  label <- NULL
  if (auc >= 0.75 && or <= 0.25) label <- "model informative, no issues"
  if (auc >= 0.75 && or > 0.25 && or <= 0.5) {
    label <- "AUC normal, OR value between 0.25-0.5 - some concern in model predictions"
  }
  if (auc < 0.75 && or > 0.25 && or <= 0.5) {
    label <- "AUC below 0.75 - not informative, OR value between 0.25-0.5 - some concern in model predictions"
  }
  if (auc >= 0.75 && or > 0.5) label <- "AUC normal, OR value greater than 0.5 - high concern in model predictions"
  if (auc < 0.75 && or > 0.5) {
    label <- "AUC below 0.75 - not informative, OR value greater than 0.5 - high concern in model predictions"
  }
  if (auc < 0.75 && or <= 0.25) label <- "AUC below 0.75 - not informative, OR normal"
  if (is.null(label)) stop("No quality label for AUC ", auc, " and OR ", or, call. = FALSE)
  label
}

# One-row results table: the columns of Results_2024/Model_stats/Reported_model_results.csv, then
# threshold_sens_spec (step 5b).
# cbind() makes every value text, as in 2024.
results_row <- function(species_name, common_landcover_year, landcover_year_used, date_run, data_point_count,
                        run_time, auc_value, or_value, model_result, threshold_sens_spec) {
  data.frame(cbind(species_name, common_landcover_year, landcover_year_used, date_run, data_point_count,
                   run_time, auc_value, or_value, model_result, threshold_sens_spec))
}

# One JSON per species: settings, counts and results only, never coordinates
write_run_metadata <- function(metadata, output_dir, species) {
  jsonlite::write_json(metadata, file.path(output_dir, "Run_metadata", paste0(species, "_run_metadata.json")),
                       auto_unbox = TRUE, digits = NA, pretty = TRUE)
}
