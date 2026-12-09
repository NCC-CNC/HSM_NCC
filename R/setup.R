# Run-wide setup: packages, fixed settings, output folders and raster options (sections 0-1).

# Coordinate reference systems. crs_wgs84 is the lon-lat string the 2024 pipeline actually used (the
# cleanup functions file overrode the loop's plain WGS84 string with this +towgs84 version).
crs_wgs84 <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0 "
# Albers Equal Area Conic for Canada (ESRI:102001): area-preserving, used for outputs and the MCP buffer
crs_aeac <- paste("+proj=aea +lat_1=50 +lat_2=70 +lat_0=40 +lon_0=-96 +x_0=0 +y_0=0 +ellps=GRS80",
                  "+datum=NAD83 +units=m +no_defs")

# Packages the pipeline needs. Every call in R/ names its package (raster::crop, dplyr::filter, ...), so
# nothing is attached and the result can't depend on which package masks which. Loading the namespaces
# here only checks they are installed and fails fast (no installs at run time).
#   dismo, predicts: MaxEnt via ENMeval (maxent.jar must be in predicts' java folder)
#   rJava: loaded after options(java.parameters) so the heap size applies
#   rnaturalearthdata: needed by CoordinateCleaner's "countries" test
pipeline_packages <- c("rJava", "raster", "terra", "sf", "sp", "dplyr", "readr", "countrycode", "CoordinateCleaner",
                       "rnaturalearthdata", "spThin", "adehabitatHR", "dismo", "predicts", "ENMeval", "jsonlite")
# Also pinned in renv.lock and installed in the Docker image: tests, lint, the example report, renv itself
dev_packages <- c("testthat", "withr", "lintr", "rmarkdown", "knitr", "renv")
load_pipeline_packages <- function(packages = pipeline_packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop("Missing R packages: ", paste(missing, collapse = ", "),
         ". Install them first (no installs at run time).", call. = FALSE)
  }
  invisible(packages)
}

# Fixed modelling settings. Test mode (SDM_TEST_MODE=true) only reduces repetitions; the rules and
# thresholds are the same.
pipeline_settings <- function(cfg) {
  list(
    crs_wgs84 = crs_wgs84,
    crs_aeac = crs_aeac,
    min_points = 5,                       # fewer points: write an issue and skip the species
    bird_months = 4:8,                    # breeding season filter for TAX_GROUP == "Birds"
    landcover_years = c(1992, 2022),      # landcover year = mode of observation years, clamped
    thin_km = 1,
    mcp_buffer_m = 100000,                # 100 km around the 100% MCP when there is no range map
    collinearity_cutoff = 0.70,
    main_rm = if (cfg$test_mode) c(1) else c(0.5, 1, 2),   # rm grid changed from c(0.05, 0.5, 1) in 2026
    test_kfolds = 3,                      # random k-fold folds in test mode (default 5)
    n_refits = if (cfg$test_mode) 2 else 3,
    # Refits draw at most this share of the valid cells. Without it, a study area with fewer valid cells
    # than the background count gives every refit the same background, so the uncertainty map is 0
    # everywhere (tested 2026-12-02 on Lomatium brandegeei). See docs/CHANGELOG.md.
    refit_bg_share = 0.40
  )
}

# Output folders under cfg$output_dir
# Binary maps at maximum sensitivity + specificity (step 5b)
binary_ss_dir <- "binary_results_sensitivity_specificity"
output_subdirs <- c("Continuous_Results", "Binary_Results", binary_ss_dir, "Results_for_calculations",
                    "Variable Importance", "RDS/Occs", "RDS/Model Predictions", "Model_stats/species",
                    "Model_issues/species", "Model_errors", "Run_metadata", "Profiling", "temp_HMs_to_REMOVE")

# Creates the output folders and sets raster's temp folder. Returns the temp folder.
setup_run <- function(cfg) {
  for (d in output_subdirs) dir.create(file.path(cfg$output_dir, d), recursive = TRUE, showWarnings = FALSE)
  temp_dir <- file.path(cfg$output_dir, "temp_HMs_to_REMOVE")
  # float64 temp files: raster's default (float32) rounds values whenever it works on disk instead of in
  # memory, which depends on free RAM, so results could differ between machines
  raster::rasterOptions(tmpdir = temp_dir, datatype = "FLT8S")
  temp_dir
}

# Deletes raster's temp files (after each species)
clear_temp_files <- function(temp_dir) {
  f <- list.files(temp_dir, include.dirs = FALSE, full.names = TRUE, recursive = TRUE)
  invisible(file.remove(f))
}
