# Loaded by testthat before the tests. testthat runs with the working directory set to tests/.
repo_root <- normalizePath("..", winslash = "/")
source(file.path(repo_root, "R", "config.R"))
source(file.path(repo_root, "R", "setup.R"))
source(file.path(repo_root, "R", "occurrences.R"))
source(file.path(repo_root, "R", "study_area.R"))
source(file.path(repo_root, "R", "predictors.R"))
source(file.path(repo_root, "R", "model.R"))
source(file.path(repo_root, "R", "uncertainty.R"))
source(file.path(repo_root, "R", "outputs.R"))
source(file.path(repo_root, "R", "run_species.R"))
source(file.path(repo_root, "R", "sdm_helpers.R"))
source(file.path(repo_root, "R", "species_selection.R"))
source(file.path(repo_root, "R", "species_outputs.R"))
source(file.path(repo_root, "R", "profiling.R"))
suppressPackageStartupMessages(library(raster))

# A raster layer on a small made-up grid filled with the given values
make_layer <- function(values, nrow = 20, ncol = 20) {
  r <- raster::raster(nrows = nrow, ncols = ncol, xmn = -101, xmx = -100, ymn = 55, ymx = 56,
                      crs = "+proj=longlat +datum=WGS84 +no_defs")
  raster::values(r) <- values
  r
}
