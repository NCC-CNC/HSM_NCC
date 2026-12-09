# Smoke-test helpers: run the pipeline in test mode on one fixture species and compare its outputs
# with the saved reference in tests/reference/<species>/. Used by test-smoke.R and update_reference.R.

smoke_seed <- 2026

# The outputs compared with the reference, relative to the output folder
smoke_rasters <- function(sp) {
  c(continuous_nat = file.path("Continuous_Results", paste0(sp, "_continuous.tif")),
    uncertainty_nat = file.path("Continuous_Results", paste0(sp, "_uncertainty.tif")),
    binary_nat = file.path("Binary_Results", paste0(sp, ".tif")),
    continuous_aeac = file.path("Results_for_calculations", paste0(sp, "_continuous.tif")),
    uncertainty_aeac = file.path("Results_for_calculations", paste0(sp, "_uncertainty.tif")),
    binary_aeac = file.path("Results_for_calculations", paste0(sp, "_binary.tif")),
    binary_ss_nat = file.path("binary_results_sensitivity_specificity", paste0(sp, ".tif")),
    binary_ss_aeac = file.path("binary_results_sensitivity_specificity", paste0(sp, "_binary.tif")))
}
smoke_tables <- function(sp) {
  c(metadata = file.path("Run_metadata", paste0(sp, "_run_metadata.json")),
    variable_importance = file.path("Variable Importance", paste0(sp, "_variable_importance.csv")))
}

# Where smoke runs write their outputs: SDM_SMOKE_DIR if set (CI keeps it to upload the logs),
# otherwise a folder in the session's temp dir
smoke_output_root <- function() {
  dir <- Sys.getenv("SDM_SMOKE_DIR")
  if (dir == "") file.path(tempdir(), "smoke") else dir
}

fixture_species <- function(root) {
  list.dirs(file.path(root, "tests", "fixtures"), recursive = FALSE, full.names = FALSE)
}

# Runs the pipeline in a fresh R process (own 4 GB Java heap) in test mode. Returns the exit
# status, run time in minutes and log text. One process at a time: MaxEnt runs must not overlap.
# fresh = FALSE keeps earlier outputs in output_dir (to check that completed species are skipped).
# args: extra command-line arguments (default: none, so test mode runs every species in the table).
run_fixture_pipeline <- function(root, sp, output_dir, fresh = TRUE, log_name = "pipeline.log", args = character(0)) {
  if (fresh) unlink(output_dir, recursive = TRUE)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(output_dir, log_name)
  env <- c(SDM_TEST_MODE = "true",
           SDM_DATA_DIR = file.path(root, "tests", "fixtures", sp, "data"),
           SDM_OUTPUT_DIR = output_dir,
           SDM_SEED = as.character(smoke_seed),
           SDM_BG_COUNT = NA, SDM_JAVA_HEAP = NA,  # NA unsets: use the test-mode defaults
           SDM_SPECIES_LIST = NA, BATCH_TASK_INDEX = NA, SDM_OVERWRITE = NA)
  start <- Sys.time()
  rscript <- file.path(R.home("bin"), "Rscript")
  status <- withr::with_envvar(env, withr::with_dir(
    root,
    system2(rscript, c("run_pipeline.R", args), stdout = log_file, stderr = log_file)
  ))
  list(status = status,
       minutes = as.numeric(difftime(Sys.time(), start, units = "mins")),
       log = readLines(log_file, warn = FALSE))
}

# Metadata fields that must match exactly, and those compared with a tolerance. The rest (date,
# commit, run time, package and R versions, heap) are expected to differ between runs.
metadata_exact <- c("species", "test_mode", "seed", "landcover_year_mode", "landcover_year_used",
                    "occurrence_points_thinned", "occurrence_points", "occurrence_points_model", "partitions",
                    "n_folds", "tune_grid",
                    "predictors_kept",
                    "background_valid_cells", "background_main", "background_refit",
                    "uncertainty_refits", "selected_fc", "selected_rm", "quality_label")
metadata_tol <- c("threshold_10p", "threshold_sens_spec", "auc_val_avg", "or_10p_avg")

# Tolerances (absolute)
tol_stat <- 1e-6      # AUC, OR, threshold
tol_raster <- 1e-5    # continuous and uncertainty cells (float32 rounding seen up to 4e-6)
tol_importance <- 1e-4

# Compares a run's outputs with the reference. Returns a character vector of differences
# (empty when everything matches).
compare_with_reference <- function(sp, run_dir, ref_dir) {
  found <- new.env()  # collects the differences; add() appends to it
  found$problems <- character(0)
  add <- function(...) found$problems <- c(found$problems, paste0(...))

  run_meta <- jsonlite::read_json(file.path(run_dir, smoke_tables(sp)[["metadata"]]))
  ref_meta <- jsonlite::read_json(file.path(ref_dir, smoke_tables(sp)[["metadata"]]))
  for (f in metadata_exact) {
    if (!identical(run_meta[[f]], ref_meta[[f]])) {
      add("metadata ", f, ": ", jsonlite::toJSON(run_meta[[f]], auto_unbox = TRUE), " vs reference ",
          jsonlite::toJSON(ref_meta[[f]], auto_unbox = TRUE))
    }
  }
  for (f in metadata_tol) {
    a <- run_meta[[f]]
    b <- ref_meta[[f]]
    if (is.null(a) || is.null(b) || abs(a - b) > tol_stat) add("metadata ", f, ": ", a, " vs reference ", b)
  }

  vi_path <- smoke_tables(sp)[["variable_importance"]]
  run_vi <- read.csv(file.path(run_dir, vi_path))
  ref_vi <- read.csv(file.path(ref_dir, vi_path))
  if (!identical(run_vi$variable, ref_vi$variable)) {
    add("variable importance order differs")
  } else {
    # The pipeline writes only permutation.importance (percent.contribution is dropped)
    d <- max(abs(run_vi$permutation.importance - ref_vi$permutation.importance))
    if (d > tol_importance) add("variable importance: max difference ", signif(d, 3))
  }

  for (key in names(smoke_rasters(sp))) {
    rel <- smoke_rasters(sp)[[key]]
    a <- raster::raster(file.path(run_dir, rel))
    b <- raster::raster(file.path(ref_dir, rel))
    if (!raster::compareRaster(a, b, stopiffalse = FALSE, crs = TRUE, res = TRUE, orig = TRUE)) {
      add(key, ": grid differs (extent, resolution or CRS)")
      next
    }
    va <- raster::values(a)
    vb <- raster::values(b)
    if (!identical(is.na(va), is.na(vb))) {
      add(key, ": NA mask differs in ", sum(is.na(va) != is.na(vb)), " cells")
      next
    }
    ok <- !is.na(va)
    if (grepl("^binary", key)) {
      n_diff <- sum(va[ok] != vb[ok])
      if (n_diff > 0) add(key, ": ", n_diff, " cells differ")
    } else {
      d <- if (any(ok)) max(abs(va[ok] - vb[ok])) else 0
      if (d > tol_raster) add(key, ": max difference ", signif(d, 3))
    }
  }
  found$problems
}

# Lines in a pipeline log that mean the results can't be trusted (see CLAUDE.md)
log_problems <- function(log) grep("OutOfMemoryError|OpenBLAS error", log, value = TRUE)
