# Rebuilds the smoke-test reference outputs in tests/reference/<species>/. Run deliberately, only
# when an output change is intended (methods change, fixture rebuild), and say why in the commit.
# From the repo root:
#   Rscript tests/update_reference.R            # all fixture species
#   Rscript tests/update_reference.R "Lepus europaeus"
#
# Runs each species twice in test mode, one after the other, and only saves the reference if the
# two runs match (so a non-reproducible run can't become the reference).

repo_root <- normalizePath(".", winslash = "/")
source(file.path(repo_root, "tests", "helper-smoke.R"))
suppressPackageStartupMessages(library(raster))

args <- commandArgs(trailingOnly = TRUE)
species <- if (length(args)) args else fixture_species(repo_root)

for (sp in species) {
  runs <- file.path(tempdir(), "reference_runs", sp, c("run1", "run2"))
  for (r in runs) {
    res <- run_fixture_pipeline(repo_root, sp, r)
    cat(sprintf("%s (%s): exit %d, %.1f min\n", sp, basename(r), res$status, res$minutes))
    if (res$status != 0) stop("pipeline failed for ", sp, "; log: ", file.path(r, "pipeline.log"))
    if (length(log_problems(res$log))) stop("memory errors in the log for ", sp)
  }
  problems <- compare_with_reference(sp, runs[2], runs[1])
  if (length(problems)) stop("two runs of ", sp, " differ:\n  ", paste(problems, collapse = "\n  "))

  ref_dir <- file.path(repo_root, "tests", "reference", sp)
  unlink(ref_dir, recursive = TRUE)
  for (rel in c(smoke_tables(sp), smoke_rasters(sp))) {
    dir.create(dirname(file.path(ref_dir, rel)), recursive = TRUE, showWarnings = FALSE)
    if (grepl("\\.tif$", rel)) {
      # Same values and data type, DEFLATE-compressed to keep the repo small
      x <- raster::raster(file.path(runs[1], rel))
      raster::writeRaster(x, file.path(ref_dir, rel), datatype = raster::dataType(x),
                          options = "COMPRESS=DEFLATE", overwrite = TRUE)
    } else {
      file.copy(file.path(runs[1], rel), file.path(ref_dir, rel))
    }
  }
  # The copy must still match the run it came from (compression is lossless)
  problems <- compare_with_reference(sp, runs[1], ref_dir)
  if (length(problems)) stop("saved reference differs from the run:\n  ", paste(problems, collapse = "\n  "))
  cat("Reference saved:", ref_dir, "\n")
}
