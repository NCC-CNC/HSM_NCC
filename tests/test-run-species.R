# How run_species() ends a species (R/run_species.R): error file for unexpected errors (species not
# complete, so it is retried), issues file for too few points, skip when complete. Made-up data only;
# these paths stop before any raster or MaxEnt work.

species <- "Testus fixturus"

local_run <- function() {
  data_dir <- withr::local_tempdir(.local_envir = parent.frame())
  output_dir <- withr::local_tempdir(.local_envir = parent.frame())
  dir.create(file.path(data_dir, "Data", "species_list"), recursive = TRUE)
  utils::write.csv(data.frame(Sci_Name = species, TAX_GROUP = "Mammals", Range = "No"),
                   file.path(data_dir, "Data", "species_list", "updated_species_list_taxonomy.csv"), row.names = FALSE)
  cfg <- sdm_config(c(SDM_DATA_DIR = data_dir, SDM_OUTPUT_DIR = output_dir, SDM_TEST_MODE = "true"))
  temp_dir <- file.path(output_dir, "temp_HMs_to_REMOVE")
  dir.create(temp_dir)
  list(cfg = cfg, run = list(settings = pipeline_settings(cfg), temp_dir = temp_dir, repo_dir = repo_root,
                             overwrite = FALSE))
}

write_records <- function(cfg, n) {
  d <- file.path(cfg$data_dir, "Data", "2026_01_21_CA_GBIF_List")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(data.frame(scientificName = species, decimalLongitude = -100.5, decimalLatitude = 55.3,
                              countryCode = "CA", year = 2015, month = 6)[rep(1, n), ],
                   file.path(d, paste0(species, ".csv")), row.names = FALSE)
}

test_that("an unexpected error writes Model_errors/, not an outcome file, and the species is retried", {
  x <- local_run()
  # no occurrence file: reading it fails
  status <- suppressMessages(suppressWarnings(run_species(species, x$cfg, x$run)))
  expect_equal(status, "error")
  err <- species_error_file(x$cfg$output_dir, species)
  expect_true(file.exists(err))
  expect_match(readLines(err)[3], "last finished section: start")
  expect_false(species_completed(x$cfg$output_dir, species))

  # The retry runs it again; with 1 record it ends as an issue and the error file is removed
  write_records(x$cfg, 1)
  status <- suppressMessages(suppressWarnings(run_species(species, x$cfg, x$run)))
  expect_equal(status, "issue")
  expect_false(file.exists(err))
  expect_true(file.exists(species_outcome_files(x$cfg$output_dir, species)[["issues"]]))

  # Now complete: skipped
  expect_equal(suppressMessages(run_species(species, x$cfg, x$run)), "skipped")
})

test_that("run_species clears raster temp files even when the species fails", {
  x <- local_run()
  writeLines("x", file.path(x$run$temp_dir, "leftover.grd"))
  suppressMessages(suppressWarnings(run_species(species, x$cfg, x$run)))
  expect_length(list.files(x$run$temp_dir), 0)
})
