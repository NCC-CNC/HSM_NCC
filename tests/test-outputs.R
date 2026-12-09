# Per-species results/issues files, completed-species detection and the combine step.

results_row <- function(sp, auc = "0.8") {
  data.frame(species_name = sp, common_landcover_year = "2015", landcover_year_used = "2015",
             date_run = "2026-12-03", data_point_count = "42", run_time = "0.5", auc_value = auc,
             or_value = "0.1", model_result = "model informative, no issues")
}

test_that("an issue is one row with the 2024 columns, and marks the species complete", {
  out <- withr::local_tempdir()
  expect_false(species_completed(out, "Salix arctica"))
  write_issue(out, "Salix arctica", count = 3L, issue = "Less than 5 observations - unable to run",
              stage = "Thinning of species data")
  f <- species_outcome_files(out, "Salix arctica")[["issues"]]
  x <- read.csv(f)
  expect_equal(names(x), c("species_name", "date_run", "data_point_count", "issue", "stage"))
  expect_equal(nrow(x), 1)
  expect_equal(x$data_point_count, 3)
  expect_true(species_completed(out, "Salix arctica"))
  expect_false(file.exists(paste0(f, ".tmp")))
})

test_that("a results file marks the species complete; clearing removes it", {
  out <- withr::local_tempdir()
  write_species_results(out, "Lepus europaeus", results_row("Lepus europaeus"))
  expect_true(species_completed(out, "Lepus europaeus"))
  expect_false(species_completed(out, "Lepus americanus"))
  clear_species_outcome(out, "Lepus europaeus")
  expect_false(species_completed(out, "Lepus europaeus"))
})

test_that("writing again replaces the file instead of appending", {
  out <- withr::local_tempdir()
  write_species_results(out, "Lepus europaeus", results_row("Lepus europaeus", auc = "0.7"))
  write_species_results(out, "Lepus europaeus", results_row("Lepus europaeus", auc = "0.9"))
  x <- read.csv(species_outcome_files(out, "Lepus europaeus")[["results"]])
  expect_equal(x$auc_value, 0.9)
})

test_that("combining gives one file per kind, sorted by species, with the text unchanged", {
  out <- withr::local_tempdir()
  for (sp in c("Ursus americanus", "Lepus europaeus")) write_species_results(out, sp, results_row(sp))
  write_issue(out, "Salix arctica", count = "NULL", issue = "No species data on GBIF", stage = "GBIF export")
  expect_equal(combine_species_files(out), c(results = 2L, issues = 1L))

  combined <- readLines(file.path(out, "Model_stats", "Reported_model_results.csv"))
  per_species <- readLines(species_outcome_files(out, "Lepus europaeus")[["results"]])
  expect_length(combined, 3)
  expect_equal(combined[1:2], per_species)  # header, then Lepus (sorted before Ursus)
  expect_match(combined[3], "^\"Ursus americanus\"")
  issues <- read.csv(file.path(out, "Model_issues", "Reported_model_issues.csv"))
  expect_equal(issues$species_name, "Salix arctica")
  expect_equal(issues$data_point_count, "NULL")

  # Rerunning rebuilds rather than appends
  combine_species_files(out)
  expect_length(readLines(file.path(out, "Model_stats", "Reported_model_results.csv")), 3)
})

test_that("combining with no per-species files writes nothing and removes stale combined files", {
  out <- withr::local_tempdir()
  expect_equal(combine_species_files(out), c(results = 0L, issues = 0L))
  stale <- file.path(out, "Model_issues", "Reported_model_issues.csv")
  dir.create(dirname(stale), recursive = TRUE)
  writeLines("old", stale)
  combine_species_files(out)
  expect_false(file.exists(stale))
})

test_that("files with different columns stop the combine step", {
  out <- withr::local_tempdir()
  write_species_results(out, "Lepus europaeus", results_row("Lepus europaeus"))
  write_species_results(out, "Ursus americanus", results_row("Ursus americanus")[, -2])
  expect_error(combine_species_files(out), "Different columns in: Ursus americanus.csv")
})
