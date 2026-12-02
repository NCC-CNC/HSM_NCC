# End-to-end smoke test: runs the pipeline in test mode on each fixture species (one at a time)
# and compares the outputs with tests/reference/. Slow (a few minutes per species), so it only
# runs when SDM_RUN_SMOKE=true. PowerShell:
#   $env:SDM_RUN_SMOKE = "true"; & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" -e "testthat::test_dir('tests')"

for (sp in fixture_species(repo_root)) {
  test_that(paste("smoke test:", sp), {
    skip_if_not(identical(tolower(Sys.getenv("SDM_RUN_SMOKE")), "true"),
                "set SDM_RUN_SMOKE=true to run the smoke test")
    ref_dir <- file.path(repo_root, "tests", "reference", sp)
    expect_true(dir.exists(ref_dir), info = paste("no reference for", sp, "- run tests/update_reference.R"))

    run_dir <- file.path(tempdir(), "smoke", sp)
    res <- run_fixture_pipeline(repo_root, sp, run_dir)
    message(sprintf("%s: %.1f min", sp, res$minutes))
    if (res$minutes > 10) warning(sprintf("%s took %.1f min (target: under 10)", sp, res$minutes))

    expect_equal(res$status, 0, info = paste(tail(res$log, 30), collapse = "\n"))
    expect_length(log_problems(res$log), 0)
    if (res$status != 0 || !dir.exists(ref_dir)) return()

    problems <- compare_with_reference(sp, run_dir, ref_dir)
    expect(length(problems) == 0, paste(c("outputs differ from the reference:", problems), collapse = "\n  "))
  })
}
