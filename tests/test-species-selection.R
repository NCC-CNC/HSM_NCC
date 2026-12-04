# Species selection: --species, species list + index, list only, and the test-mode default.

write_list <- function(lines) {
  path <- withr::local_tempfile(fileext = ".txt", .local_envir = parent.frame())
  writeLines(lines, path, useBytes = TRUE)
  path
}
cfg_normal <- sdm_config(character(0))
cfg_test <- sdm_config(c(SDM_TEST_MODE = "true", SDM_OUTPUT_DIR = "out"))
no_cli <- parse_cli_args(character(0))

test_that("arguments are parsed", {
  cli <- parse_cli_args(c("--species-list=a b/list.txt", "--index=3", "--overwrite"))
  expect_equal(cli$species_list, "a b/list.txt")
  expect_identical(cli$index, 3L)
  expect_true(cli$overwrite)
  expect_equal(parse_cli_args(c("--species=Lepus europaeus", "--species=Salix arctica"))$species,
               c("Lepus europaeus", "Salix arctica"))
  expect_true(is.na(no_cli$species_list))
  expect_true(is.na(no_cli$index))
  expect_false(no_cli$overwrite)
})

test_that("bad arguments stop", {
  expect_error(parse_cli_args("--idx=3"), "Unknown argument")
  expect_error(parse_cli_args("Lepus europaeus"), "Unknown argument")
  expect_error(parse_cli_args("--index=-1"), "--index")
  expect_error(parse_cli_args("--index=1.5"), "--index")
  expect_error(parse_cli_args("--species-list="), "no value")
})

test_that("species lists skip comments, blank lines, spaces and a byte-order mark", {
  bom <- intToUtf8(0xFEFF)
  path <- write_list(c(paste0(bom, "# header"), "Lepus europaeus", "", "  Salix arctica  ", "# Ursus americanus"))
  expect_equal(read_species_list(path), c("Lepus europaeus", "Salix arctica"))
})

test_that("empty, missing and duplicate lists stop", {
  expect_error(read_species_list(write_list(c("# only a comment", ""))), "empty")
  expect_error(read_species_list(file.path(tempdir(), "no_such_list.txt")), "not found")
  expect_error(read_species_list(write_list(c("Salix arctica", "Lepus europaeus", "Salix arctica"))),
               "duplicate.*Salix arctica")
})

test_that("the index counts from 0, like BATCH_TASK_INDEX", {
  path <- write_list(c("Lepus europaeus", "Salix arctica", "Ursus americanus"))
  cli <- parse_cli_args(c(paste0("--species-list=", path), "--index=0"))
  expect_equal(select_species(cli, cfg_normal, tempdir()), "Lepus europaeus")
  cli$index <- 2L
  expect_equal(select_species(cli, cfg_normal, tempdir()), "Ursus americanus")
  cli$index <- 3L
  expect_error(select_species(cli, cfg_normal, tempdir()), "out of range.*0 to 2")
})

test_that("a list without an index runs every species, in order", {
  path <- write_list(c("Ursus americanus", "Lepus europaeus"))
  cli <- parse_cli_args(paste0("--species-list=", path))
  expect_equal(select_species(cli, cfg_normal, tempdir()), c("Ursus americanus", "Lepus europaeus"))
})

test_that("env vars work and command-line arguments override them", {
  path <- write_list(c("Lepus europaeus", "Salix arctica"))
  cfg <- sdm_config(c(SDM_SPECIES_LIST = path, BATCH_TASK_INDEX = "1"))
  expect_equal(select_species(no_cli, cfg, tempdir()), "Salix arctica")
  expect_equal(select_species(parse_cli_args("--index=0"), cfg, tempdir()), "Lepus europaeus")
  expect_error(sdm_config(c(BATCH_TASK_INDEX = "x")), "BATCH_TASK_INDEX")
  expect_error(sdm_config(c(SDM_OVERWRITE = "yes")), "SDM_OVERWRITE")
  expect_true(sdm_config(c(SDM_OVERWRITE = "TRUE"))$overwrite)
})

test_that("relative list paths are read from the base folder", {
  dir <- withr::local_tempdir()
  writeLines("Salix arctica", file.path(dir, "list.txt"))
  cli <- parse_cli_args("--species-list=list.txt")
  expect_equal(select_species(cli, cfg_normal, base_dir = dir), "Salix arctica")
})

test_that("--species is used as given and can't be combined with a list or index", {
  cli <- parse_cli_args("--species=Lepus europaeus")
  expect_equal(select_species(cli, cfg_normal, tempdir()), "Lepus europaeus")
  expect_error(select_species(cli, sdm_config(c(BATCH_TASK_INDEX = "0")), tempdir()), "can't be combined")
  cli$species_list <- "list.txt"
  expect_error(select_species(cli, cfg_normal, tempdir()), "can't be combined")
})

test_that("with no selection, test mode uses the species table and normal mode stops", {
  expect_equal(select_species(no_cli, cfg_test, tempdir(), table_species = c("A b", "C d")), c("A b", "C d"))
  expect_error(select_species(no_cli, cfg_normal, tempdir()), "No species chosen")
  expect_error(select_species(parse_cli_args("--index=0"), cfg_normal, tempdir()), "without a species list")
})

test_that("the committed species lists are valid", {
  for (f in list.files(file.path(repo_root, "config", "species_lists"), full.names = TRUE)) {
    expect_gt(length(read_species_list(f)), 0)
  }
})
