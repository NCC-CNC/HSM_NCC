test_that("defaults are the full-run settings", {
  cfg <- sdm_config(character(0))
  expect_false(cfg$test_mode)
  expect_equal(cfg$data_dir, "C:/HSM_NCC")
  expect_equal(cfg$output_dir, "C:/HSM_dev_outputs")
  expect_identical(cfg$seed, 2026L)
  expect_equal(cfg$bg_count, 25000)
  expect_equal(cfg$java_heap, "64g")
})

test_that("test mode needs an output folder and uses small defaults", {
  expect_error(sdm_config(c(SDM_TEST_MODE = "true")), "SDM_OUTPUT_DIR")
  cfg <- sdm_config(c(SDM_TEST_MODE = "TRUE", SDM_OUTPUT_DIR = "out"))
  expect_true(cfg$test_mode)
  expect_equal(cfg$bg_count, 500)
  expect_equal(cfg$java_heap, "4g")
})

test_that("explicit settings win over defaults, also in test mode", {
  cfg <- sdm_config(c(SDM_TEST_MODE = "true", SDM_OUTPUT_DIR = "out", SDM_BG_COUNT = "800",
                      SDM_JAVA_HEAP = "8g", SDM_SEED = "3026", SDM_DATA_DIR = "fixtures/data"))
  expect_equal(cfg$bg_count, 800)
  expect_equal(cfg$java_heap, "8g")
  expect_identical(cfg$seed, 3026L)
  expect_equal(cfg$data_dir, "fixtures/data")
})

test_that("empty variables count as unset", {
  expect_equal(sdm_config(c(SDM_BG_COUNT = "", SDM_SEED = ""))$bg_count, 25000)
})

test_that("invalid values stop with a clear message", {
  expect_error(sdm_config(c(SDM_TEST_MODE = "yes")), "SDM_TEST_MODE")
  for (bad in c("abc", "-1", "1.5")) expect_error(sdm_config(c(SDM_SEED = bad)), "SDM_SEED")
  for (bad in c("0", "1e3", "-5", "2.5")) expect_error(sdm_config(c(SDM_BG_COUNT = bad)), "SDM_BG_COUNT")
  expect_error(sdm_config(c(SDM_JAVA_HEAP = "64")), "SDM_JAVA_HEAP")
})

test_that("the 2024 results folder is refused", {
  expect_error(sdm_config(c(SDM_OUTPUT_DIR = "C:/HSM_NCC/Results_2024")), "Results_2024")
  expect_error(sdm_config(c(SDM_OUTPUT_DIR = "C:\\HSM_NCC\\results_2024\\x")), "Results_2024")
})

test_that("species selection settings default to unset", {
  cfg <- sdm_config(character(0))
  expect_true(is.na(cfg$species_list))
  expect_true(is.na(cfg$task_index))
  expect_false(cfg$overwrite)
  expect_identical(sdm_config(c(BATCH_TASK_INDEX = "12"))$task_index, 12L)
})
