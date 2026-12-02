# Run configuration from environment variables. Base R only: it is sourced before any package
# loads, because the Java heap (SDM_JAVA_HEAP) must be set before rJava starts.
#
#   SDM_TEST_MODE  "true" for a small, fast run on test fixtures (default "false")
#   SDM_DATA_DIR   folder holding Data/ and bioclim_t/ (default C:/HSM_NCC)
#   SDM_OUTPUT_DIR folder for all outputs (default C:/HSM_dev_outputs; required in test mode)
#   SDM_SEED       base random seed, whole number (default 2026)
#   SDM_BG_COUNT   background points, positive whole number (default 25000; 500 in test mode)
#   SDM_JAVA_HEAP  maxent.jar heap, e.g. "64g" (default 64g; 4g in test mode)
#
# Test mode reduces data size and repetitions only; it never changes cleaning rules, selection
# criteria or thresholds.

sdm_config <- function(env = Sys.getenv()) {
  get <- function(name, default) {
    value <- if (name %in% names(env)) env[[name]] else ""
    if (identical(value, "")) default else value
  }

  test_mode <- tolower(get("SDM_TEST_MODE", "false"))
  if (!test_mode %in% c("true", "false")) {
    stop("SDM_TEST_MODE must be 'true' or 'false', not '", test_mode, "'")
  }
  test_mode <- test_mode == "true"

  data_dir <- get("SDM_DATA_DIR", "C:/HSM_NCC")

  output_dir <- get("SDM_OUTPUT_DIR", if (test_mode) "" else "C:/HSM_dev_outputs")
  if (output_dir == "") stop("SDM_OUTPUT_DIR must be set in test mode (use a temporary folder)")
  # The 2024 outputs are read-only
  if (grepl("results_2024", tolower(gsub("\\\\", "/", output_dir)), fixed = TRUE)) {
    stop("SDM_OUTPUT_DIR must not point at Results_2024: '", output_dir, "'")
  }

  seed <- get("SDM_SEED", "2026")
  if (!grepl("^[0-9]+$", seed)) stop("SDM_SEED must be a whole number, not '", seed, "'")

  bg_count <- get("SDM_BG_COUNT", if (test_mode) "500" else "25000")
  if (!grepl("^[1-9][0-9]*$", bg_count)) {
    stop("SDM_BG_COUNT must be a positive whole number, not '", bg_count, "'")
  }

  java_heap <- get("SDM_JAVA_HEAP", if (test_mode) "4g" else "64g")
  if (!grepl("^[1-9][0-9]*[mMgG]$", java_heap)) {
    stop("SDM_JAVA_HEAP must look like '64g' or '4096m', not '", java_heap, "'")
  }

  list(
    test_mode = test_mode,
    data_dir = data_dir,
    output_dir = output_dir,
    seed = as.integer(seed),
    bg_count = as.numeric(bg_count),
    java_heap = java_heap
  )
}
