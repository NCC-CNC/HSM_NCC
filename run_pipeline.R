# Habitat Suitability Models (HSMs) for Canadian species: Nature Conservancy of Canada and McGill.
# Nikol Dimitrov, Richard Schuster and Juan Zuloaga (pipeline 2023-2024; restructured 2026).
#
# Run from the repo root, e.g.
#   Rscript run_pipeline.R --species-list=config/species_lists/dev.txt --index=0
# Settings come from environment variables (R/config.R); species from a list + index or --species
# (R/species_selection.R). Each species runs through run_species() (R/run_species.R), which calls one
# function per numbered section. Exits non-zero if any species failed with an error (see Model_errors/).
script_start <- Sys.time()  # for the profile's "0-1 Packages and settings" row
repo_dir <- getwd()
source(file.path(repo_dir, "R", "config.R"))
source(file.path(repo_dir, "R", "species_selection.R"))
cfg <- sdm_config()

# Species chosen before packages load, so a bad argument fails fast
cli <- parse_cli_args(commandArgs(trailingOnly = TRUE))
species_to_run <- select_species(
  cli, cfg, base_dir = repo_dir,
  table_species = if (cfg$test_mode) {
    # Test mode with no selection: every species in the fixture data folder's species table
    read.csv(file.path(cfg$data_dir, "Data", "species_list", "updated_species_list_taxonomy.csv"))$Sci_Name
  }
)
message("Species to run: ", length(species_to_run),
        if (length(species_to_run) <= 20) paste0(" (", paste(species_to_run, collapse = ", "), ")"))

# 0. Packages: the Java heap (SDM_JAVA_HEAP, default 64g) must be set before rJava/dismo load
options(java.parameters = paste0("-Xmx", cfg$java_heap))
for (f in c("setup.R", "sdm_helpers.R", "species_outputs.R", "profiling.R", "occurrences.R", "study_area.R",
            "predictors.R", "model.R", "uncertainty.R", "outputs.R", "run_species.R")) {
  source(file.path(repo_dir, "R", f))
}
load_pipeline_packages()

# 1. Settings: output folders under SDM_OUTPUT_DIR (never Results_2024), raster temp folder.
# Random seed SDM_SEED (default 2026), set again right before each random step: offsets 1 thinning,
# 3 background, 4 folds; 10k + 2 background and 10k + 3 folds for refit k. Retired, kept unused so the
# other draws don't change: 2 and 10k + 1 (2024 randomPoints call), 5 (random collinear pick). One
# set.seed() per species is not enough: raster names its temp files with sample(), so whenever it
# writes to disk (which depends on free RAM) it uses up random numbers.
run <- list(settings = pipeline_settings(cfg), temp_dir = setup_run(cfg), repo_dir = repo_dir,
            overwrite = cli$overwrite || cfg$overwrite)

# Sections 0-1 run once per process; their time goes in the first modelled species' profile
setup_seconds <- as.numeric(difftime(Sys.time(), script_start, units = "secs"))
failed <- character(0)
for (species in species_to_run) {
  status <- run_species(species, cfg, run, setup_seconds)
  if (status != "skipped") setup_seconds <- NULL
  if (status == "error") failed <- c(failed, species)
}

if (length(failed) > 0) {
  message(length(failed), " species failed (see Model_errors/): ", paste(failed, collapse = ", "))
  quit(save = "no", status = 1)
}
