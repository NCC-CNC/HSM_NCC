# Combines the per-species results and issues files into the two summary CSVs (2024 format):
#   <output_dir>/Model_stats/Reported_model_results.csv
#   <output_dir>/Model_issues/Reported_model_issues.csv
# Run after the species runs, from the repo root, with the same SDM_OUTPUT_DIR (PowerShell):
#   & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" combine_outputs.R
# Safe to rerun: it rebuilds both files from the per-species files each time.
repo_dir <- getwd()
source(file.path(repo_dir, "R", "config.R"))
source(file.path(repo_dir, "R", "species_outputs.R"))

cfg <- sdm_config()
counts <- combine_species_files(cfg$output_dir)
message("Combined in ", cfg$output_dir, ": ", counts[["results"]], " species with results, ",
        counts[["issues"]], " with issues")
