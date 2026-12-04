# Prints where time and memory went, per species, from the Profiling/<species>_profile.csv files that
# the pipeline writes (roadmap step 3). Reads SDM_OUTPUT_DIR like the pipeline; run from the repo root:
#   Rscript profile_summary.R
# Also writes Profiling/profile_summary.csv (all species, one row per section).
repo_dir <- getwd()
source(file.path(repo_dir, "R", "config.R"))
source(file.path(repo_dir, "R", "profiling.R"))
cfg <- sdm_config()

profiles <- read_profiles(cfg$output_dir)
old <- options(width = 200)
for (sp in unique(profiles$species)) {
  s <- summarize_profile(profiles[profiles$species == sp, ])
  cat("\n", sp, ": ", attr(s, "total_minutes"), " min in total\n", sep = "")
  print(s, row.names = FALSE)
  top <- head(s[order(-s$pct_time), c("section", "minutes", "pct_time")], 3)
  cat("Slowest: ", paste0(top$section, " (", top$pct_time, "%)", collapse = ", "), "\n", sep = "")
  cat("Highest process memory: ", max(s$process_peak_mb, na.rm = TRUE), " MB\n", sep = "")
}
options(old)

out <- file.path(cfg$output_dir, "Profiling", "profile_summary.csv")
write.csv(profiles, out, row.names = FALSE)
cat("\nAll sections for all species:", out, "\n")
