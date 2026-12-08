# Per-species outcome files. Each species writes one: a results row when it was modelled, or an
# issues row when it was skipped for too little data. Parallel Batch tasks never share a file;
# combine_species_files() builds the combined CSVs afterwards (combine_outputs.R).
# The results file is written after every other output, so its existence means the species is done.

species_outcome_files <- function(output_dir, species) {
  c(results = file.path(output_dir, "Model_stats", "species", paste0(species, ".csv")),
    issues = file.path(output_dir, "Model_issues", "species", paste0(species, ".csv")))
}

# TRUE if the species already has a results or an issues file. Issues count as done: with the same
# data and seed, a rerun gives the same outcome.
species_completed <- function(output_dir, species) {
  any(file.exists(species_outcome_files(output_dir, species)))
}

# Removes the species' outcome files before a rerun (--overwrite), so a crash mid-rerun doesn't
# leave the species looking complete
clear_species_outcome <- function(output_dir, species) {
  unlink(species_outcome_files(output_dir, species))
}

# Writes a one-row CSV with a header (same format as the 2024 combined files: comma-separated,
# quoted text, no row names). Written to a .tmp file and renamed, so an interrupted task never
# leaves a half-written file.
write_row_file <- function(row, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp")
  utils::write.table(row, file = tmp, sep = ",", row.names = FALSE, col.names = TRUE)
  if (!file.rename(tmp, path)) stop("Could not write ", path, call. = FALSE)
  invisible(path)
}

# Columns as in Results_2024/Model_issues/Reported_model_issues.csv
write_issue <- function(output_dir, species, count, issue, stage) {
  row <- data.frame(species_name = species, date_run = as.character(Sys.Date()),
                    data_point_count = as.character(count), issue = issue, stage = stage)
  write_row_file(row, species_outcome_files(output_dir, species)[["issues"]])
}

write_species_results <- function(output_dir, species, row) {
  write_row_file(row, species_outcome_files(output_dir, species)[["results"]])
}

# Combines the per-species files into Model_stats/Reported_model_results.csv and
# Model_issues/Reported_model_issues.csv, sorted by species (file name). Lines are copied as text,
# so values are exactly as each species wrote them. Returns the number of species in each.
combine_species_files <- function(output_dir) {
  targets <- c(results = file.path(output_dir, "Model_stats", "Reported_model_results.csv"),
               issues = file.path(output_dir, "Model_issues", "Reported_model_issues.csv"))
  counts <- c(results = 0L, issues = 0L)
  for (kind in names(targets)) {
    files <- sort(list.files(file.path(dirname(targets[[kind]]), "species"), pattern = "\\.csv$",
                             full.names = TRUE))
    if (length(files) == 0) {
      unlink(targets[[kind]])  # no species of this kind: no stale combined file either
      next
    }
    contents <- lapply(files, readLines, encoding = "UTF-8", warn = FALSE)
    header <- contents[[1]][1]
    bad <- files[vapply(contents, function(x) !identical(x[1], header), logical(1))]
    if (length(bad) > 0) {
      stop("Different columns in: ", paste(basename(bad), collapse = ", "), call. = FALSE)
    }
    rows <- unlist(lapply(contents, `[`, -1))
    tmp <- paste0(targets[[kind]], ".tmp")
    writeLines(c(header, rows), tmp, useBytes = TRUE)
    if (!file.rename(tmp, targets[[kind]])) stop("Could not write ", targets[[kind]], call. = FALSE)
    counts[[kind]] <- length(files)
  }
  counts
}

# Signals that a species can't be modelled (too few points at some stage). run_species() catches this
# condition class and writes the issues file; any other error is a real failure.
species_issue <- function(count, issue, stage) {
  stop(structure(class = c("species_issue", "error", "condition"),
                 list(message = paste0(stage, ": ", issue, " (", count, ")"), call = NULL,
                      count = count, issue = issue, stage = stage)))
}

# Unexpected errors: Model_errors/<species>.txt with the time, the last finished section, the commit and
# the error message (no coordinates). Not an outcome file: the species is not complete, so a rerun or
# Batch retry tries it again. Removed when the species later completes or writes an issue.
species_error_file <- function(output_dir, species) {
  file.path(output_dir, "Model_errors", paste0(species, ".txt"))
}

write_species_error <- function(output_dir, species, message, section, commit = NA_character_) {
  path <- species_error_file(output_dir, species)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(c(paste("species:", species),
               paste("time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
               paste("last finished section:", section),
               paste("commit:", commit),
               paste("error:", substr(message, 1, 2000))), path)
}

clear_species_error <- function(output_dir, species) {
  path <- species_error_file(output_dir, species)
  if (file.exists(path)) file.remove(path)
  invisible(NULL)
}
