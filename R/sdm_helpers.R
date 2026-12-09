# Helper functions for the SDM pipeline (moved from the 2024 pipeline script, except that the seed
# is now an argument instead of the global run_seed).

# Random seed for one pipeline step: set.seed(seed + step). The pipeline re-seeds right before each
# random step because raster names its temp files with sample(), so whenever it writes to disk (which
# depends on free RAM) it uses up random numbers and would shift every later draw.
seed_step <- function(seed, step) set.seed(seed + step)

# Cells where every predictor layer has a value
valid_predictor_cells <- function(predictors) {
  ok <- !is.na(raster::values(predictors[[1]]))
  for (k in seq_len(raster::nlayers(predictors))[-1]) ok <- ok & !is.na(raster::values(predictors[[k]]))
  which(ok)
}

# Returns a matrix of background coordinates (x, y): n cells drawn without replacement from
# valid_cells (all of them if there are fewer). Seeded right before the draw (seed + step).
sample_background <- function(n, predictors, valid_cells, seed, step) {
  seed_step(seed, step)
  cells <- valid_cells[sample.int(length(valid_cells), min(n, length(valid_cells)))]
  raster::xyFromCell(predictors, cells)
}

# Keeps one variable per group of correlated predictors. Groups are formed as in
# virtualspecies::removeCollinearity(sample.points = FALSE): Pearson r over all cells with every
# layer non-NA, complete-linkage clustering on 1 - |r|, cut at 1 - cutoff, so every pair within a
# group has |r| >= cutoff. From each group it keeps the variable with the lowest mean |r| with the
# variables outside the group (the one adding the most independent information); ties go to the
# first layer in stack order. Replaces the random pick of removeCollinearity(select.variables = TRUE),
# so the predictor set no longer depends on the seed. Returns layer names in stack order.
select_noncollinear <- function(predictors, cutoff = 0.70) {
  env <- raster::values(predictors)
  env <- env[stats::complete.cases(env), , drop = FALSE]
  abs_r <- abs(stats::cor(env, method = "pearson"))
  groups <- stats::cutree(stats::hclust(stats::as.dist(1 - abs_r), method = "complete"), h = 1 - cutoff)
  keep <- vapply(split(names(groups), groups), function(members) {
    if (length(members) == 1) return(members)
    others <- setdiff(colnames(abs_r), members)
    if (length(others) == 0) others <- colnames(abs_r)  # every layer in one group: compare within it
    members[which.min(rowMeans(abs_r[members, others, drop = FALSE]))]  # which.min: first minimum
  }, character(1))
  names(predictors)[names(predictors) %in% keep]
}

# Git commit of the code being run: SDM_GIT_COMMIT if set (e.g. in a container without .git),
# otherwise asked from git; NA if neither works.
git_commit <- function(repo_dir) {
  commit <- Sys.getenv("SDM_GIT_COMMIT", "")
  if (commit != "") return(commit)
  commit <- tryCatch(suppressWarnings(system2("git", c("-C", shQuote(repo_dir), "rev-parse", "HEAD"),
                                              stdout = TRUE, stderr = FALSE)),
                     error = function(e) character(0))
  if (length(commit) == 1 && grepl("^[0-9a-f]{40}$", commit)) commit else NA_character_
}

# Container image the run used: SDM_IMAGE, set in the Docker image at build time; NA outside a container
container_image <- function() {
  image <- Sys.getenv("SDM_IMAGE", "")
  if (image %in% c("", "unknown")) NA_character_ else image
}

# Named list of installed package versions (NA if a package is not installed)
package_versions <- function(packages) {
  stats::setNames(lapply(packages, function(p) {
    tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  }), packages)
}
