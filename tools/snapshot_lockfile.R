# Writes renv.lock: the exact versions of the pipeline, test and lint packages (and all their dependencies)
# installed in the current R library. The Docker image installs from it (renv::restore). renv is not
# activated in this repo: local R sessions keep using the normal library.
#
# Run deliberately from the repo root, only when package versions are meant to change, then run the unit
# and smoke tests and log the new versions in docs/CHANGELOG.md:
#   Rscript tools/snapshot_lockfile.R
source(file.path("R", "setup.R"))
packages <- c(pipeline_packages, dev_packages)
renv::snapshot(project = getwd(), lockfile = "renv.lock", packages = packages, library = .libPaths(),
               prompt = FALSE, force = TRUE)
lock <- jsonlite::read_json("renv.lock")
cat("renv.lock:", length(lock$Packages), "packages, R", lock$R$Version, "\n")
