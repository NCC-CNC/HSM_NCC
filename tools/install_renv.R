# Installs the renv version recorded in renv.lock, from CRAN source (renv is pure R; base R only, so it
# works before any other package is installed). Used by the Dockerfile before renv::restore().
#   Rscript tools/install_renv.R
lock <- jsonlite::read_json("renv.lock")
v <- lock$Packages$renv$Version
urls <- c(sprintf("https://cloud.r-project.org/src/contrib/renv_%s.tar.gz", v),
          sprintf("https://cloud.r-project.org/src/contrib/Archive/renv/renv_%s.tar.gz", v))
file <- file.path(tempdir(), sprintf("renv_%s.tar.gz", v))
ok <- FALSE
for (u in urls) {
  ok <- tryCatch(utils::download.file(u, file, quiet = TRUE, mode = "wb") == 0, error = function(e) FALSE,
                 warning = function(w) FALSE)
  if (ok) break
}
if (!ok) stop("Could not download renv ", v, " from CRAN")
utils::install.packages(file, repos = NULL, type = "source", lib = .libPaths()[1])
if (as.character(utils::packageVersion("renv")) != v) stop("renv ", v, " was not installed")
cat("renv", v, "installed\n")
