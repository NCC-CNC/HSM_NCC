# Installs the renv version recorded in renv.lock, from CRAN source (renv is pure R; base R only, so it
# works before any other package is installed, jsonlite included). Used by the Dockerfile before
# renv::restore().
#   Rscript tools/install_renv.R
lock <- paste(readLines("renv.lock", warn = FALSE), collapse = "\n")
# The "renv" entry of "Packages": "renv": { "Package": "renv", "Version": "x.y.z", ... }
v <- regmatches(lock, regexec('"renv":\\s*\\{[^}]*?"Version":\\s*"([^"]+)"', lock, perl = TRUE))[[1]][2]
if (is.na(v)) stop("No renv version in renv.lock")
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
