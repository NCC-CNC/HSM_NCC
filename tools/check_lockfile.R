# Compares the installed package versions with renv.lock (read-only). Lists packages that are missing or
# at a different version; exits non-zero if any differ, so it can also be used as a check in the image.
#   Rscript tools/check_lockfile.R
lock <- jsonlite::read_json("renv.lock")
locked <- vapply(lock$Packages, function(p) p$Version, character(1))
installed <- vapply(names(locked), function(p) {
  v <- tryCatch(utils::packageDescription(p, fields = "Version"), warning = function(w) NA_character_)
  if (is.na(v)) "missing" else v
}, character(1))
diff <- names(locked)[installed != locked]
cat("R ", R.version$major, ".", R.version$minor, " (lockfile: R ", lock$R$Version, ")\n", sep = "")
if (length(diff) == 0) {
  cat("All", length(locked), "packages match renv.lock\n")
} else {
  cat(length(diff), "of", length(locked), "packages differ from renv.lock:\n")
  print(data.frame(package = diff, installed = installed[diff], renv.lock = locked[diff]), row.names = FALSE)
  quit(status = 1)
}
