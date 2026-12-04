test_that("section_profiler writes one row per section, with the setup row first", {
  dir <- withr::local_tempdir()
  file <- file.path(dir, "Profiling", "Genus species_profile.csv")
  temp <- file.path(dir, "temp")
  dir.create(temp)
  writeBin(raw(2 * 1024^2), file.path(temp, "a.grd"))

  prof <- suppressMessages(section_profiler(file, temp_dir = temp, setup_seconds = 12.5))
  x <- numeric(1e6)
  suppressMessages(prof$mark("2.1 Load"))
  suppressMessages(prof$mark("3 Study area"))
  rm(x)

  d <- read.csv(file)
  expect_equal(d$section, c("0-1 Packages and settings", "2.1 Load", "3 Study area"))
  expect_equal(d$seconds[1], 12.5)
  expect_true(all(d$seconds >= 0))
  expect_equal(names(d), c("section", "seconds", "r_peak_mb", "r_end_mb", "java_used_mb",
                           "java_committed_mb", "process_mb", "process_peak_mb", "temp_dir_mb"))
  expect_equal(d$temp_dir_mb[2], 2)
  expect_true(all(d$r_peak_mb >= d$r_end_mb - 1))
})

test_that("a new profiler replaces the species' old profile", {
  dir <- withr::local_tempdir()
  file <- file.path(dir, "p.csv")
  prof <- suppressMessages(section_profiler(file))
  suppressMessages(prof$mark("old"))
  prof <- suppressMessages(section_profiler(file))
  suppressMessages(prof$mark("new"))
  expect_equal(read.csv(file)$section, "new")
})

test_that("process and Java memory return named numbers (NA when unavailable)", {
  p <- process_memory_mb()
  expect_named(p, c("current", "peak"))
  if (!is.na(p[["current"]])) expect_gt(p[["current"]], 0)
  expect_named(java_memory_mb(), c("used", "committed"))
})

test_that("read_profiles and summarize_profile combine species and compute shares", {
  dir <- withr::local_tempdir()
  pdir <- file.path(dir, "Profiling")
  dir.create(pdir)
  row <- function(section, seconds) {
    data.frame(section = section, seconds = seconds, r_peak_mb = 1, r_end_mb = 1, java_used_mb = NA,
               java_committed_mb = NA, process_mb = 10, process_peak_mb = 20, temp_dir_mb = 0)
  }
  write.csv(rbind(row("a", 30), row("b", 90)), file.path(pdir, "Genus one_profile.csv"), row.names = FALSE)
  write.csv(row("a", 60), file.path(pdir, "Genus two_profile.csv"), row.names = FALSE)
  writeLines("x", file.path(pdir, "notes.txt"))

  p <- read_profiles(dir)
  expect_equal(sort(unique(p$species)), c("Genus one", "Genus two"))
  s <- summarize_profile(p[p$species == "Genus one", ])
  expect_equal(s$section, c("a", "b"))
  expect_equal(s$pct_time, c(25, 75))
  expect_equal(attr(s, "total_minutes"), 2)
  expect_error(read_profiles(withr::local_tempdir()), "No profile files")
})
