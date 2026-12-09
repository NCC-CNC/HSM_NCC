# Timing and memory per pipeline section (roadmap step 3). Base R; uses the ps package on Windows if
# it is installed. Profiling only reads counters, so it does not change any output or random draw.
#
# In the pipeline, section_profiler(file) starts timing at the start of a species. Each call of
# prof$mark("<section>") then closes the running section under that name and starts the next.
# Each mark appends one row to the CSV, so a run that crashes still shows the sections it finished.
#
# Columns:
#   section             name given to mark()
#   seconds             wall-clock time of the section
#   r_peak_mb           peak memory used by R objects during the section (gc "max used")
#   r_end_mb            memory used by R objects at the end of the section
#   java_used_mb        Java heap in use at the end of the section (NA before MaxEnt starts Java)
#   java_committed_mb   Java heap reserved from the OS at the end of the section
#   process_mb          memory of the whole R process (R + Java + raster/GDAL) at the end of the section
#   process_peak_mb     highest process memory so far in this R process (not per section)
#   temp_dir_mb         size of raster's temp folder at the end of the section (disk, not RAM)

# Memory of the whole process in MB: current and peak (resident set). NA where not available.
process_memory_mb <- function() {
  if (file.exists("/proc/self/status")) {
    # Linux: VmRSS = current, VmHWM = peak ("high water mark"), in kB
    status <- readLines("/proc/self/status", warn = FALSE)
    get_kb <- function(key) {
      line <- grep(paste0("^", key, ":"), status, value = TRUE)
      if (length(line) == 0) NA_real_ else as.numeric(gsub("[^0-9]", "", line)) / 1024
    }
    return(c(current = get_kb("VmRSS"), peak = get_kb("VmHWM")))
  }
  if (requireNamespace("ps", quietly = TRUE)) {
    info <- ps::ps_memory_info()
    peak <- if ("peak_wset" %in% names(info)) info[["peak_wset"]] else NA_real_  # Windows only
    return(c(current = info[["rss"]] / 1024^2, peak = peak / 1024^2))
  }
  c(current = NA_real_, peak = NA_real_)
}

# Java heap in MB, only once Java has been started (by MaxEnt): this never starts the JVM itself,
# so the heap size set at the top of the pipeline still applies.
java_memory_mb <- function() {
  none <- c(used = NA_real_, committed = NA_real_)
  # Never loads rJava either: only asks if the pipeline already loaded it
  if (!isNamespaceLoaded("rJava") || !isTRUE(rJava::.jniInitialized)) return(none)
  tryCatch({
    rt <- rJava::.jcall("java/lang/Runtime", "Ljava/lang/Runtime;", "getRuntime")
    total <- rJava::.jcall(rt, "J", "totalMemory")
    free <- rJava::.jcall(rt, "J", "freeMemory")
    c(used = (total - free) / 1024^2, committed = total / 1024^2)
  }, error = function(e) none)
}

dir_size_mb <- function(path) {
  if (is.null(path) || !dir.exists(path)) return(NA_real_)
  files <- list.files(path, recursive = TRUE, full.names = TRUE, all.files = TRUE)
  sum(file.size(files), na.rm = TRUE) / 1024^2
}

# gc() matrix: column 2 is MB in use, column 6 the max MB used since the last gc(reset = TRUE)
r_memory_mb <- function(reset = FALSE) {
  g <- gc(reset = reset)
  c(used = sum(g[, 2]), peak = sum(g[, 6]))
}

# file: the species' profile CSV (an existing file is replaced). temp_dir: raster's temp folder.
# setup_seconds: time of sections 0-1 (packages, settings), which run once per R process; give it
# for the first species only, and it is written as the first row.
# Returns an object with mark(section), which logs the finished section and starts the next one.
section_profiler <- function(file, temp_dir = NULL, setup_seconds = NULL) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(file)) file.remove(file)
  state <- new.env()

  mark <- function(section, seconds = NULL) {
    if (is.null(seconds)) seconds <- as.numeric(difftime(Sys.time(), state$start, units = "secs"))
    r_mem <- r_memory_mb()
    java <- java_memory_mb()
    proc <- process_memory_mb()
    row <- data.frame(section = section, seconds = round(seconds, 2),
                      r_peak_mb = round(r_mem[["peak"]]), r_end_mb = round(r_mem[["used"]]),
                      java_used_mb = round(java[["used"]]), java_committed_mb = round(java[["committed"]]),
                      process_mb = round(proc[["current"]]), process_peak_mb = round(proc[["peak"]]),
                      temp_dir_mb = round(dir_size_mb(temp_dir), 1))
    write.table(row, file, sep = ",", row.names = FALSE, col.names = !file.exists(file), append = file.exists(file))
    message(sprintf("[profile] %-34s %8.1f s | R peak %6.0f MB | Java %6s MB | process %6s MB",
                    section, seconds, r_mem[["peak"]], format(round(java[["used"]])), format(round(proc[["current"]]))))
    # Next section: restart the clock after the bookkeeping above, and reset R's peak counter
    r_memory_mb(reset = TRUE)
    state$start <- Sys.time()
    invisible(row)
  }
  if (!is.null(setup_seconds)) mark("0-1 Packages and settings", seconds = setup_seconds)
  r_memory_mb(reset = TRUE)
  state$start <- Sys.time()
  list(mark = mark, file = file)
}

# Reads every Profiling/*_profile.csv under output_dir into one data frame with a species column
read_profiles <- function(output_dir) {
  files <- list.files(file.path(output_dir, "Profiling"), pattern = "_profile\\.csv$", full.names = TRUE)
  if (length(files) == 0) stop("No profile files in ", file.path(output_dir, "Profiling"), call. = FALSE)
  do.call(rbind, lapply(files, function(f) {
    d <- read.csv(f, check.names = FALSE)
    cbind(species = sub("_profile\\.csv$", "", basename(f)), d)
  }))
}

# One table per species: seconds, minutes and share of the species' total time per section, with
# the memory columns. Sections are kept in run order.
summarize_profile <- function(profile) {
  total <- sum(profile$seconds)
  out <- data.frame(section = profile$section,
                    minutes = round(profile$seconds / 60, 2),
                    pct_time = round(100 * profile$seconds / total, 1),
                    r_peak_mb = profile$r_peak_mb,
                    java_used_mb = profile$java_used_mb,
                    process_peak_mb = profile$process_peak_mb,
                    temp_dir_mb = profile$temp_dir_mb)
  attr(out, "total_minutes") <- round(total / 60, 1)
  out
}
