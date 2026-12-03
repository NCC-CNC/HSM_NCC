# Which species this run models. Base R only.
#
# Order of precedence (command-line arguments override the env vars read by sdm_config()):
#   1. --species=NAME (repeatable): exactly those species. Not combined with a list or index.
#   2. a species list (--species-list=PATH or SDM_SPECIES_LIST) and an index (--index=N or
#      BATCH_TASK_INDEX): the one species on line N of the list, counting from 0 as Cloud Batch does.
#   3. a species list without an index: every species in the list, in order.
#   4. nothing: in test mode, every species in the data folder's species table; otherwise an error.

usage_text <- paste(
  "Choose species with one of:",
  "  --species-list=PATH --index=N   one species (line N of the list, counting from 0)",
  "  --species-list=PATH             every species in the list",
  "  --species=\"Genus species\"       one species (repeat for more)",
  "or set SDM_SPECIES_LIST and BATCH_TASK_INDEX. Add --overwrite to rerun completed species.",
  sep = "\n"
)

# Reads --name=value arguments. Unknown arguments stop with the usage text, so a typo can't
# silently run the wrong species.
parse_cli_args <- function(args) {
  out <- list(species_list = NA_character_, index = NA_integer_, species = character(0),
              overwrite = FALSE)
  for (a in args) {
    if (a == "--overwrite") {
      out$overwrite <- TRUE
      next
    }
    m <- regmatches(a, regexec("^--([a-z-]+)=(.*)$", a))[[1]]
    if (length(m) == 0) stop("Unknown argument '", a, "'.\n", usage_text, call. = FALSE)
    key <- m[2]
    value <- trimws(m[3])
    if (value == "") stop("Argument --", key, " has no value.\n", usage_text, call. = FALSE)
    if (key == "species-list") {
      out$species_list <- value
    } else if (key == "index") {
      if (!grepl("^[0-9]+$", value)) stop("--index must be a whole number >= 0, not '", value, "'", call. = FALSE)
      out$index <- as.integer(value)
    } else if (key == "species") {
      out$species <- c(out$species, value)
    } else {
      stop("Unknown argument '--", key, "'.\n", usage_text, call. = FALSE)
    }
  }
  out
}

# One species name per line (UTF-8). Blank lines and lines starting with # are skipped.
# Duplicates stop the run: two tasks would write the same outputs.
read_species_list <- function(path) {
  if (!file.exists(path)) stop("Species list not found: ", path, call. = FALSE)
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  if (length(lines) > 0) lines[1] <- sub("^\ufeff", "", lines[1])  # byte-order mark (Excel, Notepad)
  lines <- trimws(lines)
  species <- lines[lines != "" & !startsWith(lines, "#")]
  if (length(species) == 0) stop("Species list is empty: ", path, call. = FALSE)
  dup <- unique(species[duplicated(species)])
  if (length(dup) > 0) {
    stop("Species list has duplicate names: ", paste(dup, collapse = ", "), call. = FALSE)
  }
  species
}

# A relative list path is read from base_dir (the folder Rscript was started in, i.e. the repo root)
resolve_path <- function(path, base_dir) {
  if (grepl("^(/|[A-Za-z]:)", path)) path else file.path(base_dir, path)
}

# cli: from parse_cli_args(); cfg: from sdm_config(); base_dir: for relative list paths;
# table_species: Sci_Name column of the species table, used only in test mode with no selection.
select_species <- function(cli, cfg, base_dir, table_species = NULL) {
  list_path <- if (!is.na(cli$species_list)) cli$species_list else cfg$species_list
  index <- if (!is.na(cli$index)) cli$index else cfg$task_index

  if (length(cli$species) > 0) {
    if (!is.na(list_path) || !is.na(index)) {
      stop("--species can't be combined with a species list or index (check SDM_SPECIES_LIST and ",
           "BATCH_TASK_INDEX).", call. = FALSE)
    }
    return(cli$species)
  }

  if (!is.na(list_path)) {
    species <- read_species_list(resolve_path(list_path, base_dir))
    if (is.na(index)) return(species)
    if (index >= length(species)) {
      stop("Index ", index, " is out of range: the species list has ", length(species),
           " species (indexes 0 to ", length(species) - 1, ").", call. = FALSE)
    }
    return(species[index + 1])
  }

  if (!is.na(index)) stop("An index was given without a species list.\n", usage_text, call. = FALSE)
  if (cfg$test_mode) return(table_species)
  stop("No species chosen.\n", usage_text, call. = FALSE)
}
