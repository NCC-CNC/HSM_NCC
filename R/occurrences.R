# Section 2: occurrences. Reading, cleaning, the birds filter, landcover year and spatial thinning.
# clean_gbif_data(), thin_data() and convert_spatial_points() moved here unchanged (apart from explicit
# package:: calls) from HSM_species_cleanup_functions.R (Nikol Dimitrov & Juan Zuloaga).

# The species' row in the species table (columns used: Sci_Name, TAX_GROUP, Range)
read_species_info <- function(data_dir, species) {
  table <- utils::read.csv(file.path(data_dir, "Data", "species_list", "updated_species_list_taxonomy.csv"))
  table[table$Sci_Name == species, ]
}

# The species' GBIF occurrence file (one CSV per species, from gbif_backbone_species_pull.R)
read_occurrences <- function(data_dir, species) {
  readr::read_csv(file.path(data_dir, "Data", "2026_01_21_CA_GBIF_List", paste0(species, ".csv")))
}

# Removes records with incomplete coordinates, records flagged by CoordinateCleaner, coordinate
# uncertainty > 1 km, basis of record other than human observation / occurrence, and individual counts of
# 0 or >= 99. flagged.data = TRUE returns the flagged records instead.
clean_gbif_data <- function(data, flagged.data = FALSE) { # nolint: object_name_linter. 2024 argument name.
  dat <- dplyr::filter(data, !is.na(.data$decimalLatitude), !is.na(.data$decimalLongitude))

  dat$countryCode <- countrycode::countrycode(dat$countryCode, origin = "iso2c", destination = "iso3c")

  flag_data <- CoordinateCleaner::clean_coordinates(
    x = dat, lon = "decimalLongitude", lat = "decimalLatitude", countries = "countryCode",
    species = "scientificName",
    tests = c("capitals", "centroids", "equal", "gbif", "institutions", "zeros", "countries", "outliers"),
    verbose = TRUE
  )
  if (flagged.data) return(dat[!flag_data$.summary, ])

  data_cl <- dat[flag_data$.summary, ]
  if ("coordinateUncertaintyInMeters" %in% colnames(data_cl)) {
    data_cl <- dplyr::filter(data_cl, .data$coordinateUncertaintyInMeters / 1000 <= 1 |
                               is.na(.data$coordinateUncertaintyInMeters))
  }
  if ("basisOfRecord" %in% colnames(data_cl)) {
    data_cl <- dplyr::filter(data_cl, .data$basisOfRecord %in% c("HUMAN_OBSERVATION", "OCCURRENCE"))
  }
  if ("individualCount" %in% colnames(data_cl)) {
    data_cl <- dplyr::filter(data_cl, .data$individualCount > 0 | is.na(.data$individualCount))
    data_cl <- dplyr::filter(data_cl, .data$individualCount < 99 | is.na(.data$individualCount))
  }
  data_cl
}

# Birds: keep breeding-season records only. TAX_GROUP NA still stops with an error, as in 2024 (known
# issue in CLAUDE.md; not changed silently).
filter_birds <- function(data, tax_group, months = 4:8) {
  if (tax_group == "Birds") data <- dplyr::filter(data, .data$month %in% months)
  data
}

# Most frequent value; ties go to the value seen first
mode_year <- function(years) {
  uniq <- unique(years)
  uniq[which.max(tabulate(match(years, uniq)))]
}

# Landcover year used: the mode of observation years, clamped to the years with landcover layers
landcover_year <- function(mode, range = c(1992, 2022)) {
  if (mode < range[1]) return(range[1])
  if (mode > range[2]) return(range[2])
  mode
}

# Spatial thinning to thinning_par km (one replicate). spThin:: because terra also exports thin().
thin_data <- function(data, thinning_par = 1) {
  data.frame(spThin::thin(data, lat.col = "decimalLatitude", long.col = "decimalLongitude",
                          spec.col = "scientificName", thin.par = thinning_par, reps = 1,
                          locs.thinned.list.return = TRUE, write.files = FALSE, write.log.file = FALSE))
}

# Thinned points (Longitude, Latitude) as SpatialPoints, for the MCP
convert_spatial_points <- function(data, crs = crs_wgs84) {
  sp::SpatialPoints(data.frame(cbind(data$Longitude, data$Latitude)), proj4string = sp::CRS(crs))
}

# Section 2 for one species. Signals species_issue() when fewer than settings$min_points remain after
# reading, cleaning or thinning. Returns the thinned points (data frame and SpatialPoints) and the
# landcover years.
prepare_occurrences <- function(species, species_info, data_dir, settings, seed) {
  raw <- read_occurrences(data_dir, species)
  if (nrow(raw) < settings$min_points) {
    species_issue(nrow(raw), "Less than 5 observations - unable to run", "GBIF export")
  }

  cleaned <- clean_gbif_data(raw)
  cleaned <- filter_birds(cleaned, species_info$TAX_GROUP, settings$bird_months)
  if (nrow(cleaned) < settings$min_points) {
    species_issue(nrow(cleaned), "Less than 5 observations - unable to run", "Cleanup of species data")
  }
  year_mode <- mode_year(cleaned$year)

  seed_step(seed, 1)
  thinned <- thin_data(cleaned, settings$thin_km)
  if (nrow(thinned) < settings$min_points) {
    species_issue(nrow(thinned), "Less than 5 observations - unable to run", "Thinning of species data")
  }

  list(thinned = thinned,
       points_sp = convert_spatial_points(thinned, settings$crs_wgs84),
       mode_year = year_mode,
       land_year = landcover_year(year_mode, settings$landcover_years))
}
