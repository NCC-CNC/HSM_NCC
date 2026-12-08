# Section 3: study area. The ECCC range map when the species table says Range == "Yes", otherwise a
# 100% minimum convex polygon of the thinned points buffered by settings$mcp_buffer_m (100 km).
# Returns an sf polygon in lon-lat (settings$crs_wgs84).
build_study_area <- function(species, species_info, points_sp, data_dir, settings) {
  if (species_info$Range == "Yes") {
    range_map <- sf::st_read(file.path(data_dir, "Data", "ECCC_Polygons", paste0(species, ".shp")))
    return(sf::st_transform(sf::st_as_sf(range_map), crs = settings$crs_wgs84))
  }
  # Buffer in Albers (metres), then back to lon-lat
  mcp_aeac <- sf::st_transform(sf::st_as_sf(adehabitatHR::mcp(points_sp, percent = 100)), crs = settings$crs_aeac)
  sf::st_transform(sf::st_buffer(mcp_aeac, dist = settings$mcp_buffer_m), crs = settings$crs_wgs84)
}
