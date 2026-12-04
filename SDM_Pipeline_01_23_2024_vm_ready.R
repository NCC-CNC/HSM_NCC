# Habitat Suitability Models (HSMs)
# Nikol Dimitrov, Richard Scuster and Juan Zuloaga
# Pipeline - May 2023 /
# Run from the repo root. Settings come from environment variables (see R/config.R).
script_start <- Sys.time()  # for the profile's "0-1 Packages and settings" row
repo_dir <- getwd()
source(file.path(repo_dir, "R", "config.R"))
cfg <- sdm_config()
# Species to run: from a species list file + index, or --species (see R/species_selection.R).
# Chosen before packages load so a bad argument fails fast.
source(file.path(repo_dir, "R", "species_selection.R"))
cli <- parse_cli_args(commandArgs(trailingOnly = TRUE))
species_to_run <- select_species(
  cli, cfg, base_dir = repo_dir,
  table_species = if (cfg$test_mode) {
    # Test mode with no selection: every species in the fixture data folder's species table
    read.csv(file.path(cfg$data_dir, "Data", "species_list", "updated_species_list_taxonomy.csv"))$Sci_Name
  })
overwrite <- cli$overwrite || cfg$overwrite
message("Species to run: ", length(species_to_run),
        if (length(species_to_run) <= 20) paste0(" (", paste(species_to_run, collapse = ", "), ")"))
# Java heap must be set before rJava/dismo load (SDM_JAVA_HEAP, default 64g)
options(java.parameters = paste0("-Xmx", cfg$java_heap))
gc()
######### START PIPELINE ######################

# 0. Packages required -----------

# rnaturalearthdata is not called directly; CoordinateCleaner's "countries" test needs it installed
list.of.packages <- c("rJava", "raster", "ggplot2", "countrycode", "CoordinateCleaner", 'dismo', 'ENMeval', 'dplyr',
                      'adehabitatHR', "sf", "spThin", "virtualspecies", "rnaturalearthdata")
new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])]

if(length(new.packages)) install.packages(new.packages)

lapply(list.of.packages, library, character.only =TRUE) 

system.file("java", package="dismo")

# 1. Settings ----------

# 1.1. Folders

# repo_dir (set above) is captured before setwd() so the cleanup functions are sourced from the repo.

# Inputs are read relative to the data folder (SDM_DATA_DIR)
setwd(cfg$data_dir)

# All outputs go under one folder (SDM_OUTPUT_DIR). Never Results_2024 (sdm_config() refuses it).
output_dir <- cfg$output_dir

# 1.2. Creating output and temporary folders

output_subdirs <- c("Continuous_Results", "Binary_Results", "Results_for_calculations",
                    "Variable Importance", "RDS/Occs", "RDS/Model Predictions",
                    "Model_stats/species", "Model_issues/species", "Run_metadata", "Profiling",
                    "temp_HMs_to_REMOVE")
for (d in output_subdirs) {
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)
}

temp_dir <- file.path(output_dir, "temp_HMs_to_REMOVE")

# Random seed (env var SDM_SEED, default 2026). The seed is set again right before each random
# step (thinning, background points, k-fold partitions, uncertainty refits). Step offsets in use:
# 1 thinning, 3 background, 4 folds; 10*i + 2 background and 10*i + 3 folds for refit i. Retired
# (kept unused so the other draws don't change): 2 and 10*i + 1 (2024 randomPoints call), 5 (random
# collinear pick). One set.seed() per
# species is not enough: raster names its temp files with sample(), so whenever it writes to disk
# (which depends on free RAM) it uses up random numbers and shifts every later draw.
run_seed <- cfg$seed

# Background points are sampled uniformly from study-area cells where every predictor has a value,
# for the main model and the uncertainty refits (the 2024 run sampled over the bounding box; see
# docs/experiments/background_sampling.md).
# Background point count (env var SDM_BG_COUNT): a positive whole number, default 25000, capped at
# the number of valid cells.
# A fixed count: map stability depended on the number of points, not on study-area size, and it
# keeps uncertainty layers comparable across species. See docs/experiments/background_count.md
bg_count <- cfg$bg_count
# Uncertainty refits draw at most this share of the valid cells. Without it, a study area with fewer
# valid cells than bg_count gives every refit the same background (all cells), so the 3 refits are
# identical and the uncertainty map is 0 everywhere (tested 2026-12-02 on Lomatium brandegeei).
# The main model still uses all cells in that case. See docs/CHANGELOG.md.
refit_bg_share <- 0.40

# Helpers: seed_step(), valid_predictor_cells(), sample_background(), select_noncollinear()
source(file.path(repo_dir, "R", "sdm_helpers.R"))
# Per-species results/issues files: write_issue(), write_species_results(), species_completed()
source(file.path(repo_dir, "R", "species_outputs.R"))
# Timing and memory per section: section_profiler() writes Profiling/<species>_profile.csv
source(file.path(repo_dir, "R", "profiling.R"))

# 1.3. Setting temp directory
# float64 temp files: raster's default (float32) rounds values whenever it works on disk instead of
# in memory, which depends on free RAM, so results could differ between machines
rasterOptions(tmpdir = temp_dir, datatype = "FLT8S")

# Plots from the loop go to <output_dir>/Rplots.pdf instead of the data folder (the working
# directory), which should stay input-only. Only when not interactive: RStudio keeps its own device.
if (!interactive()) options(device = function(...) grDevices::pdf(file.path(output_dir, "Rplots.pdf"), ...))

# 1.4. Test mode (SDM_TEST_MODE=true): fewer models and repetitions for a fast check. Cleaning rules,
# selection criteria and thresholds are the same; background count comes from config (500).
main_rm <- if (cfg$test_mode) c(1) else c(0.5, 1, 2)  # rm grid changed from c(0.05, 0.5, 1) in 2026
n_refits <- if (cfg$test_mode) 2 else 3               # uncertainty refits
test_kfolds <- 3                                      # random k-fold folds in test mode (default 5)

# species_to_run was chosen at the top of the script (R/species_selection.R)

# Sections 0-1 run once per R process; their time goes in the first profiled species' file
setup_seconds <- as.numeric(difftime(Sys.time(), script_start, units = "secs"))

for (i in species_to_run){

  # Skip species that already have a results or issues file (a rerun or a Batch retry), unless
  # --overwrite or SDM_OVERWRITE=true. Overwriting first removes the old outcome file.
  if (species_completed(output_dir, i)) {
    if (!overwrite) {
      message("Skipping ", i, ": already completed (results or issues file exists; use --overwrite to rerun)")
      next
    }
    clear_species_outcome(output_dir, i)
  }
  
  # set start time 
  
  start_time <- Sys.time()

  # Step 3 profiling: one row per section in Profiling/<species>_profile.csv (see R/profiling.R)
  prof <- section_profiler(file.path(output_dir, "Profiling", paste0(i, "_profile.csv")), temp_dir,
                           setup_seconds = setup_seconds)
  setup_seconds <- NULL  # setup is reported once per R process

  # version.string R version 
  R.Version()
  
  # 1.4. Setting Projection to preserve area for all files 
  
  # Lon-Lat 
  wgs84 <- "+proj=longlat +datum=WGS84 +no_defs"
  
  # Albers Equal Area Conic
  #[See:](https://spatialreference.org/ref/esri/102001/proj4/) 
  aeac="+proj=aea +lat_1=50 +lat_2=70 +lat_0=40 +lon_0=-96 +x_0=0 +y_0=0 +ellps=GRS80 +datum=NAD83 +units=m +no_defs"
  
  # Sourcing species cleanup functions 
  
  # Kept inside the loop as in 2024: it also redefines wgs84 (adds +towgs84)
  source(file.path(repo_dir, "HSM_species_cleanup_functions.R"))
  
  # 2.Occurrences ------------
  
  # 2.1. Loading data from GBIF (https://www.gbif.org/)

  myspecies <- i
  species_rangemap <- read.csv("./Data/species_list/updated_species_list_taxonomy.csv")
  myspecies_rangemap <- species_rangemap[species_rangemap$Sci_Name == myspecies, ]
  
  sp <- export_gbif_data(myspecies)
  
  if(is.null(sp)){
    write_issue(output_dir, myspecies, count = "NULL", issue = "No species data on GBIF", stage = "GBIF export")
    next
  }
  
  if (nrow(sp) < 5){
    write_issue(output_dir, myspecies, count = nrow(sp), issue = "Less than 5 observations - unable to run", stage = "GBIF export")
    next
  }
  prof$mark("2.1 Load occurrences")

  # 2.2. plotting uncleaned data 
  
  plot_gbif_data(sp)
  
  # 2.3. clean data 
  
  cl_species <- clean_gbif_data(sp)
  
  # sub step for birds select breeding coordinates 
  if (myspecies_rangemap$TAX_GROUP == "Birds"){ 
    cl_species <- cl_species %>% 
      filter(month %in% (4:8))
  }
  
  if (nrow(cl_species) < 5){
    write_issue(output_dir, myspecies, count = nrow(cl_species), issue = "Less than 5 observations - unable to run", stage = "Cleanup of species data")
    next
  }
  
  plot_gbif_data(cl_species)
  
  # get mode of observation year 
  
  getmode <- function(v) {
    uniqv <- unique(v)
    uniqv[which.max(tabulate(match(v, uniqv)))]
  }
  
  mode_year <- getmode(cl_species$year)
  
  if (mode_year < 1992){ 
    land_year <- 1992 
  } else if (mode_year > 2022){
    land_year <- 2022
  } else {
    land_year <- mode_year
  }
  prof$mark("2.2-2.3 Clean occurrences")

  # 2.4. Spatial thinning
  
  seed_step(run_seed, 1)
  obs_thin <- thin_data(cl_species)
  gc()
  
  if (nrow(obs_thin) < 5){
    write_issue(output_dir, myspecies, count = nrow(obs_thin), issue = "Less than 5 observations - unable to run", stage = "Thinning of species data")
    next
  }
  
  # 2.5. spatial points 
  
  Obs_gbif_data_sp <- convert_spatial_points(obs_thin)
  
  Obs_gbif_data_sp
  prof$mark("2.4-2.5 Thin occurrences")

  # 3. Area of study -------------
  
  # Creating box extent to download predictors
  
  # Several options here:
  # Geographic range: not for many species
  # Minimum convex polygon (MVP) with buffer
  
  # We will implement two options; (i) if range map exist read .shp file;
  #                               (ii) if not create MCP with buffer     
  
  # 3.1. Loading species list table
  
  if(myspecies_rangemap$Range == "Yes"){
    
    # 3.2. Range map
    
    # Box extent
    box_extent_analysis <- st_read(paste0("./Data/ECCC_Polygons/",myspecies, ".shp"))
    
    box_extent_analysis_bf <- box_extent_analysis %>% 
      st_as_sf() %>%
      st_transform(crs = wgs84)
    
    # Transform for plotting
    box_extent_analysis_bf_aeac <- st_as_sf(box_extent_analysis_bf)%>%
      st_transform(aeac)
    
  }else{
    
    # 3.3 MinImum convex polygon (mcp) with buffer  
    
    # Box extent
    box_extent_analysis <- mcp(Obs_gbif_data_sp, percent = 100)%>%
      st_as_sf()%>%
      st_transform(crs=aeac)
    
    # Buffering box extent
    box_extent_analysis_bf <-  st_buffer(box_extent_analysis, dist =  100000)%>%
      st_transform(crs=wgs84)
    
    # Transform for plotting
    box_extent_analysis_bf_aeac <- st_as_sf(box_extent_analysis_bf)%>%
      st_transform(aeac)
  }
  prof$mark("3 Study area")

  # 4. Predictors ------------
  
  # 4.1. Topographic heterogeneity
  
  # Vector_Ruggedness_Measure
  vrm <- raster("./Data/Topographic_Index/vrm_1KMmn_GMTEDmd.tif") %>% 
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf)
  names(vrm) <- "Vector_Ruggedness_Measure"
  
  # Roughness
  roughness <- raster("./Data/Topographic_Index/roughness_1KMmn_GMTEDmd.tif") %>%
    crop(box_extent_analysis_bf)   %>%
    resample(vrm, method = "ngb") %>% 
    mask(box_extent_analysis_bf)
  names(roughness) <- "Roughness"
  
  # Slope
  Slope <- raster("./Data/Topographic_Index/slope_1KMmn_GMTEDmd.tif") %>%
    crop(box_extent_analysis_bf)  %>%
    resample(vrm, method = "ngb") %>%
    mask(box_extent_analysis_bf) 
  names(Slope) <- "Slope"
  
  # Eastness
  Eastness <- raster("./Data/Topographic_Index/eastness_1KMmn_GMTEDmd.tif") %>%
    crop(box_extent_analysis_bf)  %>%
    resample(vrm, method = "ngb") %>% 
    mask(box_extent_analysis_bf)
  names(Eastness) <- "Eastness"
  
  # Northness
  Northness <- raster("./Data/Topographic_Index/northness_1KMmn_GMTEDmd.tif") %>%
    crop(box_extent_analysis_bf)  %>%
    resample(vrm, method = "ngb") %>% 
    mask(box_extent_analysis_bf)
  names(Northness) <- "Northness"
  
  gc()
  prof$mark("4.1 Topography")

  # 4.2. Bioclim
  
  # WorldClim 2.1 BIOCLIM is read from local files below (WorldClimTiles no longer used)

  # Creating folder
 # if(dir.exists("./bioclim_t")){
  #}else{
   # out_bioclim <-   dir.create("./bioclim_t")}
  
  # Loading tiles
  #clim_tiles <- tile_get(box_extent_bioclim, name =  "worldclim", var="bio", path = "./bioclim_t") # for 0.5 arcmin worldclim tiles of 
 
  # Merging tiles
  #clim_tiles_merge <- tile_merge(clim_tiles) %>%
   # resample(vrm, method = "ngb") %>% 
    #mask(box_extent_analysis_bf)
  
  
  bioclim_1 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_1.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Annual Mean Temperature"
  
  bioclim_2 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_2.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Mean Diurnal Range"
  
  bioclim_3 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_3.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Isothermality"
  
  bioclim_4 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_4.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Temperature Seasonality"
  
  bioclim_5 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_5.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Max Temperature of Warmest Month"
  
  bioclim_6 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_6.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Min Temperature of Coldest Month"
  
  bioclim_7 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_7.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Min Temperature of Coldest Month"
  
  bioclim_8 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_8.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Mean Temperature of Wettest Quarter"
  
  bioclim_9 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_9.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Mean Temperature of Driest Quarter"
  
  bioclim_10 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_10.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Mean Temperature of Warmest Quarter"
  
  bioclim_11 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_11.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Mean Temperature of Coldest Quarter"
  
  bioclim_12 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_12.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Annual Precipitation"
  
  bioclim_13 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_13.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Precipitation of Wettest Month"
  
  bioclim_14 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_14.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Precipitation of Driest Month"
  
  bioclim_15 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_15.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Precipitation Seasonality"
  
  bioclim_16 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_16.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Precipitation of Wettest Quarter"
  
  bioclim_17 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_17.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Precipitation of Driest Quarter"
  
  bioclim_18 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_18.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Precipitation of Warmest Quarter"
  
  bioclim_19 <- raster("./bioclim_t/climate/wc2.1_30s/wc2.1_30s_bio_19.tif") %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf) %>% 
    resample(vrm, method = "ngb")
  names(bioclim_1) <- "Precipitation of Coldest Quarter"
  gc()
  
  prof$mark("4.2 BIOCLIM")

  # 4.3. Productivity
  
  # Loading Dynamic Habitat Index  (all .tiff files)
  fpar_all <- list.files("./Data/fpar_can", pattern=".tif$", full.names = T)
  
  #  Band 1
  fpar_b1_mean <- lapply(fpar_all, raster, band=1) %>%           # Create raster
    stack()  %>%                                                 # Stack them
    crop(box_extent_analysis_bf) %>%  # Crop to extent
    calc(mean)%>%                                                # Apply function to calculate mean
    resample(vrm, method = "ngb") %>% 
    mask(box_extent_analysis_bf)                      # resample using previous raster
  names(fpar_b1_mean) <- "Cummulative_annual_productivity_b1"    # rename variable
  
  #  Band 2
  fpar_b2_mean <- lapply(fpar_all, raster, band=2) %>%           # Create raster
    stack()  %>%                                                 # Stack them
    crop(box_extent_analysis_bf)%>%  # Crop to extent
    calc(mean)%>%                                                # Apply function to calculate mean
    resample(vrm, method = "ngb") %>%
    mask(box_extent_analysis_bf)                                 # resample using previous raster
  names(fpar_b2_mean) <- "Minimum_annual_productivity_b2"        # rename variable
  
  #  Band 3
  fpar_b3_mean <- lapply(fpar_all, raster, band=3) %>%           # Create raster
    stack()  %>%                                                 # Stack them
    crop(box_extent_analysis_bf)%>%                                # Crop to extent
    calc(mean)%>%                                                # Apply function to calculate mean
    resample(vrm, method = "ngb") %>%
    mask(box_extent_analysis_bf)                                 # resample using previous raster
  names(fpar_b3_mean) <- "Variation_annual_productivity_b3"      # rename variable
  gc()
  
  prof$mark("4.3 fPAR")

  # 4.4. Water proximity
  
  # Percentage of lakes
  
  lakes_100m <- raster("./Data/Lakes/Lakes_100_wgs84.tif")%>% # Lakes North America 100m resolution
    crop(box_extent_analysis_bf) 
  
  
  lakes_100m_agg <- aggregate(lakes_100m, fact=10, fun=sum)%>% # aggregating 100m cells into 1000m cells, using 'sum' function
    resample(vrm, method = "ngb") %>%
    mask(box_extent_analysis_bf)
  names(lakes_100m_agg) <- "Lakes_percentage"
  gc()
  
  prof$mark("4.4 Lakes")

  # 4.5 Landcover data
  
  # Bare areas
  bare_areas <- raster(paste0("./Data/Landcover/bare_areas_reclass/landcover_" , land_year, "_bare_areas_resample.tif")) %>% 
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf)
  names(bare_areas) <- "Bare_areas"
  
  # Cropland 
  Cropland <- raster(paste0("./Data/Landcover/cropland_reclass/landcover_" , land_year, "_cropland_resample.tif")) %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf)
  names(Cropland) <- "Cropland"
  
  # Flooded vegetation 
  Flooded_vegetation <- raster(paste0("./Data/Landcover/flooded_vegetation_reclass/landcover_" , land_year, "_flooded_vegetation_resample.tif")) %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf)
  names(Flooded_vegetation) <- "Flooded_vegetation"
  
  # Grassland 
  Grassland <- raster(paste0("./Data/Landcover/grassland_reclass/landcover_" , land_year, "_grassland_resample.tif")) %>%                                         
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf)
  names(Grassland) <- "Grassland"
  
  # Other vegetation 
  Other_vegetation <- raster(paste0("./Data/Landcover/other_vegetation_reclass/landcover_" , land_year, "_other_vegetation_resample.tif")) %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf)
  names(Other_vegetation) <- "Other_vegetation"
  
  # Snow and ice 
  Snow_ice <- raster(paste0("./Data/Landcover/snow_ice_reclass/landcover_" , land_year, "_snow_ice_resample.tif")) %>%                                        
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf)
  names(Snow_ice) <- "Snow_and_ice"
  
  # Tree cover 
  Tree_cover <- raster(paste0("./Data/Landcover/forests_reclass/landcover_" , land_year, "_forests_resample.tif")) %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf)
  names(Tree_cover) <- "Tree_cover"
  
  # Urban areas 
  Urban_areas<- raster(paste0("./Data/Landcover/urban_reclass/landcover_" , land_year, "_urban_resample.tif"))  %>%
    crop(box_extent_analysis_bf) %>% 
    mask(box_extent_analysis_bf)
  names(Urban_areas) <- "Urban_areas"
  gc()
  
  prof$mark("4.5 Landcover")

  # 4.6.  Stacking Predictors ----------
  
  predictors <- stack(vrm,
                      roughness,
                      Slope,
                      Eastness,
                      Northness,
                      lakes_100m_agg,
                      if(maxValue(fpar_b1_mean) != 0){fpar_b1_mean}else{},
                      if(maxValue(fpar_b2_mean) != 0){fpar_b2_mean}else{},
                      if(maxValue(fpar_b3_mean) != 0){fpar_b3_mean}else{},
                      bioclim_1,
                      bioclim_2,
                      bioclim_3,
                      bioclim_4,
                      bioclim_5,
                      bioclim_6,
                      bioclim_7,
                      bioclim_8,
                      bioclim_9,
                      bioclim_10,
                      bioclim_11,
                      bioclim_12,
                      bioclim_13,
                      bioclim_14,
                      bioclim_15,
                      bioclim_16,
                      bioclim_17,
                      bioclim_18,
                      bioclim_19,
                      #clim_tiles_merge, 
                      if(maxValue(bare_areas) != 0 ){bare_areas}else{}, 
                      if(maxValue(Cropland) != 0 ){Cropland}else{}, 
                      if(maxValue(Grassland) != 0 ){Grassland}else{},
                      if(maxValue(Flooded_vegetation) != 0 ){Flooded_vegetation}else{}, 
                      if(maxValue(Other_vegetation) != 0 ){Other_vegetation}else{},
                      if(maxValue(Snow_ice) != 0){Snow_ice}else{},
                      if(maxValue(Tree_cover) != 0 ){Tree_cover}else{},
                      if(maxValue(Urban_areas)!=0){Urban_areas}else{}, na.rm=T)
  
  rm(vrm, roughness, Slope, Eastness, Northness, lakes_100m_agg, lakes_100m, fpar_b1_mean, fpar_b2_mean,
     fpar_b3_mean, bare_areas, Cropland, Grassland, Flooded_vegetation, Other_vegetation,
     Snow_ice, Tree_cover, Urban_areas, bioclim_1,bioclim_2,bioclim_3,bioclim_4,bioclim_5,bioclim_6,bioclim_7,
     bioclim_8,bioclim_9,bioclim_10, bioclim_11,bioclim_12,bioclim_13,bioclim_14,bioclim_15,bioclim_16,bioclim_17,
     bioclim_18,bioclim_19)
  gc()
  prof$mark("4.6 Stack predictors")

  # 4.7. Removing collinear variables
  
  # One variable per correlated group (|r| >= 0.70), chosen by a fixed rule (select_noncollinear);
  # the 2024 run picked one at random with removeCollinearity(select.variables = TRUE)
  collinearity_test <- select_noncollinear(predictors, cutoff = 0.70)
  gc()
  
  # Sub-setting variables
  noncollinear_predictors <- stack(subset(predictors, collinearity_test))
  
  noncollinear_predictors[[2]]
  
  rm(predictors, box_extent_analysis, box_extent_analysis_bf_aeac)
  prof$mark("4.7 Collinearity")

  # 5. Creating background points ----------
  # Fixed count (SDM_BG_COUNT, default 25000), capped at the valid cells in section 7. The 2024 run
  # used a share of study-area cells instead (see docs/CHANGELOG.md).
  background_points <- bg_count

  # 6. Removing occurrences with NA predictors -----------
  # Runs only for <= 50 thinned points (open methods question). The 2024 script also built a KDE
  # "bias layer" of the species' own points here, but never used it as sampling weights; removed
  # 2026-12-02 (sampling bias is handled by thinning only; see docs/CHANGELOG.md).
  gc()
  
  
  if (nrow(obs_thin) <= 50){
    x <- raster::extract(noncollinear_predictors, obs_thin)
    x
    z <- data.frame(obs_thin, x)
    z <- na.omit(z)
    if (nrow(z) < 5){
      write_issue(output_dir, myspecies, count = nrow(z), issue = "Less than 5 observations - unable to run", stage = "Removal of NA observations")
      next
    }
    
    obs_thin <- z %>% 
      dplyr::select("Longitude", "Latitude")
  }
  
  gc()
  prof$mark("5-6 NA removal")

  # 7. Model fitting ------
  
  # 7.1. Renaming observations columns
  occs <- st_as_sf(x = obs_thin,                         
                   coords =c("Longitude","Latitude"), crs=wgs84)
  
  occs_df <-  data.frame(st_coordinates(occs))%>%
    dplyr::rename(Longitude = X,  Latitude =  Y)
  
  # 7.2. background: uniform over study-area cells with all predictors non-NA
  bg_valid_cells <- valid_predictor_cells(noncollinear_predictors)
  bg_bias <- sample_background(background_points, noncollinear_predictors, bg_valid_cells, seed = run_seed, step = 3)
  colnames(bg_bias) <- colnames(occs_df)
  gc()
  prof$mark("7 Background points")

  # 8. Modeling (using Maxent in ENMeval) basic parameters
  
  # 8.1. Model settings
  
  # 8.1.1. Selecting features based on number of occurrences ---------------
  if(nrow(occs_df) <=10){
    meth = 'jackknife'
    features <- "L"
  }else if(nrow(occs_df) >10 && nrow(occs_df) <=15){
    meth = 'jackknife'
    features <- c("L", "Q", "LQ")
  }else if(nrow(occs_df) >15 && nrow(occs_df) <=25){
    meth = 'jackknife'
    features <- c("L", "Q", "H", "LQ", "QH")
  }else if(nrow(occs_df) >25 && nrow(occs_df) <=80){
    meth = 'randomkfold'
    features <- c("L", "Q", "H", "LQ", "QH")
  }else if(nrow(occs_df) > 80){
    meth = 'randomkfold'
    features <- c("Q",  "H", "LQ", "LQP", "QPT")
  }
  # Test mode: only the first feature class of the band (the band rules above still apply)
  if (cfg$test_mode) features <- features[1]
  features
  meth

  # 8.1.2. Partition: select method based on number of occurrences

  # In the 2024 run (ENMeval 2.0.4) `method = meth` overrode `partitions = 'user'`, so the
  # 10-fold user groups built here were ignored and ENMeval used its own partitions:
  # jackknife for <=25 points, random 5-fold (default kfolds) for >25. ENMeval >= 2.0.5
  # removed `method`; `partitions = meth` keeps the 2024 behaviour (see docs/CHANGELOG.md).

  # 8.1.3. Run model, using ENMeval package (Maxent algorithm)
  gc()
  parallel::detectCores()

  # ENMeval >= 2.0.5 only accepts terra SpatRaster predictors (converted before seeding)
  envs_terra <- terra::rast(noncollinear_predictors)
  # NULL is ENMeval's default (5 random folds); test mode uses fewer folds
  main_partition_settings <- if (cfg$test_mode && meth == "randomkfold") list(kfolds = test_kfolds) else NULL
  seed_step(run_seed, 4)  # random k-fold partitions are drawn inside ENMevaluate
  model_species <- ENMeval::ENMevaluate(occs = occs_df,
                                        envs = envs_terra,
                                        bg = bg_bias,
                                        algorithm = "maxent.jar",
                                        partitions = meth,
                                        partition.settings = main_partition_settings,
                                        # rm grid changed from c(0.05, 0.5, 1) in 2026 (see docs/CHANGELOG.md)
                                        tune.args = list(fc = features, rm = main_rm),
                                        parallel =  FALSE,
                                        doClamp = T,
                                        updateProgress = TRUE)
  prof$mark("8 Main model (ENMevaluate)")


  # 8.2. Model results 
  
  # 8.2.1. All models
  res_model_species <- model_species@results
  
  # 8.2.2. let's add background point and observations
  res_model_species$bg_points <- length(model_species@bg[,1])
  res_model_species$occs_points <- length(model_species@occs.grp)
  
  # 8.2.3. Let's now choose the optimal model settings based on the sequential criteria and examine it.
  # lowest value of omission rate (or.10p.avg)
  # to resolve tied or.10p.avg, we used highest AUC value (auc.val.avg)
  
  optimal_model <- eval.results(model_species)%>%
    filter(!is.na(or.10p.avg))%>% 
    filter(or.10p.avg == min(or.10p.avg)) %>% 
    filter(auc.val.avg == max(auc.val.avg))
  
  optimal_model
  
  # 8.2.4.Variable importance
  mod.seq <- eval.models(model_species)[[optimal_model$tune.args]]
  
  plot(mod.seq, type = "cloglog") 
  variable_importance <- as.data.frame(model_species@variable.importance[[as.vector(optimal_model$tune.args[1])]])[,-2]
  v <- variable_importance %>% 
    arrange(desc(permutation.importance))
  
  write.csv(v, file = file.path(output_dir, "Variable Importance", paste0(myspecies, "_variable_importance.csv")))
  prof$mark("8.2 Model selection, importance")
  # 9. Predictions -------
  
  all_model_prediction <- eval.predictions(model_species)
  # ENMeval >= 2.0.5 returns a SpatRaster; convert back to raster for the code below.
  # Layer name selects the same layer the 2024 factor index did.
  best_model_prediction <- raster::raster(eval.predictions(model_species)[[as.character(optimal_model$tune.args)]])
  
  plot(best_model_prediction) 
  plot(occs, add=T)
  prof$mark("9 Predictions")

  # 10.  Model uncertainty ---------
  
  # 10.1.Modelling
  model_10 <- list()
  # Refit background: the main-model count, but at most refit_bg_share of the valid cells
  refit_bg_points <- min(background_points, round(refit_bg_share * length(bg_valid_cells)))
  cat("Background points: valid cells", length(bg_valid_cells), "| main model", nrow(model_species@bg),
      "| each refit", min(refit_bg_points, length(bg_valid_cells)), "\n")

  for(i in seq_len(n_refits)){
    cat(paste0("Testing background points_model_", i), '\n')
    
    # 10.2. background (same sampling as the main model, new draw per refit, refit_bg_points)
    bg_bias <- sample_background(refit_bg_points, noncollinear_predictors, bg_valid_cells, seed = run_seed, step = 10 * i + 2)
    colnames(bg_bias) <- colnames(occs_df)
    
    seed_step(run_seed, 10 * i + 3)
    model_10[[i]] <- ENMevaluate(occs = occs_df,
                                 envs = envs_terra,
                                 bg = bg_bias,
                                 algorithm = 'maxent.jar',
                                 partitions = 'block',
                                 tune.args = list(fc = "L", rm = 1),
                                 parallel =  FALSE,
                                 updateProgress = TRUE
    )
    prof$mark(paste("10 Uncertainty refit", i))
  }
  
  # 10.3. Calculating coefficient of variance
  model_10_predictions <- stack(lapply(model_10, function(m) raster::raster(eval.predictions(m))))
  uncertainty <- raster::cv(model_10_predictions, na.rm=F)
  prof$mark("10.3 Uncertainty CV")

  # 11. Projecting outputs -----------
  # Projecting to aeac to preserve areas and allow calculations 
  model_species_prediction_p <- projectRaster(best_model_prediction, crs = aeac, res = 1000, method = "bilinear")
  uncertainty_p <- projectRaster(uncertainty, crs = aeac, res = 1000, method = "bilinear")
  
  par(mfrow=c(1,2))
  plot(model_species_prediction_p)
  plot(uncertainty_p)
  
  par(mfrow=c(2,1))
  plot(model_species_prediction_p)
  plot(best_model_prediction)
  plot(uncertainty_p)
  
  plot(best_model_prediction)
  
  plot(model_species_prediction_p)
  dev.off()
  prof$mark("11 Projection, plots")
  # 12. Thresholding values:
  
  # 90% of records 
  
  write_rds(occs, file.path(output_dir, "RDS", "Occs", myspecies))
  # readAll: if raster holds the layer in a temp file, the RDS would store only a pointer to it,
  # and the temp folder is emptied after each species
  write_rds(if (fromDisk(best_model_prediction)) readAll(best_model_prediction) else best_model_prediction,
            file.path(output_dir, "RDS", "Model Predictions", myspecies))
  
  pred_vals_presence <- raster::extract(best_model_prediction, occs)
  
  pred_vals_presence <- pred_vals_presence[!is.na(pred_vals_presence)]
  
  n10 <- ceiling(length(pred_vals_presence) * 0.1)
  
  threshold <- sort(pred_vals_presence)[n10]
  
  binarize <- function(x){
    ifelse(x <= threshold, 0,
           ifelse(x > threshold, 1, NA))
  }
  
  or.10.threshold.imposed <- calc(best_model_prediction, fun=binarize)
  model_species_prediction_binary_p <- projectRaster(or.10.threshold.imposed, crs = aeac, res = 1000, method = "ngb")
  
  plot(or.10.threshold.imposed)
  prof$mark("12 Threshold, RDS")
  # 12. Write outputs -----------
  
  # 12.1. Load and project into NCC national grid 
  
  nat_grid <- raster("./Data/national_grid/constant_grid.tif")
  species_prediction_nat_grid <- projectRaster(best_model_prediction, crs = proj4string(nat_grid), res = 1000, method = "bilinear")
  species_uncertainty_nat_grid <- projectRaster(uncertainty, crs = proj4string(nat_grid), res = 1000, method = "bilinear")
  binary_species_prediction_nat_grid <- projectRaster(or.10.threshold.imposed, crs = proj4string(nat_grid), res = 1000, method = "ngb")
  # 12.1.1 Write NCC projected rasters 
  writeRaster(species_prediction_nat_grid, filename = file.path(output_dir, "Continuous_Results", paste0(myspecies, "_continuous.tif")), options = c('TFW = YES'), datatype = "FLT4S", overwrite = TRUE)  # float32 as in 2024
  writeRaster(species_uncertainty_nat_grid, filename = file.path(output_dir, "Continuous_Results", paste0(myspecies, "_uncertainty.tif")), options = c('TFW = YES'), datatype = "FLT4S", overwrite = TRUE)  # float32 as in 2024
  writeRaster(binary_species_prediction_nat_grid, filename = file.path(output_dir, "Binary_Results", paste0(myspecies, ".tif")), options = c('TFW = YES'), datatype= "INT4U", overwrite = TRUE)

  # 12.2. Write aeac projected rasters for calculations
  writeRaster(model_species_prediction_p, filename = file.path(output_dir, "Results_for_calculations", paste0(myspecies, "_continuous.tif")), options = c('TFW = YES'), datatype = "FLT4S", overwrite = TRUE)  # float32 as in 2024
  writeRaster(uncertainty_p, filename = file.path(output_dir, "Results_for_calculations", paste0(myspecies, "_uncertainty.tif")), options = c('TFW = YES'), datatype = "FLT4S", overwrite = TRUE)  # float32 as in 2024
  writeRaster(model_species_prediction_binary_p, filename = file.path(output_dir, "Results_for_calculations", paste0(myspecies, "_binary.tif")), options = c('TFW = YES'), datatype= "INT4U", overwrite = TRUE)
  prof$mark("12.1-12.2 Project, write rasters")

  # Report runtime, AUC, OR:
  end_time <- Sys.time()
  
  
  species_name <- myspecies
  common_landcover_year <- mode_year
  landcover_year_used <- land_year
  date_run <- as.character(Sys.Date())
  data_point_count <- nrow(obs_thin)
  run_time <- difftime(end_time, start_time , units= 'hours')
  auc_value <- optimal_model$auc.val.avg 
  or_value <- optimal_model$or.10p.avg
  
  if (optimal_model$auc.val.avg >= 0.75 & optimal_model$or.10p.avg <= 0.25){
    model_result <- "model informative, no issues"
  }
  if (optimal_model$auc.val.avg >= 0.75 & optimal_model$or.10p.avg > 0.25 & optimal_model$or.10p.avg <= 0.5){
    model_result <- "AUC normal, OR value between 0.25-0.5 - some concern in model predictions"
  }
  if (optimal_model$auc.val.avg < 0.75 & optimal_model$or.10p.avg > 0.25 & optimal_model$or.10p.avg <= 0.5){
    model_result <- "AUC below 0.75 - not informative, OR value between 0.25-0.5 - some concern in model predictions"
  }
  if (optimal_model$auc.val.avg >= 0.75 & optimal_model$or.10p.avg > 0.5){
    model_result <- "AUC normal, OR value greater than 0.5 - high concern in model predictions"
  }
  if (optimal_model$auc.val.avg < 0.75 & optimal_model$or.10p.avg > 0.5){
    model_result <- "AUC below 0.75 - not informative, OR value greater than 0.5 - high concern in model predictions"
  }
  if (optimal_model$auc.val.avg < 0.75 & optimal_model$or.10p.avg <= 0.25){
    model_result <- "AUC below 0.75 - not informative, OR normal" 
  }
  
  # Same columns as Results_2024/Model_stats/Reported_model_results.csv; written in 12.4
  results_row <- data.frame(cbind(species_name, common_landcover_year, landcover_year_used, date_run, data_point_count, run_time, auc_value, or_value, model_result))

  # 12.3. Run metadata (one JSON per species; counts and settings only, no coordinates)
  run_metadata <- list(
    species = myspecies,
    date_run = date_run,
    git_commit = git_commit(repo_dir),
    test_mode = cfg$test_mode,
    seed = run_seed,
    java_heap = cfg$java_heap,
    r_version = R.version.string,
    packages = package_versions(c("ENMeval", "predicts", "dismo", "raster", "terra", "sf",
                                  "CoordinateCleaner", "spThin", "rJava")),
    landcover_year_mode = mode_year,
    landcover_year_used = land_year,
    occurrence_points = nrow(occs_df),
    # ENMeval drops occurrences with NA predictors and duplicates within a raster cell, so the
    # model can use fewer points than occurrence_points (which sets the feature classes)
    occurrence_points_model = nrow(model_species@occs),
    partitions = meth,
    n_folds = length(unique(model_species@occs.grp)),
    tune_grid = list(fc = features, rm = main_rm),
    predictors_kept = names(noncollinear_predictors),
    background_valid_cells = length(bg_valid_cells),
    background_main = nrow(model_species@bg),
    background_refit = min(refit_bg_points, length(bg_valid_cells)),
    uncertainty_refits = n_refits,
    selected_fc = as.character(optimal_model$fc),
    selected_rm = as.numeric(as.character(optimal_model$rm)),
    threshold_10p = threshold,
    auc_val_avg = auc_value,
    or_10p_avg = or_value,
    quality_label = model_result,
    run_time_hours = as.numeric(run_time)
  )
  jsonlite::write_json(run_metadata, file.path(output_dir, "Run_metadata", paste0(myspecies, "_run_metadata.json")),
                       auto_unbox = TRUE, digits = NA, pretty = TRUE)

  # 12.4. Results row, written last: its file marks the species as complete, so a rerun or Batch
  # retry skips it. Combine the per-species files with combine_outputs.R.
  write_species_results(output_dir, myspecies, results_row)
  prof$mark("12.3-12.4 Metadata, results")

  # remove temporary files 
  temp_fold <- temp_dir
  
  # get all files in the directories, recursively
  f <- list.files(temp_fold, include.dirs = F, full.names = T, recursive = T)
  # remove the files
  file.remove(f)
  prof$mark("Temp cleanup")

}
