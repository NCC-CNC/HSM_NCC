library(readr)
library(tidyverse)
library(rgbif)
s <- read_csv("C:/Results_RDS/2026_01_21_sp_list.csv")

matches <- s %>%
  name_backbone_checklist() # match to backbone

gbif_taxon_keys <- matches %>%
  filter(matchType != "NONE", !is.na(speciesKey)) %>% # drop unmatched and genus-level (HIGHERRANK) matches
  pull(speciesKey) %>%
  unique() # several names can map to the same species

# names left out of the download (no match, or matched only above species level)
matches %>%
  filter(matchType == "NONE" | is.na(speciesKey)) %>%
  select(verbatim_name, matchType, rank, matched_name = scientificName, status, confidence) %>%
  write_csv("C:/HSM_NCC/Data/GBIF_List_2026_unmatched_species.csv")

Sys.setenv(GBIF_USER = "nikoldim_97",
           GBIF_PWD = "Formosa@57",
           GBIF_EMAIL = "nikol.dimitrov@natureconservancy.ca")

Obs_gbif_data <- occ_download(pred_in("speciesKey", gbif_taxon_keys),
                              pred("hasCoordinate", TRUE),
                              pred("hasGeospatialIssue", FALSE),
                              pred_in("basisOfRecord", c("HUMAN_OBSERVATION", "OCCURRENCE")),
                              pred_lte("coordinateUncertaintyInMeters", 1000),
                              pred_in("country", c("CA", "US")),
                              pred_gte("year", 1970),   # exclude observations before 1970
                              format = "SIMPLE_CSV")

Obs_gbif_data

occ_download_wait(Obs_gbif_data)

d <- occ_download_get(Obs_gbif_data) %>%
  occ_download_import()


l <- d %>%
  split(f = as.factor(.$species))
