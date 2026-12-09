#!/bin/sh
# System libraries for the R packages in renv.lock, and Java for rJava / maxent.jar. Ubuntu's own GDAL,
# PROJ and GEOS: the Posit Package Manager Linux binaries (sf, terra, ...) are built against these, so the
# base image is rocker/r-ver (plain R), not rocker/geospatial (its own GDAL build, which the binaries can't
# load). Used by the Dockerfile and by CI's install diagnostics.
set -e
apt-get update
apt-get install -y --no-install-recommends \
  default-jdk curl ca-certificates \
  libgdal-dev libgeos-dev libproj-dev libsqlite3-dev libudunits2-dev \
  libpq-dev libxml2-dev libcurl4-openssl-dev libssl-dev libicu-dev zlib1g-dev \
  libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
  libpng-dev libtiff5-dev libjpeg-dev libwebp-dev
rm -rf /var/lib/apt/lists/*
R CMD javareconf
