#!/bin/sh
# System libraries for the R packages in renv.lock, and Java for rJava / maxent.jar. Ubuntu's own GDAL,
# PROJ and GEOS: the Posit Package Manager Linux binaries (sf, terra, ...) for this Ubuntu release are built
# against these, so the base image is rocker/r-ver (plain R), not rocker/geospatial (its own GDAL build).
# List from renv::sysreqs(<packages in renv.lock>, distro = "ubuntu:26.04") (pandoc and gdal-bin left out:
# the pipeline and tests use neither). Used by the Dockerfile and by CI's install diagnostics.
set -e
export DEBIAN_FRONTEND=noninteractive
# Ubuntu mirrors sometimes fail mid-sync ("File has unexpected size"): fetch indexes by hash, and retry
apt_opts="-o Acquire::Retries=5 -o Acquire::By-Hash=force"
n=0
until apt-get $apt_opts update; do
  n=$((n + 1))
  if [ "$n" -ge 5 ]; then echo "apt-get update failed 5 times" >&2; exit 1; fi
  sleep 30
done
apt-get $apt_opts install -y --no-install-recommends \
  default-jdk curl ca-certificates make cmake \
  libgdal-dev libgeos-dev libproj-dev libsqlite3-dev libudunits2-dev \
  libpq-dev libxml2-dev libcurl4-openssl-dev libssl-dev libicu-dev zlib1g-dev libuv1-dev libx11-dev \
  libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
  libpng-dev libtiff-dev libjpeg-dev libwebp-dev
rm -rf /var/lib/apt/lists/*
R CMD javareconf
