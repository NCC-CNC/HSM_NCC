# Container image for the HSM pipeline on Cloud Batch (one image per commit, tag = commit SHA).
# R 4.6.2 (rocker/r-ver, Ubuntu 24.04) with Ubuntu's GDAL/PROJ/GEOS, Java for MaxEnt, the R packages
# pinned in renv.lock, maxent.jar 3.4.3, and the pipeline code with its tests. Nothing is installed at run
# time. Inputs and outputs come in at run time: SDM_DATA_DIR, SDM_OUTPUT_DIR (see README / CLAUDE.md).
FROM rocker/r-ver:4.6.2

# System libraries and Java (see the script for why rocker/r-ver, not rocker/geospatial)
COPY tools/install_system_deps.sh /tmp/install_system_deps.sh
RUN sh /tmp/install_system_deps.sh

# R packages: exactly the versions in renv.lock (renv first, at the locked version). Posit Package Manager
# serves Linux binaries, so most packages need no compiling. Own layer: cached until renv.lock changes.
WORKDIR /opt/hsm
COPY renv.lock renv.lock
COPY tools/check_lockfile.R tools/install_renv.R tools/
# Binaries must match the image's Ubuntu release (read from /etc/os-release; rocker 4.6.2 is Ubuntu 26.04)
ENV RENV_CONFIG_CACHE_ENABLED=FALSE
RUN . /etc/os-release \
  && export RENV_CONFIG_REPOS_OVERRIDE="https://packagemanager.posit.co/cran/__linux__/${VERSION_CODENAME}/latest" \
  && echo "Package binaries: $RENV_CONFIG_REPOS_OVERRIDE" \
  && Rscript tools/install_renv.R \
  && Rscript -e 'renv::restore(lockfile = "renv.lock", library = .libPaths()[1], prompt = FALSE)' \
  && Rscript tools/check_lockfile.R

# maxent.jar 3.4.3 (the version used in 2024 and locally) from the open-source MaxEnt repo, pinned to a commit
# and checked against its sha256; predicts (via ENMeval) looks for it in its java folder
ARG MAXENT_URL=https://raw.githubusercontent.com/mrmaxent/Maxent/a868065dfc434ec6cce234b13567ec59d5349972/ArchivedReleases/3.4.3/maxent.jar
ARG MAXENT_SHA256=a41461347698f492cf4123eaf368628fb9e80881858df555678f108cb3efa797
RUN dest="$(Rscript -e 'cat(system.file("java", package = "predicts"))')" \
  && curl -sSfL -o "$dest/maxent.jar" "$MAXENT_URL" \
  && echo "$MAXENT_SHA256  $dest/maxent.jar" | sha256sum -c -

# Pipeline code, species lists and tests (fixtures are small and non-sensitive, so the image can test itself)
COPY . .

# Recorded in each species' run_metadata.json (there is no .git in the image)
ARG GIT_COMMIT=unknown
ARG IMAGE_TAG=unknown
ENV SDM_GIT_COMMIT=$GIT_COMMIT \
    SDM_IMAGE=$IMAGE_TAG

CMD ["Rscript", "run_pipeline.R"]
