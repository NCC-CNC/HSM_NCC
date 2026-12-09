# Habitat Suitability Models (HSMs)
### Collaborators
- Juan Zuloaga and Andrew Gonzalez (McGill University)
- Nikol Dimitrov and Richard Schuster (The Nature Conservancy of Canada)

### Objectives
Develop HSMs for a selected group of species in Canada as a complementary tool to help The Nature Conservancy of Canada in conservation planning.

### Scope/Extent
- This is an exploratory analysis using coarse resolution datasets (~1km2).
- Canada

### Data
- Observations (points): <a href="https://www.gbif.org/" target="_blank" rel="noopener"><span>GBIF</span> </a>
- Extent of the analysis: we used geogrpahic range maps when available; otherwise we created a minimum convex polygon (MCP) using all available observations and buffered it using a distance of 100 km (R function/package: <a href="https://rdrr.io/cran/adehabitatHR/man/mcp.html" target="_blank">mcp {adehabitatHR}</a>). Earlier versions of this README said 10 km, but the 2024 run used 100 km (see docs/CHANGELOG.md).
- Predictors (rasters):
  - **Topographic heterogeneity** developed by <a href="https://www.nature.com/articles/sdata201840" target="_blank">Amatulli et al 2018</a>. Access date (September 17, 20)  <a href="http://www.earthenv.org/topography" target="_blank">on this website</a>. `Vector Ruggedness Measure (VRM)`, `Roughness`, `Eastness`, `Northness`, `Slope`.
  - **The Dynamic Habitat Index (DHI)** is an integrated metric of vegetation production from satellite imagery that measures the fraction of photosynthetically active radiation (or fPAR) intercepted by vegetation (<a href="https://www.sciencedirect.com/science/article/pii/S1470160X08000071?casa_token=r7JKpy2f-ocAAAAA:MxkcwYeyPJx-n8_i4efA3gqAWuXOcebBwILc_faNT1oP2otQFxFiF_Zvzcq9As0n0wTBnW2ATA#bib53" target="_blank">Coops et al 2008</a>). `Cummulative annual productivity`, `the minimum level of vegetation cover`, and `the degree of seasonality`. Access date: November, 2019. Spatial resolution: 0.0083 decimal degrees (~ 1 Km resolution). Datasets downloaded from: (<a href="http://silvis.forest.wisc.edu/data/dhis/" target="_blank">DHI, from the Silvis Lab</a>).
  - **BIOCLIM (1970-2000)**. Nineteen (19) bioclimatic variables from <a href="https://www.worldclim.org/data/worldclim21.html" target="_blank">Worldclim</a> (<a href="https://rmets.onlinelibrary.wiley.com/doi/abs/10.1002/joc.1276" target="_blank">Hijmans et al 2005</a>); using R function/package (<a href="https://github.com/kapitzas/WorldClimTiles/" target="_blank">tile_name, tile_get and tile_merge {WorldClimTiles}</a>).
  - **Percentage of lakes**. We calculated the number of lake-pixels (100m) within a 1000 pixel size, using lakes datasset from <a href="https://hydrosheds.org/page/hydrolakes" target="_blank">HydroLakes v1</a>.
  - **Landcover**. We aggregated 32 landcover types of the years 1992 and 2020 from <a href="https://www.esa-landcover-cci.org/" target="_blank" rel="noopener"><span>ESA-CCI</span> </a> into 8. We then reclassified these landscover types into binary presence absence rasters and used a 9x9 moving window analysis to convert them into continuous variables. This moving window analysis was conducted by calculating the proportion of cells that had a given landcover type within the 9X9 window. We then selected the landcover year for each species based on the most common year of observations for that species.

### Methods
#### Model settings
- We used <a href="https://www.sciencedirect.com/science/article/pii/S030438000500267X" target="_blank">Maxent</a> algorithm (for Maxent performance see also: <a href="https://onlinelibrary.wiley.com/doi/10.1111/j.0906-7590.2006.04700.x" target="_blank">Hernandez et al. 2006</a>; <a href="https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0063708" target="_blank">Aguirre-Gutierrez et al. 2013</a>; <a href="https://onlinelibrary.wiley.com/doi/full/10.1111/ecog.03049" target="_blank">Philips et al. 2017</a>; <a href="https://onlinelibrary.wiley.com/doi/full/10.1111/ddi.13536?campaign=wolearlyview" target="_blank">Radomsky et al. 2017</a>) implemented in the `ENMeval` v.2.0.0 package (<a href="https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/2041-210X.13628?campaign=woletoc" target="_blank">Kass et al 2021</a>) in R.
- Spatial filtering (thining): To reduce spatial sampling bias and spatial autocorrelation in species observations we thinned the occurrence data set of each species using a thinning algorithm (implemented in the <a href="https://cran.r-project.org/web/packages/spThin/index.html" target="_blank">spThin</a> package by (<a href="https://onlinelibrary.wiley.com/doi/full/10.1111/ecog.01132" target="_blank">Aiello-Lammens et al 2015</a>), using a distance of 1 Km.
- Multicolinearity: we used a correlation coefficient threshold of 0.7 (<a href="https://onlinelibrary.wiley.com/doi/full/10.1111/j.1600-0587.2012.07348.x">Dormann et al 2012</a>) to select a set of uncorrelated variables. Predictors are grouped as in the removeCollinearity function from the <a href="https://onlinelibrary.wiley.com/doi/full/10.1111/ecog.01388" target="_blank">virtualspecies</a> package in R (Pearson |r| over all study-area cells, complete-linkage clustering, so every pair within a group has |r| ≥ 0.7). From each group we keep the variable with the lowest mean |r| with the variables outside the group, i.e. the one adding the most independent information. (The 2024 run used removeCollinearity's random choice of one variable per group.)
- Background points (bg): 25,000 per species, or every valid pixel if the study area has fewer. They are sampled uniformly at random, without replacement, from study-area pixels where all predictors have values. The uncertainty refits use the same sampling and count, but at most 40% of the valid pixels (see Uncertainty map). A fixed count was chosen after a sensitivity test: model selection and maps stabilised from about 20,000–25,000 points regardless of study-area size, and a fixed count keeps the uncertainty maps comparable across species (docs/experiments/background_count.md, docs/experiments/background_sampling.md).
 - Points used by the model: after thinning, points where any predictor has no value are dropped and only one point is kept per 1 km predictor pixel. The number of observations that sets the feature classes and partitioning below, and the reported point count, are these points. Species with fewer than 5 are not modelled.
 - Sampling bias: GBIF records cluster near roads, towns and southern Canada. This is addressed only by the 1 km thinning; background points are not weighted for sampling effort. (The 2024 script built a kernel density layer of each species' own observations but did not use it.) See Future work.
 - Features (fc): “The idea of Maxent is to estimate a target probability distribution by finding the probability distribution of maximum entropy (i.e., that is most spread out, or closest to uniform), subject to a set of constraints that represent our incomplete information about the target distribution. The information available about the target distribution often presents itself as a set of real-valued variables, called “features”, and the constraints are that the expected value of each feature should match its empirical average (average value for a set of sample points taken from the target distribution). When Maxent is applied to presence-only species distribution modeling, the pixels of the study area make up the space on which the Maxent probability distribution is defined, pixels with known species occurrence records constitute the sample points, and the features are climatic variables, elevation, soil category, vegetation type or other environmental variables, and functions thereof." (<a href="https://www.sciencedirect.com/science/article/abs/pii/S030438000500267X" target="_blank">Phillips et al., 2006</a>). Available features are: Linear (L), Quadratic (Q), Product (P), Threshold (T), and Hinge (H). We selected the type of features according to the number of observations (<a href="https://onlinelibrary.wiley.com/doi/full/10.1111/j.1600-0587.2013.07872.x" target="_blank">Merow et al., 2013</a>):
    - Less than 10 observations (L)
    - 11 - 15 observations (L, Q, LQ)
    - 16 - 80 observations (L, Q, LQ, H, QH)
    - More than 80 observations (Q, H, LQ, LQP, QPT)

- Regularization multiplier (rm): The 'rm' prevents model over-fittig and smooths the distribution, making it more regular. “A smaller RM value will result in a more localized output distribution that fits the given occurrence records better, but is more prone to overfitting. Overfitted models are poorly transferable to novel environments and, thus, not appropriate to project distribution changes under environmental change. A larger RM value will produce a prediction that can be applied more widely"  (<a href="https://www.mdpi.com/1999-4907/11/3/302" target="_blank">Li et al., 2020</a>). “More complex feature classes will require more regularization to yield accurate predictions.” (<a href="https://onlinelibrary.wiley.com/doi/full/10.1111/j.0906-7590.2008.5203.x" target="_blank"> Phillips and Dudík (2008)</a>). We used regularization values (RMs) proposed by (<a href="https://onlinelibrary.wiley.com/doi/full/10.1111/j.0906-7590.2008.5203.x" target="_blank"> Phillips and Dudík (2008)</a>), based on number of observations:
    - 0.50,
    - 1.00 (Default in MaxEnt) and,
    - 2.00.

    The 2024 run used 0.05, 0.50 and 1.00. From 2026, 0.05 was replaced by 2.00, because 0.05 overfit and fit more slowly in testing (see docs/CHANGELOG.md).
 - Data partitioning method
    - Random k-fold cross-validation (more than 25 observations; kfolds = 5, the ENMeval default). Earlier versions of this README said kfolds = 10, but the 2024 run used 5 (see docs/CHANGELOG.md); 5 folds were kept for 2026.
    - K-1 Jackknife (less than 25 observations).

#### Model evaluation
We implemented a sequential method to select the best model using two performance metrics. This approach uses cross-validation results by selecting models with the lowest average test omission rate, and to break ties, with the highest average validation AUC (<a href="https://onlinelibrary.wiley.com/doi/10.1111/ecog.04886" target="_blank">Kass et al 2020</a> and <a href="https://onlinelibrary.wiley.com/doi/abs/10.1111/jbi.12227" target="_blank">Radosavljevic & Anderson 2014</a>). If models tie on both, the simpler model is chosen (fewest feature classes, then the highest regularization multiplier), so exactly one model is selected. Models without an omission rate or AUC (failed cross-validation) are not considered; if no model has both, the species is reported as an issue and not mapped. AICc is not used. Further analysis were based on this ‘best model’.

- Omission rate (OR) indicates the “fraction of the test localities that fall into pixels not predicted as suitable for the species. A low omission rate is a necessary (but not sufficient) condition for a good model.” (<a href="https://www.sciencedirect.com/science/article/abs/pii/S030438000500267X" target="_blank">Phillips et al., 2006</a>). There is no thresholding rule developed yet to determine the optimal threshold for the omission rate, so we suggest this provisional relative scale (is the model potentially useful?): (0 - 0.25, the model can be informative; 0.25 - 0.50, there is some concern in model predictions; > 0.50 there is high concern in model predictions). Omission rate values(or.10p.avg).

- AUC values are “the probability that a random positive instance and a random negative instance are correctly ordered by the classifier.” (Phillips et al., 2006). AUC values above 0.75 are considered potentially useful (<a href="https://link.springer.com/chapter/10.1007/0-387-22648-6_4" target="_blank">Elith. 2002</a>) and <a href="https://onlinelibrary.wiley.com/doi/full/10.1111/j.0906-7590.2008.5203.x" target="_blank">Phillips and Dudík (2008)</a>). AUC values(auc.val.avg).

#### Uncertainty map
The model is refitted 3 times with a new random draw of background points each time (linear features, rm = 1, spatial block cross-validation; these settings are fixed, not the best model's). The uncertainty map is the coefficient of variation (%) among the 3 predicted maps, so it shows how much the prediction changes when only the background sample changes; it does not capture uncertainty from the occurrence data or from model selection. Each refit uses the main model's background count, but at most 40% of the study-area pixels with predictor values: when the main model uses every pixel (study areas under 25,000 pixels), refits drawing all pixels would be identical and give an uncertainty of zero everywhere. (Earlier versions of this README said 10 refits with the best model's parameters; the 2024 code ran 3 with the settings above.)

#### Model threshold 
Two binary maps are made from the continuous map; pixels at or above the threshold are presence (1):
- 10th percentile training presence: the value that at least 90% of the model's occurrence points reach (`Binary_Results/`).
- Maximum sensitivity + specificity (<a href="https://onlinelibrary.wiley.com/doi/10.1111/j.0906-7590.2005.03957.x" target="_blank">Liu et al. 2005</a>, <a href="https://onlinelibrary.wiley.com/doi/10.1111/jbi.12058" target="_blank">Liu et al. 2013</a>): the value that maximizes the share of occurrence points predicted present plus the share of background points predicted absent (specificity is estimated from background points, as there are no true absences) (`binary_results_sensitivity_specificity/`). Its value is reported as `threshold_sens_spec`.

### Outputs (rasters 1km2): 
The following outputs were projected onto the cells of the NCC national grid (projection: albers equal area conic, resolution: 1km2), so maps of different species line up cell for cell
- Habitat suitability map (continuous, and binary with each of the two thresholds)
- Uncertainty map (coefficient of variation across the 3 refits described above)

### Scaling up outputs 
Using 16 virtual machiches from Google Cloud Compute to scale up the work to produce 1000+ species outputs and biodiversity predictions.


  
 

### Running and testing
Run from the repository root with R 4.6 (PowerShell):

```powershell
$env:SDM_DATA_DIR   = "C:/HSM_NCC"            # inputs (Data/, bioclim_t/)
$env:SDM_OUTPUT_DIR = "C:/HSM_dev_outputs"    # all outputs (never the 2024 results folder)
$rscript = "C:\Program Files\R\R-4.6.2\bin\Rscript.exe"
& $rscript run_pipeline.R --species-list=config/species_lists/test_2024.txt --index=3  # one species
& $rscript run_pipeline.R --species-list=config/species_lists/dev.txt             # every species in a list
& $rscript run_pipeline.R --species="Lepus europaeus"                              # one named species
```

Species lists are text files with one species name per line (`#` starts a comment); examples are in `config/species_lists/`. The index counts from 0, as Cloud Batch's `BATCH_TASK_INDEX` does. Instead of the arguments you can set `SDM_SPECIES_LIST` and `BATCH_TASK_INDEX`. With no species chosen the script stops, except in test mode.

Each species writes one summary row: `Model_stats/species/<species>.csv` when it was modelled (written after all its other outputs), or `Model_issues/species/<species>.csv` when it was skipped for too little data. A species that already has one of these files is skipped on the next run, so an interrupted run can simply be started again; add `--overwrite` (or `SDM_OVERWRITE=true`) to rerun it. If a species fails with an unexpected error, the run writes `Model_errors/<species>.txt` (the error and the last section that finished), carries on with the next species and exits with a non-zero status; the species is not marked complete, so the next run tries it again. After the runs, combine the rows into `Model_stats/Reported_model_results.csv` and `Model_issues/Reported_model_issues.csv` (same columns as before):

```powershell
& $rscript combine_outputs.R   # uses the same SDM_OUTPUT_DIR
```

Other settings: `SDM_SEED` (default 2026), `SDM_BG_COUNT` (background points, default 25000) and `SDM_JAVA_HEAP` (default 64g). Each species also writes `Run_metadata/<species>_run_metadata.json`: settings, point and background counts, selected model, threshold, AUC, omission rate, quality label and package versions.

Each species also writes `Profiling/<species>_profile.csv`: one row per numbered section with its run time, peak R memory, Java heap in use, whole-process memory and raster temp-folder size (the log prints a `[profile]` line per section too). To print a per-species table with each section's share of the time:

```powershell
& $rscript profile_summary.R   # uses the same SDM_OUTPUT_DIR; also writes Profiling/profile_summary.csv
```

`run_pipeline.R` runs each species through `run_species()` ([R/run_species.R](R/run_species.R)), which calls one function per numbered section; the functions are in `R/`, grouped by section. [HSM_example.Rmd](HSM_example.Rmd) makes a short report for one modelled species from its saved outputs (parameters `species` and `output_dir`).

Tests (testthat):

```powershell
& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" -e "testthat::test_dir('tests')"   # unit tests
$env:SDM_RUN_SMOKE = "true"                                                          # add the smoke test
& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" -e "testthat::test_dir('tests')"
& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" -e "lintr::lint_dir('.')"          # style check: must report no lints
```

The smoke test runs the pipeline in test mode (`SDM_TEST_MODE=true`) on two small fixture species in `tests/fixtures/`, with ~5 km predictors, fewer models and repetitions, and the same cleaning rules, selection criteria and thresholds. It then compares the outputs with saved reference outputs in `tests/reference/`. One of the fixtures uses a synthetic range map. Fixture results test the code only; they are not habitat models.

On GitHub, every pull request builds the Docker image and runs the package-version check, lint, unit tests and smoke test inside it; all must pass (`.github/workflows/ci.yaml`, `build-test.yaml`).

#### Container image

Cloud runs use one Docker image per commit ([Dockerfile](Dockerfile)): R 4.6.2 on Ubuntu 26.04 (`rocker/r-ver`), Ubuntu's GDAL/PROJ/GEOS, Java, maxent.jar 3.4.3 and the exact R package versions in [renv.lock](renv.lock). It is built only by GitHub Actions; after a push to `batch-automation`, `.github/workflows/image.yaml` tests it and pushes it to `northamerica-northeast2-docker.pkg.dev/hip-computer-400213/sdm/sdm:<commit sha>` (one-time GCP setup: [docs/gcp_image_push_setup.md](docs/gcp_image_push_setup.md)). Inside the image the code is in `/opt/hsm` and the pipeline is run as locally, with data and output folders passed in, e.g.

```sh
docker run --rm -v /data:/data -v /out:/out -e SDM_DATA_DIR=/data -e SDM_OUTPUT_DIR=/out -e SDM_JAVA_HEAP=16g \
  <image> Rscript run_pipeline.R --species-list=config/species_lists/dev.txt --index=0
```

Package versions are pinned in `renv.lock`, a snapshot of the local library (renv is not activated in this repo; local R works as usual). `Rscript tools/check_lockfile.R` shows local packages that differ from it; `Rscript tools/snapshot_lockfile.R` updates it (deliberately, then run the tests and log the change in docs/CHANGELOG.md).

### Future work
- **Sampling bias correction (target-group background).** Not part of the 2026 update. Background points are currently sampled uniformly within the study area, and sampling bias is handled only by thinning. A future phase could weight background sampling by observer effort, using the GBIF records of all species in the same taxonomic group (e.g. all birds, all vascular plants), so that background points carry the same spatial bias as the presences (<a href="https://esajournals.onlinelibrary.wiley.com/doi/10.1890/07-2153.1" target="_blank">Phillips et al., 2009</a>). Rough scope: a GBIF effort download (grid-cell counts per group), one effort layer per group on the predictor grid, a rule for species without a taxonomic group, a weighted sampling option, and a seeded comparison against uniform background. AUC and omission rate depend on the background, so the comparison needs an independent check (e.g. agreement with range maps or spatially blocked validation). Estimated 1–1.5 weeks including ~40 h of model runs on a laptop.
