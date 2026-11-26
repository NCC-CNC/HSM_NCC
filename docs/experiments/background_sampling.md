# Background sampling: bounding box (A) vs study area (B)

Experiment for the **Background sampling** open methods question in CLAUDE.md. Run 2026-11-25/26 on the `batch-automation` branch.

## Question

The pipeline samples background points uniformly over the bounding box of the KDE density raster (option A). Points that fall outside the study-area polygon have NA predictors, and ENMeval drops them. So the number of points actually used is smaller than the count set in section 5, and the shortfall depends on the shape of the study area. Option B samples uniformly only from cells where every predictor has a value, so the full intended count is used.

## Setup

- **Setting**: `SDM_BG_METHOD` = `bbox` (A, default) or `study_area` (B). It applies to the main model (section 7.3) and to the 3 uncertainty refits (section 10.2). Both options sample uniformly and without replacement. Neither uses the KDE values as weights; that is a separate open question.
- **Default unchanged**: with `bbox`, every Lepus europaeus output (6 rasters, variable importance, AUC/OR) is identical to the earlier seeded run in `C:/HSM_dev_outputs/rm_test/proposed_rm_0.5_1_2`.
- **Code and environment**: pipeline at this commit, R 4.6.2, ENMeval 2.0.6, maxent.jar 3.4.3, rm grid `c(0.5, 1, 2)`, `set.seed(2026)` at the start of each species. Runs were sequential on one Windows laptop (64 GB RAM).
- **Species** (non-sensitive, IUCN LC, no range map, MCP study area):
  - *Lepus europaeus*: 38 thinned points, small study area in southern Ontario, random 5-fold CV, features L/Q/H/LQ/QH.
  - *Mus musculus*: 200 thinned points, very large and irregular study area across southern Canada, including large lakes and coastline. Random 5-fold CV, features Q/H/LQ/LQP/QPT.
- **Runner**: a temporary copy of the pipeline that changes only `output_dir`, `species_to_run` and the seed, and writes one extra per-species CSV (background counts, ENMevaluate time, selected model, threshold). It is not committed.
- **Outputs**: `C:/HSM_dev_outputs/bg_A/`, `C:/HSM_dev_outputs/bg_B/`. Comparison PNGs and `summary.csv` are in `C:/HSM_dev_outputs/bg_comparison/`. These are not committed.

## Summary

| | *Lepus europaeus* A | *Lepus europaeus* B | *Mus musculus* A | *Mus musculus* B |
|---|---:|---:|---:|---:|
| Background points intended | 49,141 | 49,141 | 11,584 | 11,584 |
| Background points used (main model) | **17,487 (36%)** | 49,141 (100%) | **4,475 (39%)** | 11,584 (100%) |
| Background points used (3 refits) | 17,440 / 17,461 / 17,405 | 49,141 ×3 | 4,546 / 4,536 / 4,434 | 11,584 ×3 |
| Total runtime | 19.4 min | 32.1 min | 3.02 h | 2.96 h |
| ENMevaluate (main model) | 13.0 min | 26.6 min | 99.4 min | 108.9 min |
| Selected model (fc, rm) | L, 1 | L, 2 | LQ, 1 | LQ, 2 |
| AUC (validation) | 0.838 | 0.831 | 0.847 | 0.847 |
| OR10 | 0.204 | **0.311** | 0.157 | 0.125 |
| Quality label | informative, no issues | **some concern (OR 0.25–0.5)** | informative, no issues | informative, no issues |
| Binary threshold | 0.2767 | 0.3463 | 0.1169 | 0.1402 |
| Presence cells (1 km Albers binary) | 24,979 | 23,936 (−4.2%) | 2,088,748 | 1,947,392 (−6.8%) |
| Mean uncertainty (CV, %) | 7.25 | 4.71 | 14.86 | 8.62 |
| Correlation A vs B, continuous | 0.992 | | 0.988 | |
| Mean abs. difference A vs B | 0.029 | | 0.020 | |

The correlation is Pearson's r between the continuous Albers maps, over all cells with values in both (96,147 cells for *Lepus europaeus*, 5,432,714 for *Mus musculus*). The A and B grids match exactly.

### Top 5 variables (permutation importance, %)

| | A (bbox) | B (study_area) |
|---|---|---|
| *Lepus europaeus* | bio_15 (24.7), fPAR min. productivity b2 (23.6), bio_8 (17.4), Cropland (13.8), VRM (7.3) | bio_15 (26.3), fPAR min. productivity b2 (23.6), Cropland (17.9), bio_8 (14.2), VRM (5.8) |
| *Mus musculus* | bio_1\* (33.3), bio_2 (23.7), Grassland (19.4), bio_8 (4.8), bio_17 (3.9) | bio_2 (34.0), bio_1\* (33.0), Grassland (11.7), Roughness (7.5), bio_8 (6.2) |

\* The output labels this layer "Precipitation of Coldest Quarter". It is actually bio_1 (Annual Mean Temperature), because of the known BIOCLIM labelling bug (Known issues in CLAUDE.md). Other BIOCLIM layers keep their WorldClim file names (`wc2.1_30s_bio_N`).

Side-by-side continuous maps (same 0–1 scale, no occurrence points):
- `C:/HSM_dev_outputs/bg_comparison/Lepus_europaeus_continuous_A_vs_B.png`
- `C:/HSM_dev_outputs/bg_comparison/Mus_musculus_continuous_A_vs_B.png`

## Findings

1. **Option A uses only about 36–39% of the intended background points** for both species. The rest fall in the bounding box but outside the study area: lakes, ocean, and the corners of a buffered MCP. So the section 5 proportions (40%, 20%, 5%, 0.1% of study-area cells) are not what the models actually get, and the shortfall varies with the shape of each study area.
2. **The maps are very similar.** Correlation is 0.99 for both species, with a mean absolute difference of 0.02–0.03 on the 0–1 scale. The top variables are the same, with small changes in order.
3. **Option B selected a higher regularization (rm 2 instead of 1) for both species**, with the same feature class. The binary threshold went up and the predicted presence area shrank by 4–7%.
4. **Uncertainty is lower with B** (mean CV down 35% for *Lepus europaeus* and 42% for *Mus musculus*). With more background points, the 3 refits vary less.
5. **The effect on OR10 is mixed.** For *Lepus europaeus*, OR10 rose from 0.204 to 0.311, which moves its quality label to "some concern". For *Mus musculus*, it fell from 0.157 to 0.125. AUC barely changed.
6. **Runtime**: ENMevaluate time roughly doubled for *Lepus europaeus*, which has many points relative to its small area. For *Mus musculus*, total runtime was about the same, because predictor preparation dominates for a national-scale study area.

## Caveats

- This is 2 species and one seed. OR10 for *Lepus europaeus* rests on 38 points over 5 folds, so one or two points can move it across the 0.25 label boundary. The earlier unseeded run of option A gave OR10 0.232, compared with 0.204 here.
- Neither option uses the KDE bias weights. The other half of the open question, whether `bg_bias` should be weighted by `obs_density`, is untouched.
- Option B changes the effective number of background points, not only where they are. Some of the differences may come from the count rather than the location.
- Runtimes are single runs on a laptop.
- **"Same seed" was not strictly the same random draws** (found later, 2026-11-26). These runs used one `set.seed(2026)` per species. raster's temp-file names use `sample()`, and the collinearity step picks variables at random, so A and B may also have differed in their predictor sets and CV folds, not only in background sampling. The pipeline now re-seeds before each random step (`SDM_SEED`). The A vs B differences above should be read with that in mind; the background count experiment uses the new seeding.

## Decision needed

This doc doesn't change the default (`bbox`). Options:
1. Keep A (bbox), as in 2024.
2. Switch the default to B (study_area): full intended counts, lower uncertainty, similar maps. Results and quality labels would change for some species, and runtime goes up for small study areas.
3. Run B on more species and seeds first, possibly together with the KDE-weighting question.
