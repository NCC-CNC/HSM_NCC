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

## Rerun with per-step seeding (2026-11-27 to 29)

The same 2 species were rerun with seeds 2026 and 3026, using per-step seeding (`SDM_SEED`), float64 temp files and rm grid `c(0.5, 1, 2)`. Within a species and seed, A and B now share the same thinned points, predictor set and CV folds, so only the background sampling differs. The runner copy is like the one above. Outputs are in `C:/HSM_dev_outputs/bg_ab2/runs/` with metrics in `C:/HSM_dev_outputs/bg_ab2/summary.csv` (not committed). *Mus musculus* B with seed 3026 was rerun once after a failed attempt; there are no memory errors in the final logs.

| | Seed | Background used (main) | Model | AUC | OR10 | Threshold | Presence cells | Mean uncert. | r A vs B | r between seeds (same method) | Runtime (min) | Peak mem. (GB) |
|---|---|---:|---|---|---|---|---:|---|---|---|---|---|
| *Lepus europaeus* A | 2026 | 17,614 | Q rm2 | 0.859 | 0.239 | 0.359 | 25,217 | 7.2 | 0.999 | 0.985 | 35 | 3.0 |
| *Lepus europaeus* B | 2026 | 49,141 | Q rm2 | 0.860 | 0.214 | 0.354 | 24,961 | 4.5 | | 0.974 | 67 | 3.6 |
| *Lepus europaeus* A | 3026 | 17,361 | Q rm1 | 0.816 | 0.221 | 0.262 | 26,805 | 7.4 | 0.996 | 0.985 | 31 | 2.9 |
| *Lepus europaeus* B | 3026 | 49,141 | Q rm0.5 | 0.810 | 0.246 | 0.206 | 28,647 | 4.1 | | 0.974 | 67 | 3.6 |
| *Mus musculus* A | 2026 | 4,602 | H rm1 | 0.898 | 0.186 | 0.230 | 716,087 | 12.4 | 0.942 | 0.668 | 435 | 48.1 |
| *Mus musculus* B | 2026 | 11,584 | H rm2 | 0.884 | 0.175 | 0.243 | 1,080,702 | 10.0 | | 0.759 | 420 | 48.6 |
| *Mus musculus* A | 3026 | 4,577 | Q rm2 | 0.814 | 0.146 | 0.175 | 2,508,703 | 13.4 | 0.994 | 0.668 | 391 | 47.8 |
| *Mus musculus* B | 3026 | 11,584 | Q rm2 | 0.814 | 0.135 | 0.172 | 2,421,870 | 10.6 | | 0.759 | 182 | 50.3 |

Under A, the refits also used ~36–40% of the intended count (*Lepus europaeus* 17,351–17,721; *Mus musculus* 4,453–4,576). ENMeval used 88 of the 200 thinned *Mus musculus* points (the rest had NA predictors), under both A and B.

### Findings from the rerun

1. **The seed matters more than A vs B.** The A vs B map correlation is 0.94–0.999. Between seeds with the same method, it is 0.97–0.99 for *Lepus europaeus* and only **0.67–0.76** for *Mus musculus*. *Mus musculus* selects H with seed 2026 and Q with seed 3026, and its predicted area changes 2–3× between seeds.
2. **B mostly acts like A with ~2.5–2.8× more background points.** It always used the full intended count, and mean uncertainty was 19–44% lower in all 4 pairs. The background count experiment (background_count.md) shows the same effect from count alone.
3. **The OR10 label change in the first run did not repeat.** All 4 *Lepus europaeus* runs have OR10 between 0.21 and 0.25. A and B change OR10 by up to ±0.03 in either direction, which is about the same as the seed-to-seed change.
4. **Model selection changed between A and B in 2 of 4 pairs**, both near-tied rm choices: *Lepus europaeus* seed 3026 (rm1 → rm0.5) and *Mus musculus* seed 2026 (rm1 → rm2). The *Mus musculus* rm change raised the presence area by 51%. In the other 2 pairs, the model was the same and the maps correlated 0.994–0.999.
5. **Runtime**: B more than doubled ENMevaluate time for *Lepus europaeus* (small study area, 2.8× the points). For *Mus musculus*, runtime was the same or lower (predictor preparation and prediction dominate). Peak memory is driven by the study area (~3.5 GB vs ~50 GB), not by the method.

## Decision needed

**Decided 2026-12-01: option 2, `study_area`, with a fixed 25,000 points.** It is now the pipeline default; see docs/CHANGELOG.md. The options below are kept for the record.

Options considered:
1. Keep A (bbox), as in 2024. The count that models get is ~40% of the section 5 rule, varying by study-area shape.
2. Switch the default to B (study_area): the count setting means what it says, uncertainty is lower, and maps are very similar to A (differences smaller than seed-to-seed). Results and quality labels would change for some species, and runtime goes up for small study areas.
3. Run B on more species and seeds first, possibly together with the KDE-weighting question.

The rerun supports option 2. Choose it together with the background count (background_count.md), because under A any count setting is cut unpredictably.
