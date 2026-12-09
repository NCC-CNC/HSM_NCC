# Step 3: where time and memory go (2026-12-05)

Full pipeline runs (normal mode, not test mode) on the Windows laptop (R 4.6.2, 64 GB RAM), one species at a
time, seed 2026, 25,000 background points, rm grid `c(0.5, 1, 2)`, 3 uncertainty refits, 64 GB Java heap.
Profiles: `C:/HSM_dev_outputs/step3_profile/Profiling/` (`Rscript profile_summary.R` with
`SDM_OUTPUT_DIR` set to that folder). Lepus europaeus outputs were identical to the step 2 run, so profiling
does not change results. No `OutOfMemoryError` or `OpenBLAS error` in any log.

## The three species

| | Lepus europaeus | Vireo philadelphicus | Salix arctica |
|---|---|---|---|
| Study area | MCP + 100 km | MCP + 100 km | MCP + 100 km |
| Valid predictor cells (~1 km) | 150,142 | 4,824,838 | 20,729,833 |
| Thinned points / used by the model | 38 / 38 | 239 / 155 | 233 / 210 |
| Feature classes × rm values | 5 × 3 (L … QH), random 5-fold | 5 × 3 (Q … QPT), random 5-fold | 5 × 3 (Q … QPT), random 5-fold |
| **Total run time** | **22 min** | **2.4 h** | **11.9 h** (2024 VM run: 27.9 h) |
| Highest process memory | 3.3 GB | 31 GB | **53 GB** |
| Raster temp files on disk | 0 | 1.5 GB | 12 GB |

## Time per section (minutes, share of total)

| Section | Lepus | Vireo | Salix arctica |
|---|---|---|---|
| 0–3 Setup, occurrences, study area | 0.2 (1%) | 0.3 (0.2%) | 0.4 (0.05%) |
| 4.1–4.7 Predictors | 0.35 (1.6%) | 2.4 (1.7%) | **22.9 (3.2%)** — fPAR 10.3, topography 7.2, BIOCLIM 3.4 |
| 5–7 Background | 0.02 | 0.03 | 0.1 |
| **8 Main model (ENMevaluate)** | **20.1 (90%)** | **126.6 (88%)** | **616.1 (87%)** |
| 9 Predictions | 0.01 | 0.02 | 0.06 |
| 10 Uncertainty: 3 refits | 1.4 (6%) | 9.6 (6.7%) | 53.1 (7.5%) |
| 10.3 Uncertainty CV | 0.1 | 2.8 (1.9%) | 13.9 (2.0%) |
| 11–12 Projection, threshold, writing | 0.15 | 2.0 (1.4%) | 5.2 (0.7%) |

## Findings

1. **MaxEnt (sections 8 and 10) is 94–96% of the run time for every species.** Predictor preparation is under
   4% even for the largest study area, so faster raster reading/cropping (the original step 5 plan) cannot
   save much: at most ~20 min of 12 h for Salix arctica.

2. **For large species, the time grows with study-area size, not with the number of points.** Each
   uncertainty refit is one model (`fc = "L"`, `rm = 1`, 4 block folds + full model) with the same 25,000
   background points, yet it took 0.5 min (150 thousand cells), 3.2 min (4.8 million) and 17.5 min
   (20.7 million). Fitting with a fixed number of points should not depend on the raster size, so most of
   that time is very likely ENMeval **predicting each model over every cell of the study area**. In the
   main model ENMeval does this for all 15 candidate models, but the pipeline uses only the best one.
   Vireo and Salix arctica have the same grid and similar point counts; their main-model times differ
   4.9×, close to their 4.3× difference in cells. *Hypothesis, to confirm with a timing test in step 5.*
   For a small study area (Lepus) the fitting itself dominates (about 90 MaxEnt fits).

3. **Memory is set by study-area size, and the largest species come close to 64 GB.** Salix arctica peaked at
   53 GB for the whole process (R + Java). Most of it is R, not Java: R's own objects peaked at 49 GB
   during ENMevaluate (the stack of 15 full-extent predictions) and at 37 GB during the collinearity check
   (correlations over all 20.7 million cells). The Java heap in use was 7–20 GB at section ends. Species
   with even larger ranges (e.g. Lagopus lagopus, Sterna paradisaea) may need more than 64 GB, so the
   128 GB `e2-highmem-16` remains the safe size for them; a species like Lepus needs ~4 GB.

4. **Disk:** raster wrote up to 12 GB of temp files (Salix arctica, from the fPAR step on). Batch VMs need
   that much free local disk on top of the predictors.

5. **Uncertainty CV** (`raster::cv` over the 3 refit predictions) takes 14 min for Salix arctica, about the
   same as one refit.

## Candidates for step 5 (none changes the methods; each must pass the smoke test unchanged)

These are roadmap items 5.1–5.5 in CLAUDE.md.

| Candidate | Expected gain | Notes |
|---|---|---|
| Fit and evaluate the 15 candidate models without predicting each over the study area (ENMeval with point values only), then predict only the selected model | Largest: possibly most of section 8 for large species, plus R memory | Must keep exactly what ENMeval does now with the raster (drops points with NA predictors and same-cell duplicates; same partitions), so outputs stay identical. Confirm finding 2 first with a timing test. |
| Faster CV and projection (terra instead of raster) | ~15–20 min for the largest species | raster → terra needs your separate approval. |
| Read fPAR once instead of three times (bands 1–3 from the same files), crop before averaging | ~10 min for the largest species | Small; only matters for large areas. |
| Lower the collinearity memory peak (correlations on a sample of cells would change results — not allowed; compute in blocks instead) | Memory, not time | Only if the 37 GB peak is a problem for the chosen machine. |

Running MaxEnt in parallel within a species and shrinking the tuning grid are out of scope: the first is
against the sequential rule in CLAUDE.md, the second changes methods.
