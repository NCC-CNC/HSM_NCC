# Step 5: before/after profiles (2026-12-08)

Same setup as [profiling_step3.md](profiling_step3.md): full normal-mode runs on the Windows laptop (R 4.6.2,
64 GB RAM), one species at a time, seed 2026, 25,000 background points, rm `c(0.5, 1, 2)`, 3 refits, 64 GB
Java heap. Code: commit 0650322 (roadmap 5.1–5.3). Profiles: `C:/HSM_dev_outputs/step5_profile/Profiling/`.
No `OutOfMemoryError`, `OpenBLAS error` or `Model_errors` file.

**Outputs are identical to the step 3 run for all three species:** the 6 rasters (including uncertainty,
despite the terra CV), variable importance, results row, RDS prediction and run metadata.

## Totals

| | Lepus europaeus | Vireo philadelphicus | Salix arctica |
|---|---|---|---|
| Valid cells | 150,142 | 4,824,838 | 20,729,833 |
| Run time, step 3 → step 5 | 22.3 → 31.5 min (see below) | 143.7 → **33.6 min** | 711.7 → **90.3 min** (11.9 h → 1.5 h) |
| Process memory peak | 3.3 → 3.2 GB | 31 → **20 GB** | 53 → **51.5 GB** |
| Raster temp files | 0 | 1.5 GB → 0.2 GB | 12 GB (unchanged) |

**Lepus timing is laptop noise, not the code.** Lepus barely benefits from 5.1 (small study area; fitting
dominates). Back-to-back runs on the same afternoon: step 4 code (bce92c7) 34.8 min, current code 32.2 min,
with identical outputs. The step 3 run (22.3 min) was simply on a faster machine state. Laptop timings of the
same MaxEnt fits vary by 25–50%; compare sections within one batch of runs, not across days.

## Time per section (minutes, step 3 → step 5)

| Section | Lepus | Vireo | Salix arctica |
|---|---|---|---|
| 0–3 Setup, occurrences, study area | 0.2 → 0.2 | 0.3 → 0.3 | 0.4 → 0.3 |
| 4.1–4.7 Predictors | 0.35 → 0.34 | 2.4 → 2.5 | 22.9 → 19.6 (fPAR 10.3 → 8.3) |
| **8 Main model** | 20.1 → 29.4 (noise, see above) | **126.6 → 21.2** | **616.1 → 28.2** |
| 9 Prediction of the selected model | 0.01 → 0.16 | 0.02 → 1.7 | 0.06 → 8.6 |
| 10 Uncertainty: 3 refits | 1.4 → 1.3 | 9.6 → 6.1 | 53.1 → 28.4 |
| 10.3 Uncertainty CV | 0.1 → 0.01 | 2.8 → 0.04 | 13.9 → 0.2 |
| 11–12 Projection, threshold, writing | 0.15 → 0.1 | 2.0 → 1.8 | 5.2 → 5.0 |

Section 9 is now longer because the one prediction that ENMevaluate used to make inside section 8 now
happens there (plus clamping the layers, as ENMeval does).

## Where time and memory go now (Salix arctica, the largest species tested)

- **Time:** main model 28 min (31%), the selected-model prediction and 3 refits 37 min (41%; each refit is
  ~0.5 min fitting and ~8.5 min clamping and predicting 20.7 million cells), predictors 20 min (22%).
- **Memory:** the process peak (51.5 GB) is now in sections 9–10. R peaks at ~42 GB there: clamping the full
  predictor stack and predicting with MaxEnt over all cells. The collinearity check (37 GB R peak) is no
  longer the largest, so computing it in blocks (5.4) would not lower the peak. Java used ≤ 8 GB.
- **Disk:** 12 GB raster temp files, from the predictor steps.

## Consequences for Batch (step 8)

- Memory still grows with study-area cells and the largest species tested needs ~52 GB. Species with larger
  ranges than Salix arctica may need more, so a 128 GB machine (`e2-highmem-16`) stays the safe size for
  large ranges; small ranges (Lepus) need ~4 GB. Sizing machines by study-area cells would save money.
- Plan ≥ 15 GB free local disk for raster temp files per task, on top of the predictors.
- 5.4 deferred: only worth doing together with lowering the prediction peak (e.g. predicting in blocks),
  and only if a machine smaller than 64 GB is wanted for large species.
