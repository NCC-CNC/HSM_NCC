# Finding 2 timing test: fitting vs predicting in ENMevaluate (2026-12-07/08)

Question (from [profiling_step3.md](profiling_step3.md), finding 2): is most of ENMevaluate's time for large
species spent predicting models over the study area rather than fitting them? If so, can the pipeline fit on
point values only and predict just the selected model, with identical outputs?

Species: Vireo philadelphicus (4.8 million valid cells, 239 thinned points, 155 used by the model, random
5-fold, 15 settings: Q/H/LQ/LQP/QPT × rm 0.5/1/2), seed 2026, 25,000 background points, laptop (R 4.6.2,
ENMeval 2.0.6, maxent.jar 3.4.3). Scripts (outside the repo): `C:/HSM_dev_outputs/finding2/harness/`. A copy
of the pipeline ran sections 0–7 and saved the model inputs; the tests then reused them.

## What ENMevaluate does with the raster

Reading ENMeval 2.0.6's source:
- It predicts **every** candidate model over the whole study area **twice**: a cloglog map for
  `eval.predictions()` and a raw map for AICc. The pipeline uses only the selected model's cloglog map and
  never uses AICc. For the main model that is 30 full-extent predictions to get 1 map.
- With `doClamp = TRUE` it clamps the predictor rasters itself (`clamp.vars()`, to the min/max of the
  occurrence and background values) and then predicts with MaxEnt's own clamping switched off.
- Before fitting it drops occurrences that share a raster cell (first kept), then occurrences with any NA
  predictor.

## Timings

| Run | Raster (current pipeline) | Point values + 1 prediction | |
|---|---|---|---|
| Main model (15 settings) | 126.6 min (step 3 run) | 23.6 min fitting + 2.7 min clamp and predict = **26.3 min** | **4.8× faster** |
| One uncertainty refit (L, rm 1, block) | 3.8 min | 0.2 min fitting + 2.5 min clamp and predict = **2.7 min** | 1.4× faster |
| Process memory peak | 26–31 GB (step 3 run) | 14–16 GB | about half |

Estimated effect on a whole run (not yet measured): Vireo philadelphicus 2.4 h → about 40 min; Salix arctica
11.9 h → roughly 3 h (its main model was 616 min; the same ratio gives about 130 min). Step 5.5 measures this.

## Identical outputs

Checked cell by cell with the same saved inputs:

| Comparison | Result |
|---|---|
| Points and folds used (point values vs raster) | identical |
| Evaluation statistics of all settings (AUC, OR, CBI) | identical |
| Selected model (Q, rm 2), AUC, OR, variable importance (vs step 3 run) | identical (AUC/OR differ by < 1e-15) |
| Model coefficients (lambdas file) | identical |
| Main model map vs the step 3 map (4.8 million cells) | **identical** (0 cells differ, same NA mask) |
| Refit map: raster vs point values | **identical** |

The first attempt differed in 102 of 4.8 million cells (up to 0.019) because it predicted with MaxEnt's
built-in clamping. MaxEnt clamps features, while ENMeval clamps the raw predictors, so cells outside the
training range differed. Reproducing ENMeval's clamping exactly makes the maps identical:
1. Reference values: the occurrence values after same-cell duplicates are dropped but **before** NA rows are
   dropped (ENMeval's min/max ignore NA values, so partial-NA rows still count), plus the background values.
2. `ENMeval::clamp.vars(envs, ref, left = names(envs), right = names(envs))`.
3. Predict with `ENMeval::enm.maxent.jar@predict(model, clamped, list(pred.type = "cloglog", doClamp = FALSE))`.

MaxEnt prediction itself is repeatable: the same model predicted 3 times, and on a cropped area, gave
identical values.

## What changes in the pipeline (roadmap 5.1)

- ENMevaluate gets occurrence and background tables with predictor values (built as above) and no raster.
- AICc columns in ENMeval's results are then computed from background values instead of the map. The pipeline
  does not use or write AICc, so no output changes.
- The selected model (and each refit) is clamped and predicted once with the code above.
- `run_metadata.json` keeps `occurrence_points_model` from the filtered table.
- The smoke test must pass unchanged against the existing reference.
