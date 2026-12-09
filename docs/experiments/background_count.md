# Background point count: sensitivity test

Experiment for the **Background point count** open methods question in CLAUDE.md. Run 2026-11-26 to 2026-11-29 on the `batch-automation` branch. It doesn't change the default, which is still the section 5 rule.

## Question

With `SDM_BG_METHOD=study_area`, the section 5 proportions are used as written (40% / 20% / 5% / 0.1% of study-area cells). That can mean up to ~200,000 background points for a study area just under 1M cells, but only ~3,000 for a study area just over 2M cells. How many background points does a model need before the selected model, the metrics and the maps stop changing, and what does each count cost in runtime and memory?

## Setup

- **Setting**: `SDM_BG_COUNT` = `rule` (default, section 5) or a positive whole number. It is capped at the number of valid cells and applies to the main model and the 3 uncertainty refits.
- **Counts**: 5,000, 10,000, 20,000, 50,000 and the rule. **Seeds**: `SDM_SEED` 2026 and 3026, using per-step seeding, so within a species and seed only the background count differs. 40 runs in total.
- **Everything else as in the pipeline**: `SDM_BG_METHOD=study_area`, rm grid `c(0.5, 1, 2)`, the normal feature classes and partitions for each point band, 3 uncertainty refits, and float64 raster temp files.
- **Code and environment**: R 4.6.2, ENMeval 2.0.6, maxent.jar 3.4.3. One run at a time on a Windows laptop with 64 GB RAM and a 64 GB Java heap. No `OutOfMemoryError` or `OpenBLAS error` appears in any final run log. One run (*Mustela nivalis* 50,000, seed 2026) first hit Java out-of-memory errors when the laptop ran out of virtual memory; it was rerun from scratch, and the failed attempt was set aside.
- **Runner**: a temporary copy of the pipeline. It caches sections 1–6 once per species, then runs sections 7–12 for each count and seed, writing one extra CSV per run. It is not committed. A copy is in `C:/HSM_dev_outputs/bg_count/harness/`.
- **Species**: all non-sensitive. Each has no ECCC range map and no SAR or COSEWIC listing in the species table, so the study area is the MCP. There is one species per section 5 size class.

| Species | Study area (cells) | Size class | Rule count | Thinned points | Points used by ENMeval | Partitions / features |
|---|---:|---|---:|---:|---:|---|
| *Lomatium brandegeei* | 63,061 | < 100k (40%) | 25,224 | 18 | 18 | jackknife; L, Q, H, LQ, QH |
| *Lepus europaeus* | 245,706 | 100k–1M (20%) | 49,141 | 38 | 38 | random 5-fold; L, Q, H, LQ, QH |
| *Peromyscus leucopus* | 1,494,295 | 1M–2M (5%) | 74,715 | 59 | **35** | random 5-fold; L, Q, H, LQ, QH |
| *Mustela nivalis* | 2,984,439 | > 2M (0.1%) | 2,984 | 23 | 23 | jackknife; L, Q, H, LQ, QH |

The first <100k species, *Hydrophyllum appendiculatum*, dropped from 11 thinned points to 2 after NA removal and was skipped. *Lomatium brandegeei* was the first species on a screened list (≥ 15 thinned points, < 100k cells) whose cached preparation passed.

- **Map metrics**: computed on the Albers outputs (`Results_for_calculations/`). Correlation is Pearson's r between continuous maps, over all cells with values in both, compared with the run that used the most background points for the same species and seed. Binary agreement is the share of cells with the same 0/1 class. Presence cells count the 1 km Albers cells equal to 1. Mean uncertainty is the mean of the CV layer (%).
- **Outputs** (not committed): runs in `C:/HSM_dev_outputs/bg_count/runs/`, all metrics in `C:/HSM_dev_outputs/bg_count/summary.csv`, and plots in `C:/HSM_dev_outputs/bg_count/plots/`: `auc`, `or10`, `threshold`, `binary_cells`, `mean_uncert`, `cor_largest`, `run_minutes` and `peak_mem_gb`, each with one panel per species and one line per seed.

## Results

Each cell shows seed 2026 / seed 3026. "r vs largest" is the correlation with the continuous map from the largest count for the same seed: 50,000 for most species, and the rule (74,715) for *Peromyscus leucopus*.

### *Lomatium brandegeei* (63,061 cells, 18 points, jackknife)

| Count | Model | AUC | OR10 | Threshold | Presence cells | Mean uncert. | r vs largest | r between seeds | Runtime (min) |
|---|---|---|---|---|---|---|---|---|---|
| 5,000 | QH rm1 / **L rm0.5** | 0.979 / 0.908 | 0.111 / 0.111 | 0.360 / 0.367 | 1,651 / 7,745 | 8.6 / 12.9 | 0.997 / **0.547** | **0.55** | 9.5 / 9.4 |
| 10,000 | QH rm1 / **L rm0.5** | 0.977 / 0.907 | 0.111 / 0.111 | 0.320 / 0.354 | 1,888 / 7,964 | 11.6 / 5.4 | 0.999 / **0.549** | **0.56** | 16.2 / 16.4 |
| 20,000 | QH rm1 / **L rm0.5** | 0.978 / 0.905 | 0.111 / 0.111 | 0.321 / 0.365 | 1,866 / 7,818 | 7.8 / 3.8 | 0.999 / **0.550** | **0.56** | 30.1 / 28.9 |
| rule (25,224) | QH rm1 / QH rm1 | 0.978 / 0.980 | 0.111 / 0.111 | 0.316 / 0.316 | 1,872 / 1,762 | 3.2 / 4.1 | 1.000 / 0.999 | 0.998 | 36.1 / 36.7 |
| 50,000 | QH rm1 / QH rm1 | 0.978 / 0.978 | 0.111 / 0.111 | 0.305 / 0.299 | 1,923 / 1,947 | 2.0 / 1.3 | — | 1.000 | 66.5 / 65.8 |

### *Lepus europaeus* (245,706 cells, 38 points, 5-fold)

| Count | Model | AUC | OR10 | Threshold | Presence cells | Mean uncert. | r vs largest | r between seeds | Runtime (min) |
|---|---|---|---|---|---|---|---|---|---|
| 5,000 | Q rm2 / Q rm0.5 | 0.861 / 0.816 | 0.239 / 0.221 | 0.375 / 0.212 | 24,492 / 27,746 | 15.2 / 13.4 | 0.997 / 0.993 | 0.965 | 5.7 / 5.6 |
| 10,000 | Q rm2 / Q rm1 | 0.857 / 0.819 | 0.264 / 0.221 | 0.367 / 0.265 | 25,021 / 26,481 | 11.9 / 8.6 | 0.999 / 0.995 | 0.978 | 9.6 / 9.0 |
| 20,000 | Q rm2 / Q rm0.5 | 0.860 / 0.808 | 0.264 / 0.246 | 0.355 / 0.204 | 25,256 / 28,954 | 5.8 / 6.1 | 1.000 / 1.000 | 0.973 | 15.9 / 15.7 |
| rule (49,141) | Q rm2 / Q rm0.5 | 0.860 / 0.810 | 0.214 / 0.246 | 0.354 / 0.206 | 24,961 / 28,647 | 4.5 / 4.1 | 1.000 / 1.000 | 0.974 | 35.2 / 34.8 |
| 50,000 | Q rm2 / Q rm0.5 | 0.860 / 0.810 | 0.239 / 0.246 | 0.354 / 0.208 | 24,970 / 28,482 | 4.4 / 4.0 | — | 0.974 | 35.7 / 35.5 |

### *Peromyscus leucopus* (1,494,295 cells, 35 of 59 points used, 5-fold)

| Count | Model | AUC | OR10 | Threshold | Presence cells | Mean uncert. | r vs largest | r between seeds | Runtime (min) |
|---|---|---|---|---|---|---|---|---|---|
| 5,000 | H rm2 / H rm2 | 0.872 / 0.859 | 0.143 / 0.114 | 0.252 / 0.244 | 213,194 / 218,496 | 12.9 / 11.2 | 0.997 / **0.889** | 0.997 | 14.4 / 14.6 |
| 10,000 | H rm2 / H rm2 | 0.873 / 0.861 | 0.143 / 0.114 | 0.249 / 0.227 | 212,258 / 227,735 | 10.7 / 7.1 | 0.998 / **0.889** | 0.998 | 18.9 / 18.9 |
| 20,000 | H rm2 / Q rm1 | 0.871 / 0.860 | 0.171 / 0.114 | 0.250 / 0.144 | 210,642 / 230,029 | 6.1 / 7.5 | 1.000 / 0.993 | 0.901 | 27.8 / 28.3 |
| 50,000 | H rm2 / Q rm0.5 | 0.872 / 0.868 | 0.171 / 0.114 | 0.224 / 0.096 | 229,558 / 252,535 | 3.8 / 4.2 | 1.000 / 1.000 | 0.887 | 53.7 / 54.7 |
| rule (74,715) | H rm2 / Q rm0.5 | 0.871 / 0.869 | 0.171 / 0.114 | 0.222 / 0.096 | 232,216 / 252,941 | 3.6 / 4.0 | — | 0.889 | 75.1 / 75.8 |

### *Mustela nivalis* (2,984,439 cells, 23 points, jackknife)

| Count | Model | AUC | OR10 | Threshold | Presence cells | Mean uncert. | r vs largest | r between seeds | Runtime (min) |
|---|---|---|---|---|---|---|---|---|---|
| rule (2,984) | LQ rm0.5 (both) | 0.729 / 0.733 | 0.217 / 0.217 | 0.054 / 0.038 | 918,022 / 1,002,231 | 9.3 / 7.5 | 0.992 / 0.991 | 0.985 | 69 / 88 |
| 5,000 | LQ rm0.5 (both) | 0.730 / 0.736 | 0.217 / 0.217 | 0.042 / 0.035 | 960,210 / 990,299 | 7.2 / 5.7 | 0.994 / 0.996 | 0.988 | 51 / 98 |
| 10,000 | LQ rm0.5 (both) | 0.731 / 0.734 | 0.217 / 0.217 | 0.050 / 0.045 | 946,219 / 929,711 | 5.6 / 6.1 | 0.997 / 0.997 | 0.994 | 72 / 148 |
| 20,000 | LQ rm0.5 (both) | 0.733 / 0.734 | 0.217 / 0.217 | 0.043 / 0.040 | 960,387 / 977,525 | 5.4 / 4.4 | 0.999 / 0.999 | 0.998 | 114 / 232 |
| 50,000 | LQ rm0.5 (both) | 0.732 / 0.732 | 0.217 / 0.217 | 0.037 / 0.034 | 991,833 / 1,009,473 | 3.1 / 2.2 | — | 0.999 | 512 / 506 |

### Peak memory

Peak memory hardly changes with the count. It depends on the study area: *Lomatium brandegeei* 2.1–3.5 GB, *Lepus europaeus* 2.9–4.7 GB, *Peromyscus leucopus* 10.6–11.8 GB, *Mustela nivalis* 30–35 GB. For comparison, *Mus musculus* in the A/B rerun peaked at 48–50 GB (see background_sampling.md).

## Findings

1. **At low counts, the selected model can change.** In 2 of the 4 species, one seed selected a different model at low counts than at high counts:
   - *Lomatium brandegeei*, seed 3026: L rm0.5 at 5k–20k, then QH rm1 from the rule (25k) upward. The low-count maps correlate only 0.55 with the 50k map, and the predicted area is four times larger.
   - *Peromyscus leucopus*, seed 3026: H rm2 at 5k–10k, Q rm1 at 20k, then Q rm0.5 from 50k. The map correlation at 5k–10k is 0.89, and the threshold falls from 0.24 to 0.10.

   Within each seed, the selected model stopped changing from ~25k (*Lomatium brandegeei*) and from 50k (*Peromyscus leucopus*). For the other two species it never changed.
2. **When the model doesn't change, the maps are nearly the same from 5,000 points up.** The correlation with the largest-count map is ≥ 0.99 in every such case, and ≥ 0.999 from 20,000. *Mustela nivalis* picked the same model at every count and seed, so its 0.1% rule (2,984 points) gives a map that correlates 0.99 with the 50k map.
3. **Above ~20,000 points, the seed matters more than the count.** For *Lepus europaeus*, the two seeds select different rm values at every count (AUC 0.86 vs 0.81, threshold 0.35 vs 0.21), while within a seed the 20k, rule and 50k maps correlate ≥ 0.9995. Several tuning models are near-tied, and which one wins depends on the CV folds. No background count removes that.
4. **AUC and OR10 barely change with the count** once the model is the same. OR10 is identical across counts for 3 species. For *Lepus europaeus* it moves between 0.21 and 0.26, so it crosses the 0.25 quality-label boundary from seed noise alone.
5. **The uncertainty layer depends strongly on the count.** Mean CV drops 3–7× from 5k to 50k in every species, because the 3 refits use the same count. With the section 5 rule, uncertainty values are therefore not comparable between species of different size classes. For example, *Mustela nivalis* at the rule has higher uncertainty than at 20k largely because it gets 2,984 points.
6. **Runtime grows roughly linearly with the count**, and steeply for large jackknife species. *Mustela nivalis* took ~1–1.5 h at the rule or 5k, 2–4 h at 20k and 8.5 h at 50k. For the other three species, 50k cost 35–75 min. Runtimes are single laptop runs. The two seeds of *Mustela nivalis* differed up to 2× at the same count, so treat them as rough.
7. **Peak memory depends on study-area size, not count.** Large-area species need ~30–50 GB, which fits the 128 GB `e2-highmem-16` VMs but is tight on 64 GB machines.
8. **Side finding (dropped occurrences):** *Peromyscus leucopus* has 59 thinned points, but ENMeval used only 35, because 24 had NA predictors. Its feature classes and reported point count are based on 59. This is the known **Dropped occurrences** open question. *Hydrophyllum appendiculatum* (11 thinned points, 2 after NA removal) shows the same problem for small species.

## Recommendation

Use at least **~20,000 background points, or all valid cells if the study area has fewer**. Below that, model selection was unstable in 2 of 4 species. Above it, the main source of variation is the seed (near-tied tuning models), not the count.

Options for the rule:

1. **Section 5 rule with a floor and a cap**: `min(valid cells, max(rule, 20,000), 50,000)`. For the 4 test species this keeps *Lomatium brandegeei* (25,224) and *Lepus europaeus* (49,141) unchanged, lowers *Peromyscus leucopus* from 74,715 to 50,000 (map r = 1.000 with the rule run; 54 vs 75 min), and raises *Mustela nivalis* from 2,984 to 20,000 (r 0.999 vs 0.99 with the 50k map; uncertainty halves; runtime ~2–4 h instead of ~1–1.5 h). The cap also stops the rule from asking for ~200,000 points for study areas just under 1M cells, which wasn't tested and would be slow.
2. **A fixed count for all species** (e.g. 25,000, or all valid cells if fewer). It is simpler, and it makes the uncertainty layers comparable across species (finding 5). The cost is fewer points than the rule for mid-sized study areas: *Lepus europaeus* would drop from 49k to 25k, which in this test made no visible difference.
3. **Keep the section 5 rule as is.** In this test it gave stable results for 3 of 4 species. Its weak spots are the >2M class (~3,000 points, the highest uncertainty) and untested very large requests near 1M cells.

My recommendation is option 1. If uncertainty maps will be compared or combined across species, I'd choose option 2.

## Effect on the full species list (2026-11-30)

To see how many species each rule affects, every species in the table was taken through sections 2–3 and 5.1:
- cleaning with `clean_gbif_data()`, plus the birds month filter
- thinning with seeded spThin for ≤ 5,000 cleaned points; above that, counting occupied 1 km cells, which only affects the point band
- the ECCC range map or a 100 km-buffered MCP
- the VRM non-NA cells inside that area

No models were fitted. The scan wrote counts only, to `C:/HSM_dev_outputs/bg_cost/` (not committed).

- **Only 2,241 of the 4,889 table species can be modelled.** 2,015 have no occurrence file (see the occurrence-file known issue in CLAUDE.md), 414 have < 5 records, 90 have < 5 after cleaning and 129 have < 5 after thinning.

| Size class | Species | ≤ 25 points | 26–80 | > 80 | Median: 2024 rule | Floor + cap | > 2M → 50k |
|---|---:|---:|---:|---:|---:|---:|---:|
| < 100k | 171 | 136 | 24 | 11 | 18,549 | 20,000 | 20,000 |
| 100k–1M | 636 | 320 | 165 | 151 | 80,525 | 50,000 | 50,000 |
| 1M–2M | 302 | 66 | 74 | 162 | 73,850 | 50,000 | 50,000 |
| > 2M | **1,132** | 142 | 204 | 786 | 7,309 | 20,000 | 50,000 |

- **Half the modellable species are in the > 2M class.** Their median study area is 7.3M cells (range 2.0–39.8M); birds and other wide-ranging species have MCPs that reach tens of millions of cells. *Mustela nivalis* (3.0M) is at the small end of this class.
- **The 50,000 cap lowers the count for 762 species** in the 100k–2M classes, where the 2024 rule asks for a median of 74k–81k points.

**Extra MaxEnt time (estimate).** The extra hours are fits × (minutes per fit per 1,000 points) × the change in points, summed over species:
- **Fits per species**: the number of feature class / rm settings × (folds + 1), plus 15 fits for the uncertainty refits.
- **Minutes per fit per 1,000 points**, taken from the count experiment: 0.0040 for < 100k, 0.0063 for 100k–1M and 0.0081 for 1M–2M. For > 2M, the low estimate uses 0.0081 and the high estimate uses 0.030 (*Mustela nivalis*).

| Comparison | Low | High |
|---|---:|---:|
| Floor + cap vs 2024 rule | −306 h | +229 h |
| > 2M → 50k vs 2024 rule | +214 h | +2,157 h |
| > 2M → 50k vs floor + cap | +520 h | +1,928 h |

All the difference between the two proposed rules falls in the > 2M class, and ~60% of it in the 786 species with > 80 points. This is a rough estimate:
- The per-fit times are laptop minutes from 4 species with simpler feature classes (no P or T).
- No species above 3M cells was timed.
- Some species without an occurrence file will be added once the file names are matched, so the totals will grow.

## Follow-up: 20,000 vs 50,000 points for study areas > 2M cells (2026-11-30 to 12-01)

**Question.** Should the > 2M class get 50,000 points, so the count no longer drops at 2M cells, or 20,000 (the floor in option 1)?

**Setup.** Same as above: `study_area`, seeds 2026 and 3026, and per-step seeding. The runner is the A/B harness from the current pipeline. Two non-sensitive species with MCP study areas were used. *Mus musculus* (11.6M cells) was dropped at your request. Outputs are in `C:/HSM_dev_outputs/bg_large/` (not committed).

| | *Salix pellita* (dicot) | *Vireo philadelphicus* (bird) |
|---|---|---|
| Study area | 3,049,456 cells | 6,327,001 cells |
| Thinned points | 47 | 239 |
| Points used by ENMeval | 39 | **155** |
| Partitions / features | random 5-fold; L, Q, H, LQ, QH | random 5-fold; Q, H, LQ, LQP, QPT |
| 2024 rule count | 3,049 | 6,327 |

*Salix pellita* lost 8 points in the section 6 NA-removal step, which runs at ≤ 50 points. *Vireo philadelphicus* lost 84 points silently inside ENMeval (the dropped-occurrences open question).

Each cell shows seed 2026 / seed 3026.

| | *Salix pellita* 20k | *Salix pellita* 50k | *Vireo philadelphicus* 20k | *Vireo philadelphicus* 50k |
|---|---|---|---|---|
| Model | L rm1 / Q rm1 | L rm2 / Q rm0.5 | Q rm2 / LQ rm2 | Q rm2 / LQ rm2 |
| AUC | 0.762 / 0.775 | 0.763 / 0.776 | 0.844 / 0.859 | 0.844 / 0.857 |
| OR10 | 0.182 / 0.179 | 0.207 / 0.182 | 0.097 / 0.097 | 0.097 / 0.103 |
| Threshold | 0.248 / 0.369 | 0.277 / 0.340 | 0.169 / 0.164 | 0.168 / 0.169 |
| Presence cells | 517,581 / 544,346 | 622,757 / 523,087 | 1,150,914 / 1,046,885 | 1,132,679 / 1,005,619 |
| Mean uncertainty (%) | 4.9 / 6.3 | 4.4 / 4.2 | 4.8 / 5.9 | 3.6 / 3.8 |
| Runtime (min) | 94 / 96 | 135 / 177 | 211 / 215 | 354 / 358 |
| Peak memory (GB) | 16 / 16 | 15 / 17 | 32 / 34 | 33 / 25 |

Map comparisons (continuous r; share of cells with the same binary class):

| | 20k vs 50k, seed 2026 | 20k vs 50k, seed 3026 | Seed 2026 vs 3026 at 20k | Seed 2026 vs 3026 at 50k |
|---|---|---|---|---|
| *Salix pellita* | 0.978; 90.7% | 0.994; 96.5% | 0.881; 84.8% | 0.909; 86.9% |
| *Vireo philadelphicus* | 0.999; 99.0% | 0.998; 98.0% | 0.950; 90.9% | 0.951; 91.0% |

**Findings**
1. **Going from 20k to 50k changes the maps much less than changing the seed.** Within a seed, the 20k and 50k maps correlate 0.978–0.999. Between seeds at the same count, they correlate 0.88–0.95. 50k does not make the seeds agree more.
2. ***Vireo philadelphicus* is the same model at 20k and 50k** with both seeds, with ≥ 98% binary agreement. *Salix pellita* changed rm with both seeds, but kept the same feature class. Its largest change (seed 2026, rm1 → rm2) moved the presence area by +20%.
3. **Uncertainty is 10–35% lower at 50k**, the same pattern as in the main test.
4. **50k takes 1.4–1.8× as long as 20k**: +40–80 min for *Salix pellita* and +2.4 h for *Vireo philadelphicus* (from about 3.5 h to 6 h). Memory is the same at both counts.

**Revised cost of 50k vs 20k for the > 2M class.** This uses the measured minutes per fit per 1,000 extra points:
- *Mustela nivalis* (≤ 25 points): 0.030
- *Salix pellita* (26–80 points): 0.019
- *Vireo philadelphicus* (> 80 points): 0.045

Applied to the 1,132 species over 2M cells, that is about **+400 h (≤ 25 points) + 200 h (26–80) + 1,800 h (> 80) ≈ 2,400 VM-hours**. This is above the earlier high estimate, mainly because *Vireo philadelphicus* uses the more complex P/T feature classes. Species over ~10M cells (about 30% of the class) were not timed.

**Conclusion.** For study areas over 2M cells, 50k buys lower uncertainty and a consistent rule. It does not give more stable maps: the seed is the larger source of variation. The cost is about 2,400 extra VM-hours.

## Caveats

- 4 species and 2 seeds. Each size class has one species, so a class result is one species' result.
- No species with >80 points (Q, H, LQ, LQP, QPT features) is in the count test. *Mus musculus* (A/B test) is in that band and peaked at ~50 GB.
- "Stability" means agreement with the largest-count run, not accuracy. There is no independent test data.
- Changes in model selection are near-ties. The 20,000 floor is where the instability disappeared in these species, not a guaranteed threshold.
- All runs use `study_area` sampling. Under `bbox` (the 2024 behaviour), the models get only ~36–39% of the requested count.

## Decision needed

**Decided 2026-12-01: a fixed 25,000 points (all valid cells if fewer), with `study_area` sampling.** It is now the pipeline default; see docs/CHANGELOG.md. The options below are kept for the record.

- Background count: options 1–3 above, or another rule.
- This depends on the **Background sampling** decision (bbox vs study_area). With bbox, any count setting is cut to ~40% unpredictably.
- Seed sensitivity (finding 3) is a separate question: one fixed seed per species vs averaging several. Nothing in this test depends on it.
