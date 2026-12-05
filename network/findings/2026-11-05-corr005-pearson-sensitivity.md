# corr-005: Pearson instead of bicor — preservation summary unchanged, partition only partly shared

**Date:** 2026-11-05 (run); written up 2026-12-05 on the iMac from the committed run outputs
**Analysis:** `network/runs/corr-005` — 72-module reference (+gold) on 234 offset-removed controls with `corFnc = cor` (Pearson), signed, power 12, deepSplit 4, mergeCutHeight 0; tested in bp_nolith (one run, 50 perms) and bp_lith (20 draws of 74 from 152, 50 perms each). Seeds shared with base-001, so the 20 lith draws contain the same people as base-001's.
**Evidence:** 19/25 (E=4 R=3 B=4 D=4 C=4) · **Interest:** 5/10 · **Δ:** −2.6

## Claim
Does swapping the outlier-robust correlation (bicor) for Pearson change the preservation picture from base-001?

## Results (Zsummary is descriptive only — no p-values, no calibrated null)
Within-run comparisons only; Zsummary is not compared across references as a test.

| | corr-005 (Pearson) | base-001 (bicor) |
|:--|--:|--:|
| real modules | 72 | 71 |
| grey (unassigned) genes | 504 | 8 |
| bp_nolith gold Z / rank | 14.92, 73/73 last | 14.01, 72/72 last |
| bp_nolith real modules > gold Z | 65/72 | 65/71 |
| bp_lith gold Z mean (sd) [range] | 21.90 (7.23) [11.19, 32.81] | 21.74 (7.05) [11.19, 34.23] |
| gold last by medianRank | 20/20 draws | 20/20 draws |
| modules beating gold in all 20 draws | 24/72 | 17/71 |
| modules with mean lith Z < 10 | 0 | 1 |
| Spearman(nolith Z, lith mean Z) | 0.92 | 0.95 |
| scale-free signed R² at power 12 (max over 1:20) | 0.70 (0.78 at 20) | — |

- **The partition is not the same.** Adjusted Rand index between the Pearson and bicor colourings = **0.36**. Median best-match Jaccard per bicor module 0.36; 17/71 bicor modules have a Pearson counterpart with Jaccard ≥ 0.5, and 22/71 have none above 0.3. Pearson leaves 504 genes grey, against 8 for bicor.
- Per-draw gold Z tracks closely between the two runs (same people drawn): e.g. draw 14 gives 11.19 in both. Most of gold's across-draw spread is set by **which 74 people are drawn**, not by the correlation function.

## Interpretation and limits
- The descriptive conclusion of base-001 is **robust to the correlation function**: the networks are preserved in both bipolar groups, gold ranks last in every draw, and bp_nolith and bp_lith order modules almost the same way. Nothing here separates lithium from non-lithium.
- With deepSplit 4 and no merging, the **fine-grained module boundaries are not stable** to a change of correlation measure (ARI 0.36), even though the aggregate preservation picture is. So claims about any one named module should not be carried from bicor to Pearson, or the reverse.
- Draws revised 100 → 20 (budget, as for base-001; precision traded away, breadth kept). The draws share people and are not independent. bp_nolith rests on one run of 50 perms. Cell composition is not removed (finding #2).
- **Consistent with `synth-048`**, which carries corr-005 as one of 25 variants: bp_lith vs bp_nolith medianRank permutation p = 0.707. This finding adds the partition-stability result, which no other write-up reports.
- The partition comparison assumes the bicor cache's unnamed `moduleColors` follow `load_project()` gene order. The Pearson cache is named and matches that order exactly (checked with `identical`).

<!-- SCORES: E=4 R=3 B=4 D=4 C=4 -->
