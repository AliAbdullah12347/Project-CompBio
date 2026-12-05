# Arm 3 — Live Result Ranking

> **GENERATED FILE — do not hand-edit.** Rebuild with `Rscript network/build_index.R`.
> Edit the per-finding files in `network/findings/` instead. On a merge conflict here,
> regenerate rather than merge. See `CONTRIBUTING.md`.

**Findings:** 55   **Updated:** 2026-12-04

Two rankings. **Table A (Evidence, 0–25)** governs the write-up; it rewards evidential
strength so a well-powered null can score top. **Table B (Interest, 0–10)** records how
striking a result is. **Δ = (Interest/10 − Evidence/25) × 10**: positive means the story
is ahead of the proof.

## Table A — Evidence

| # | Evidence | Interest | Δ | finding | components | source |
|--:|--:|--:|--:|:--|:--|:--|
| 1 | **24/25** | 10/10 | +0.4 | [The reference network is built on an un-removed per-sample library offset](findings/2026-10-15-library-offset-artifact.md) | E=5 R=5 B=5 D=5 C=4 | network/analyses/015-referee-verification |
| 2 | **24/25** | 9/10 | -0.6 | [A lithium-associated co-expression dimension exists — and it is 73% cell composition](findings/2026-10-14-lithium-dimension-is-composition.md) | E=5 R=5 B=5 D=5 C=4 | network/analyses/002-effective-dimensionality |
| 3 | **24/25** | 9/10 | -0.6 | [36 places scored a raw test matrix against an offset-removed reference](findings/2026-10-25-raw-test-matrices-bypassed-normalisation.md) | E=5 R=5 B=5 D=5 C=4 | network/lint_expr.sh, network/00_load.R |
| 4 | **24/25** | 9/10 | -0.6 | [The central question, asked properly: control and bipolar-off-lithium networks are not detectably different](findings/2026-10-26-matched-comparison-clean-negative.md) | E=5 R=5 B=5 D=5 C=4 | network/analyses/018-matched-ceiling-comparison |
| 5 | **24/25** | 7/10 | -2.6 | [base-002-ceil: split-half ceiling calibration (re-run with verified offset-removed expression)](findings/2026-10-24-base-002-ceil-ceiling.md) | E=5 R=4 B=5 D=5 C=5 | network/runs/base-002-ceil (attempt 4; offset-removed expr_for(); 67-module reference on 160 controls, split-half ceiling) |
| 6 | **24/25** | 7/10 | -2.6 | [trait-035: module eigengene ~ ILR balance associations](findings/2026-10-31-trait035-module-eigengene-ilr-associations.md) | E=5 R=5 B=4 D=5 C=5 | network/runs/trait-035 — eigengene ~ b1 + b2 + b3 + b4 (ILR balances), all 474 samples, 71 modules |
| 7 | **24/25** | 6/10 | -3.6 | [inp-021: technical-only residualisation — intermediate between raw and composition-adjusted](findings/2026-10-27-inp021-technical-residualisation.md) | E=5 R=5 B=4 D=5 C=5 | network/runs/inp-021 — reference rebuilt on 234 controls residualised for age+sex+rin+plate+seqpc1-3 |
| 8 | **24/25** | 6/10 | -3.6 | [trait-033: module eigengene ~ trait associations (lithium, dx, covariates)](findings/2026-10-31-trait033-module-eigengene-trait-associations.md) | E=5 R=5 B=4 D=5 C=5 | network/runs/trait-033 — eigengene ~ lithium + dx + age + sex + rin + plate, all 474 samples, 71 modules |
| 9 | **24/25** | 5/10 | -4.6 | [inp-023: technical + ILR residualisation replicates inp-022's rescue](findings/2026-10-25-inp023-technical-ilr-replication.md) | E=5 R=5 B=5 D=5 C=4 | network/runs/inp-023 (age+sex+rin + ILR b1–b4 residualised, 42-module reference on 234 controls, 20 lith draws) |
| 10 | **23/25** | 10/10 | +0.8 | [The corrected network has 71 modules, and its eigengenes are near-orthogonal](findings/2026-10-18-rebuilt-network-71-modules.md) | E=5 R=5 B=5 D=5 C=3 | network/runs/mod-000-resolution (rebuilt on offset-removed expression) |
| 11 | **23/25** | 8/10 | -1.2 | [base-001 re-run on a verified network: gold ranks last every time, but beats most modules on Zsummary](findings/2026-10-26-base001-verified-clean.md) | E=5 R=5 B=4 D=5 C=4 | network/runs/base-001 — first run with reference **and** test both verified offset-removed |
| 12 | **23/25** | 8/10 | -1.2 | [Resolved: lithium associations do not survive composition adjustment — finding 001 was right](findings/2026-11-08-composition-contradiction-resolved.md) | E=5 R=5 B=4 D=5 C=4 | network/experiments/trait-053-composition-reconcile.R → network/runs/trait-053 |
| 13 | **23/25** | 7/10 | -2.2 | [There is no 28-versus-1 discrepancy: both decompositions find exactly one module, and it is the same one](findings/2026-11-11-the-28-vs-1-discrepancy-was-a-misread-column.md) | E=? R=? B=? D=? C=? | network/experiments/recon-055.R -> network/runs/recon-055 |
| 14 | **22/25** | 9/10 | +0.2 | [Darkturquoise is a ribosomal/translation module: the composition signal has a biological substrate](findings/2026-10-14-darkturquoise-is-ribosomal.md) | E=5 R=5 B=2 D=5 C=5 | network/analyses/006-darkturquoise-annotation |
| 15 | **22/25** | 9/10 | +0.2 | [Removing the library offset rebuilds the network into a well-behaved one](findings/2026-10-18-normalisation-rebuild-required.md) | E=5 R=5 B=4 D=5 C=3 | network/analyses/016-normalisation-decision |
| 16 | **22/25** | 9/10 | +0.2 | [Lithium has 1,426 DEGs and no module structure; bipolar has 4 and some](findings/2026-11-12-lithium-has-1426-degs-and-no-module-structure-bpd-has-4-and-some.md) | E=? R=? B=? D=? C=? |  |
| 17 | **22/25** | 8/10 | -0.8 | [perm-031 at 157 draws: the K=20 lead was a floor artifact, and there is no module-specific lithium effect](findings/2026-11-09-perm031-at-157-draws-is-a-clean-negative.md) | E=? R=? B=? D=? C=? | network/experiments/perm-031.R → network/runs/perm-031 (157 draws) |
| 18 | **22/25** | 8/10 | -0.8 | [The BPD module enrichment survives an honest null — but the null it was originally tested against was wrong by sixteen modules](findings/2026-11-12-bpd-module-enrichment-survives-but-the-old-null-was-wrong-by-16-modules.md) | E=? R=? B=? D=? C=? | network/experiments/perm-054.R -> network/runs/perm-054 (K=500) |
| 19 | **22/25** | 7/10 | -1.8 | [The lithium dimension replicates across decompositions, and never survives composition](findings/2026-10-14-lithium-dimension-replicates.md) | E=5 R=4 B=4 D=5 C=4 | network/analyses/004-decomposition-robustness |
| 20 | **22/25** | 7/10 | -1.8 | [Scale-free topology fails on all groups even after offset removal; composition removal rescues it](findings/2026-10-26-pow009-scale-free-composition-driven.md) | E=2 R=4 B=4 D=4 C=5 | network/runs/pow-009 (pickSoftThreshold, all 3 groups, offset-removed expression) |
| 21 | **22/25** | 4/10 | -4.8 | [trait-034: module eigengene ~ lineage fraction associations](findings/2026-10-31-trait034-module-eigengene-fraction-associations.md) | E=5 R=5 B=3 D=4 C=5 | network/runs/trait-034 — eigengene ~ mono + T + NK + B (gran dropped as reference), all 474 samples, 71 modules |
| 22 | **21/25** | 9/10 | +0.6 | [Real modules do beat the random gene set — once the decomposition is real](findings/2026-10-18-modules-do-beat-gold.md) | E=5 R=4 B=4 D=5 C=3 | network/runs/base-001 (offset-removed, 71-module reference) |
| 23 | **21/25** | 9/10 | +0.6 | [The one module lithium moves that composition does not explain is the eosinophil module](findings/2026-11-09-eosinophil-module-survives-composition.md) | E=? R=? B=? D=? C=? |  |
| 24 | **21/25** | 6/10 | -2.4 | [LM22 exclusion does not change module preservation pattern: circularity check negative](findings/2026-10-26-gene027-lm22-circularity-preservation.md) | E=5 R=4 B=3 D=5 C=4 | network/runs/gene-027 — reference rebuilt on 12018 non-LM22 genes (350 excluded) |
| 25 | **21/25** | 6/10 | -2.4 | [pres-030: density vs connectivity preservation components](findings/2026-10-31-pres030-density-connectivity-components.md) | E=5 R=4 B=3 D=4 C=5 | network/runs/pres-030 — modulePreservation density + connectivity components separately; 71 modules; bp_nolith (50 perms) + bp_lith (20 draws × 50 perms) |
| 26 | **20/25** | 8/10 | +0.0 | [Darkred is an erythrocyte module: stable because RBC genes are absent from immune composition](findings/2026-10-14-darkred-is-erythrocyte-module.md) | E=4 R=0 B=2 D=4 C=5 | network/analyses/011-darkred-annotation |
| 27 | **20/25** | 8/10 | +0.0 | [Deconvolving to five lineages does not reveal the lithium effect that whole blood hides](findings/2026-11-10-no-lineage-specific-lithium-effect-either.md) | E=? R=? B=? D=? C=? | network/experiments/bmind-047.R -> network/runs/bmind-047 |
| 28 | **20/25** | 7/10 | -1.0 | [perm-031: group-label permutation null for module preservation](findings/2026-10-27-perm031-group-label-permutation-null.md) | E=5 R=5 B=2 D=3 C=5 | network/runs/perm-031 — K=20 permuted draws of 74 random samples from all 474, compared to base-001 bp_lith observed Zsummary |
| 29 | **20/25** | 5/10 | -3.0 | [The lithium-composition result is not circular: it survives removing every marker gene](findings/2026-10-14-lm22-circularity-passes.md) | E=5 R=4 B=2 D=5 C=4 | network/analyses/003-lm22-circularity |
| 30 | **19/25** | 7/10 | -0.6 | [PC2 is a lithium axis in the full cohort too, and the lithium DE signal is module-specific](findings/2026-10-14-pc2-lithium-axis-replicates-full-cohort.md) | E=4 R=4 B=3 D=4 C=4 | network/analyses/011-module-annotation |
| 31 | **19/25** | 6/10 | -1.6 | [No gene changes its intramodular connectivity under lithium, and raising K further would not settle it](findings/2026-11-10-no-differential-hub-genes-and-why-more-draws-will-not-help.md) | E=? R=? B=? D=? C=? | network/experiments/hub-037.R -> network/runs/hub-037 (K=500) |
| 32 | **19/25** | 5/10 | -2.6 | [corr-005: Pearson instead of bicor — preservation summary unchanged, partition only partly shared](findings/2026-11-05-corr005-pearson-sensitivity.md) | E=4 R=3 B=4 D=4 C=4 | network/runs/corr-005 — 72-module reference (+gold) on 234 offset-removed controls with corFnc = cor (Pearson), signed, power 12, deepSplit 4, mergeCutHeight 0; tested in bp_nolith (one run, 50 perms) and bp_lith (20 draws of 74 from 152, 50 perms each). Seeds shared with base-001, so the 20 lith draws contain the same people as base-001's. |
| 33 | **18/25** | 7/10 | -0.2 | [Darkturquoise drives PC2: the lithium-associated dimension is localised to one module](findings/2026-10-14-darkturquoise-drives-pc2.md) | E=4 R=4 B=2 D=4 C=4 | network/analyses/005-pc2-module-loadings |
| 34 | **18/25** | 7/10 | -0.2 | [Darkturquoise group×composition interaction: the control-lith contrast survives proper slope correction](findings/2026-10-14-darkturquoise-interaction.md) | E=4 R=4 B=2 D=4 C=4 | network/analyses/008-darkturquoise-interaction |
| 35 | **18/25** | 7/10 | -0.2 | [The lithium co-expression graph is 11-22% sparser than the non-lithium one, in three independent draws, and it localises to no module](findings/2026-11-10-lithium-graph-is-sparser-in-three-independent-draws.md) | E=? R=? B=? D=? C=? |  |
| 36 | **18/25** | 6/10 | -1.2 | [No module eigengene associates with lithium — and the modules are not independent](findings/2026-10-14-module-trait-no-lithium-association.md) | E=4 R=5 B=2 D=4 C=3 | network/analyses/001-module-trait-ds4 |
| 37 | **18/25** | 6/10 | -1.2 | [ann-044 + 020: module colour names do not carry over between decompositions — the 012 biology survives, under other names](findings/2026-12-05-ann044-annotation-on-current-network.md) | E=4 R=4 B=3 D=4 C=3 | queue row ann-044 (run on the cluster 2026-11-09, network/runs/ann-044) plus the supplement network/analyses/020-annotation-old-fragments. Both run 012's test on the base-001 71-module reference: one-sided Fisher via phyper, BH within module × namespace, universe 12,368 genes, terms with ≥10 genes. The supplement also uses the surviving fragments of the retracted 33-module partition. |
| 38 | **18/25** | 4/10 | -3.2 | [ref-003: bp_lith (n=152) as reference — preservation in bp_nolith and control](findings/2026-11-02-ref003-bplith-reference.md) | E=4 R=3 B=4 D=3 C=4 | network/runs/ref-003 — 77 modules (+gold) defined once on all 152 bp_lith; tested in bp_nolith (n=74, one run, 50 perms) and control (20 draws of 74 from 234, 50 perms each). Power 12, bicor, signed. |
| 39 | **17/25** | 8/10 | +1.2 | [Darkturquoise: control-lith contrast survives composition adjustment; nolith-lith does not](findings/2026-10-14-darkturquoise-ctrl-lith-survives-adjustment.md) | E=4 R=4 B=2 D=3 C=4 | network/analyses/007-darkturquoise-across-groups |
| 40 | **17/25** | 5/10 | -1.8 | [ann-042: module overlap with LM22 markers and cell-type lithium DEGs](findings/2026-11-01-ann042-module-lm22-celltype-overlap.md) | E=3 R=5 B=3 D=3 C=3 | network/runs/ann-042 — Fisher exact test of 71 modules against 5 gene sets (LM22 signature genes, and cell-type lithium DEG sets T/mono/gran/NK), BH across modules within each set |
| 41 | **16/25** | 8/10 | +1.6 | [BP disease tightens inter-module correlations: modules move more in lockstep](findings/2026-10-14-inter-module-correlations-tighten-in-bp.md) | E=3 R=4 B=2 D=0 C=4 | network/analyses/013-inter-module-correlations |
| 42 | **16/25** | 5/10 | -1.4 | [ann-041: module overlap with lithium / bipolar DEG lists](findings/2026-11-01-ann041-module-deg-overlap.md) | E=3 R=4 B=2 D=3 C=4 | network/runs/ann-041 — Fisher exact test of 71 base-001 modules against three DEG lists (de_final results), BH across modules within each list |
| 43 | **15/25** | 5/10 | -1.0 | [The one fully-matched comparison behaves incoherently — stop before interpreting it](findings/2026-10-25-ceiling-vs-nolith-anomaly.md) | E=4 R=2 B=3 D=3 C=3 | network/runs/base-002-ceil |
| 44 | **15/25** | 4/10 | -2.0 | [samp-043: eigengene-space sample structure by group](findings/2026-11-01-samp043-eigengene-sample-structure.md) | E=3 R=4 B=2 D=2 C=4 | network/runs/samp-043 — 71 base-001 module eigengenes on all 474 samples; PCA, hclust k=3, centroid-distance outliers, per-module ANOVA by group |
| 45 | **14/25** | 6/10 | +0.4 | [cent-040's "52 of 71 modules differ" is one global density shift counted 52 times](findings/2026-11-10-centrality-difference-is-one-global-shift.md) | E=? R=? B=? D=? C=? | network/experiments/cent-040.R -> network/runs/cent-040 |
| 46 | **14/25** | 5/10 | -0.6 | [Five experiments done; the decomposition is real, but the cross-group question is still unanswerable](findings/2026-10-25-preservation-arms-not-on-one-scale.md) | E=3 R=3 B=3 D=3 C=2 | network/analyses/017-preservation-synthesis |
| 47 | **13/25** | 5/10 | -0.2 | [inp-022: ILR residualization rescues bp_lith co-expression preservation](findings/2026-10-24-inp022-composition-rescue.md) | E=3 R=5 B=2 D=2 C=1 | network/runs/inp-022 (ILR b1–b4 residualized, 44-module reference on 234 controls, 20 lith draws) |
| 48 | **10/25** | 5/10 | +1.0 | [base-001 complete: modules beat gold under subsampling — but Zsummary is not comparable across arms](findings/2026-10-22-base001-complete-and-zsummary-not-comparable.md) | E=5 R=5 B=4 D=5 C=3 | network/runs/base-001 (offset-removed, 71-module reference, 20 draws) |
| 49 | **6/25** | 4/10 | +1.6 | [No module reliably beats a random gene set (degenerate decomposition)](findings/2026-10-09-gold-baseline-no-module-beats-random.md) | E=5 R=5 B=3 D=5 C=2 | network/runs/base-001 |
| 50 | **6/25** | 1/10 | -1.4 | [Cost scaling, measured](findings/2026-10-09-cost-scaling.md) | E=4 R=0 B=1 D=1 C=0 | Phase 0 probes + base-001 draw timings + gene-027 nolith timing |
| 51 | **0/25** | 0/10 | +0.0 | [The merge threshold is decisive: 33 modules vs 3](findings/2026-10-09-merge-threshold-decisive.md) | E=5 R=5 B=3 D=5 C=4 | network/runs/mod-000-resolution |
| 52 | **0/25** | 0/10 | +0.0 | [Scale-free topology fails at every power and both sample sizes](findings/2026-10-09-scale-free-fails.md) | E=4 R=2 B=3 D=4 C=2 | network/runs/base-001 (sft curve) + Phase 0 probes |
| 53 | **0/25** | 0/10 | +0.0 | [BP disease drives network-wide module differences; lithium adds nothing beyond composition](findings/2026-10-14-bp-disease-drives-network-globally.md) | E=4 R=5 B=2 D=4 C=4 | network/analyses/009-all-modules-across-groups |
| 54 | **0/25** | 0/10 | +0.0 | [PC1 of the full-sample ME matrix captures BP disease: a global network factor](findings/2026-10-14-pc1-captures-bp-disease.md) | E=4 R=4 B=2 D=4 C=4 | network/analyses/010-full-pca-all-samples |
| 55 | **NA/25** | NA/10 | NA | [Centrality separates diagnosis — and between a third and two thirds of it is age, tobacco and RNA quality](findings/2026-11-14-centrality-separates-diagnosis-and-half-of-it-is-covariates.md) | E=? R=? B=? D=? C=? |  |

## Table B — Interest

| # | Interest | Evidence | Δ | finding |
|--:|--:|--:|--:|:--|
| 1 | **10/10** | 24/25 | +0.4 | [The reference network is built on an un-removed per-sample library offset](findings/2026-10-15-library-offset-artifact.md) |
| 2 | **10/10** | 23/25 | +0.8 | [The corrected network has 71 modules, and its eigengenes are near-orthogonal](findings/2026-10-18-rebuilt-network-71-modules.md) |
| 3 | **9/10** | 24/25 | -0.6 | [A lithium-associated co-expression dimension exists — and it is 73% cell composition](findings/2026-10-14-lithium-dimension-is-composition.md) |
| 4 | **9/10** | 24/25 | -0.6 | [36 places scored a raw test matrix against an offset-removed reference](findings/2026-10-25-raw-test-matrices-bypassed-normalisation.md) |
| 5 | **9/10** | 24/25 | -0.6 | [The central question, asked properly: control and bipolar-off-lithium networks are not detectably different](findings/2026-10-26-matched-comparison-clean-negative.md) |
| 6 | **9/10** | 22/25 | +0.2 | [Darkturquoise is a ribosomal/translation module: the composition signal has a biological substrate](findings/2026-10-14-darkturquoise-is-ribosomal.md) |
| 7 | **9/10** | 22/25 | +0.2 | [Removing the library offset rebuilds the network into a well-behaved one](findings/2026-10-18-normalisation-rebuild-required.md) |
| 8 | **9/10** | 22/25 | +0.2 | [Lithium has 1,426 DEGs and no module structure; bipolar has 4 and some](findings/2026-11-12-lithium-has-1426-degs-and-no-module-structure-bpd-has-4-and-some.md) |
| 9 | **9/10** | 21/25 | +0.6 | [Real modules do beat the random gene set — once the decomposition is real](findings/2026-10-18-modules-do-beat-gold.md) |
| 10 | **9/10** | 21/25 | +0.6 | [The one module lithium moves that composition does not explain is the eosinophil module](findings/2026-11-09-eosinophil-module-survives-composition.md) |
| 11 | **8/10** | 23/25 | -1.2 | [base-001 re-run on a verified network: gold ranks last every time, but beats most modules on Zsummary](findings/2026-10-26-base001-verified-clean.md) |
| 12 | **8/10** | 23/25 | -1.2 | [Resolved: lithium associations do not survive composition adjustment — finding 001 was right](findings/2026-11-08-composition-contradiction-resolved.md) |
| 13 | **8/10** | 22/25 | -0.8 | [perm-031 at 157 draws: the K=20 lead was a floor artifact, and there is no module-specific lithium effect](findings/2026-11-09-perm031-at-157-draws-is-a-clean-negative.md) |
| 14 | **8/10** | 22/25 | -0.8 | [The BPD module enrichment survives an honest null — but the null it was originally tested against was wrong by sixteen modules](findings/2026-11-12-bpd-module-enrichment-survives-but-the-old-null-was-wrong-by-16-modules.md) |
| 15 | **8/10** | 20/25 | +0.0 | [Darkred is an erythrocyte module: stable because RBC genes are absent from immune composition](findings/2026-10-14-darkred-is-erythrocyte-module.md) |
| 16 | **8/10** | 20/25 | +0.0 | [Deconvolving to five lineages does not reveal the lithium effect that whole blood hides](findings/2026-11-10-no-lineage-specific-lithium-effect-either.md) |
| 17 | **8/10** | 17/25 | +1.2 | [Darkturquoise: control-lith contrast survives composition adjustment; nolith-lith does not](findings/2026-10-14-darkturquoise-ctrl-lith-survives-adjustment.md) |
| 18 | **8/10** | 16/25 | +1.6 | [BP disease tightens inter-module correlations: modules move more in lockstep](findings/2026-10-14-inter-module-correlations-tighten-in-bp.md) |
| 19 | **7/10** | 24/25 | -2.6 | [base-002-ceil: split-half ceiling calibration (re-run with verified offset-removed expression)](findings/2026-10-24-base-002-ceil-ceiling.md) |
| 20 | **7/10** | 24/25 | -2.6 | [trait-035: module eigengene ~ ILR balance associations](findings/2026-10-31-trait035-module-eigengene-ilr-associations.md) |
| 21 | **7/10** | 23/25 | -2.2 | [There is no 28-versus-1 discrepancy: both decompositions find exactly one module, and it is the same one](findings/2026-11-11-the-28-vs-1-discrepancy-was-a-misread-column.md) |
| 22 | **7/10** | 22/25 | -1.8 | [The lithium dimension replicates across decompositions, and never survives composition](findings/2026-10-14-lithium-dimension-replicates.md) |
| 23 | **7/10** | 22/25 | -1.8 | [Scale-free topology fails on all groups even after offset removal; composition removal rescues it](findings/2026-10-26-pow009-scale-free-composition-driven.md) |
| 24 | **7/10** | 20/25 | -1.0 | [perm-031: group-label permutation null for module preservation](findings/2026-10-27-perm031-group-label-permutation-null.md) |
| 25 | **7/10** | 19/25 | -0.6 | [PC2 is a lithium axis in the full cohort too, and the lithium DE signal is module-specific](findings/2026-10-14-pc2-lithium-axis-replicates-full-cohort.md) |
| 26 | **7/10** | 18/25 | -0.2 | [Darkturquoise drives PC2: the lithium-associated dimension is localised to one module](findings/2026-10-14-darkturquoise-drives-pc2.md) |
| 27 | **7/10** | 18/25 | -0.2 | [Darkturquoise group×composition interaction: the control-lith contrast survives proper slope correction](findings/2026-10-14-darkturquoise-interaction.md) |
| 28 | **7/10** | 18/25 | -0.2 | [The lithium co-expression graph is 11-22% sparser than the non-lithium one, in three independent draws, and it localises to no module](findings/2026-11-10-lithium-graph-is-sparser-in-three-independent-draws.md) |
| 29 | **6/10** | 24/25 | -3.6 | [inp-021: technical-only residualisation — intermediate between raw and composition-adjusted](findings/2026-10-27-inp021-technical-residualisation.md) |
| 30 | **6/10** | 24/25 | -3.6 | [trait-033: module eigengene ~ trait associations (lithium, dx, covariates)](findings/2026-10-31-trait033-module-eigengene-trait-associations.md) |
| 31 | **6/10** | 21/25 | -2.4 | [LM22 exclusion does not change module preservation pattern: circularity check negative](findings/2026-10-26-gene027-lm22-circularity-preservation.md) |
| 32 | **6/10** | 21/25 | -2.4 | [pres-030: density vs connectivity preservation components](findings/2026-10-31-pres030-density-connectivity-components.md) |
| 33 | **6/10** | 19/25 | -1.6 | [No gene changes its intramodular connectivity under lithium, and raising K further would not settle it](findings/2026-11-10-no-differential-hub-genes-and-why-more-draws-will-not-help.md) |
| 34 | **6/10** | 18/25 | -1.2 | [No module eigengene associates with lithium — and the modules are not independent](findings/2026-10-14-module-trait-no-lithium-association.md) |
| 35 | **6/10** | 18/25 | -1.2 | [ann-044 + 020: module colour names do not carry over between decompositions — the 012 biology survives, under other names](findings/2026-12-05-ann044-annotation-on-current-network.md) |
| 36 | **6/10** | 14/25 | +0.4 | [cent-040's "52 of 71 modules differ" is one global density shift counted 52 times](findings/2026-11-10-centrality-difference-is-one-global-shift.md) |
| 37 | **5/10** | 24/25 | -4.6 | [inp-023: technical + ILR residualisation replicates inp-022's rescue](findings/2026-10-25-inp023-technical-ilr-replication.md) |
| 38 | **5/10** | 20/25 | -3.0 | [The lithium-composition result is not circular: it survives removing every marker gene](findings/2026-10-14-lm22-circularity-passes.md) |
| 39 | **5/10** | 19/25 | -2.6 | [corr-005: Pearson instead of bicor — preservation summary unchanged, partition only partly shared](findings/2026-11-05-corr005-pearson-sensitivity.md) |
| 40 | **5/10** | 17/25 | -1.8 | [ann-042: module overlap with LM22 markers and cell-type lithium DEGs](findings/2026-11-01-ann042-module-lm22-celltype-overlap.md) |
| 41 | **5/10** | 16/25 | -1.4 | [ann-041: module overlap with lithium / bipolar DEG lists](findings/2026-11-01-ann041-module-deg-overlap.md) |
| 42 | **5/10** | 15/25 | -1.0 | [The one fully-matched comparison behaves incoherently — stop before interpreting it](findings/2026-10-25-ceiling-vs-nolith-anomaly.md) |
| 43 | **5/10** | 14/25 | -0.6 | [Five experiments done; the decomposition is real, but the cross-group question is still unanswerable](findings/2026-10-25-preservation-arms-not-on-one-scale.md) |
| 44 | **5/10** | 13/25 | -0.2 | [inp-022: ILR residualization rescues bp_lith co-expression preservation](findings/2026-10-24-inp022-composition-rescue.md) |
| 45 | **5/10** | 10/25 | +1.0 | [base-001 complete: modules beat gold under subsampling — but Zsummary is not comparable across arms](findings/2026-10-22-base001-complete-and-zsummary-not-comparable.md) |
| 46 | **4/10** | 22/25 | -4.8 | [trait-034: module eigengene ~ lineage fraction associations](findings/2026-10-31-trait034-module-eigengene-fraction-associations.md) |
| 47 | **4/10** | 18/25 | -3.2 | [ref-003: bp_lith (n=152) as reference — preservation in bp_nolith and control](findings/2026-11-02-ref003-bplith-reference.md) |
| 48 | **4/10** | 15/25 | -2.0 | [samp-043: eigengene-space sample structure by group](findings/2026-11-01-samp043-eigengene-sample-structure.md) |
| 49 | **4/10** | 6/25 | +1.6 | [No module reliably beats a random gene set (degenerate decomposition)](findings/2026-10-09-gold-baseline-no-module-beats-random.md) |
| 50 | **1/10** | 6/25 | -1.4 | [Cost scaling, measured](findings/2026-10-09-cost-scaling.md) |
| 51 | **0/10** | 0/25 | +0.0 | [The merge threshold is decisive: 33 modules vs 3](findings/2026-10-09-merge-threshold-decisive.md) |
| 52 | **0/10** | 0/25 | +0.0 | [Scale-free topology fails at every power and both sample sizes](findings/2026-10-09-scale-free-fails.md) |
| 53 | **0/10** | 0/25 | +0.0 | [BP disease drives network-wide module differences; lithium adds nothing beyond composition](findings/2026-10-14-bp-disease-drives-network-globally.md) |
| 54 | **0/10** | 0/25 | +0.0 | [PC1 of the full-sample ME matrix captures BP disease: a global network factor](findings/2026-10-14-pc1-captures-bp-disease.md) |
| 55 | **NA/10** | NA/25 | NA | [Centrality separates diagnosis — and between a third and two thirds of it is age, tobacco and RNA quality](findings/2026-11-14-centrality-separates-diagnosis-and-half-of-it-is-covariates.md) |
