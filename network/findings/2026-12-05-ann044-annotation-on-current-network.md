# ann-044 + 020: module colour names do not carry over between decompositions — the 012 biology survives, under other names

**Date:** 2026-12-05
**Analysis:** queue row `ann-044` (run on the cluster 2026-11-09, `network/runs/ann-044`) plus the supplement `network/analyses/020-annotation-old-fragments`. Both run 012's test on the base-001 71-module reference: one-sided Fisher via phyper, BH within module × namespace, universe 12,368 genes, terms with ≥10 genes. The supplement also uses the surviving fragments of the retracted 33-module partition.
**Evidence:** 18/25 (E=4 R=4 B=3 D=4 C=3) · **Interest:** 6/10 · **Δ:** −1.2

## Claim
Do the module annotations from analysis 012 (and 006/011) still describe modules in the current network?

## Results
- **The old 33-module labels are lost.** `mod-000-resolution/labels_p12_ds4.rds`, which 012 read, was overwritten by the offset-removed rebuild. 020 confirms it now holds the current 71-module partition exactly. The cluster's ann-044 reached the same conclusion and so compared old and new at **term level only**: **3 of 33** old modules share a top GO term with the same-named new module.
- 020 uses what survives of the old partition: full gene lists for old darkturquoise (140 genes, from 006) and old darkred (164, from 011), the top-5 hubs of each of the 33 old modules (012), and all old GO tables.
  - **Colour names carry no identity.** Only **5 of 165** old hub genes fall in the same-coloured new module.
  - Old darkturquoise shares **0** genes with new darkturquoise. Its best match is cyan (Jaccard 0.36), and all 5 old hubs went there.
  - Old darkred shares **0** genes with new darkred. Its best match is red (J 0.38, 5/5 hubs).
- **The biology mostly persists.** 26 old modules had a top term at FDR<0.05. That term is FDR<0.05 in:
  - the same-named new module for **4** (the cluster's term-level count was 3);
  - the new module holding most old hubs for **14**;
  - some new module for **23**.
  - It is lost everywhere for 3: lightcyan (cytokine regulation), saddlebrown (IL-1 signalling), steelblue (RNA Pol III).
- **Current-network annotation:** the ribosomal/translation module is now **lightgreen** (217 genes, hub RPS8; *ribosomal subunit* FDR 1.3e-51). Cyan (247, hub COX7C) is ribosome plus mitochondrion. Erythrocyte genes are now in **red** (430; *gas transport* FDR 4.5e-7). Blue (943) carries the *T cell receptor complex* (3.1e-9). Modules with ≥1 term at FDR<0.05: 47/71 (cluster) and 48/71 (020).
- **Independent check:** 020's module assignments match the cluster's `reference_gene_modules.csv` for 100% of 12,368 genes.

## Interpretation and limits
- Findings that name a module **by colour** and were computed on the 33-module network describe gene sets that **are not** today's same-coloured modules. That covers #13 darkturquoise-ribosomal, #21 darkred-erythrocyte, and the darkturquoise PC2/interaction/composition findings. Their biology still holds for the old gene sets; on the current network it sits in lightgreen/cyan and red. **No old finding is re-scored here.** This finding only records that their colour names must not be used to look up base-001 modules.
- **Annotation releases differ.** The cluster used Bioconductor 3.20; the iMac (and 012) used org.Hs.eg.db/GO.db 3.16 (GO source 2022-07-01). The same GO term can have different gene counts (e.g. GO:0000027: 14 vs 23 genes), which explains 47 vs 48. 020 compares old with new on the **same** release as 012, so its old-vs-new comparison is not confounded by an annotation update. The cluster's ann-044 comparison is.
- 012's "top term by p" with `GOALL` often surfaces root terms (*cellular_component*, *cytoplasm*), so "23/26 survive" overstates how much *specific* biology carries over.
- Old-partition evidence is fragmentary: full overlap for 2 of 33 old modules, 5 hubs for the rest. ORA assumes gene independence and is not a calibrated module test.
- The cluster's ann-044 has no committed `network/config/ann-044.json`, so its package versions are inferred from the job image.

<!-- SCORES: E=4 R=4 B=3 D=4 C=3 -->
