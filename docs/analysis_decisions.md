# Analysis decisions log

This file records each analysis choice in this project, the reason for it, and the evidence behind it. Entries are in the order the decisions were made.

---

## 1. Datasets

| Dataset | Study | Role |
|---|---|---|
| GSE253355 | Bandyopadhyay et al., *Cell* 2024 | Main atlas: 12 donors, enriched non-hematopoietic bone marrow cells |
| GSE169396 | Qiu et al., *Aging* 2021 | External comparison: 4 donors, whole femoral head tissue digest |

**Why these two:** both profile human femoral head, so tissue source is matched, but they differ in lab, enrichment strategy and sequencing depth. That makes them a realistic integration test.

**Known difference between studies:** Qiu et al. report about 1,035 genes detected per cell on average; Bandyopadhyay cells show clearly higher gene counts per cell in the pre-filter QC plots. This depth difference is a technical factor that can separate the studies independently of biology. It is considered when interpreting where Qiu cells fall.

---

## 2. Quality control: per dataset, before merging

- QC metrics (genes per cell, UMIs per cell, mitochondrial %) were inspected **separately for each dataset** before combining, because the two studies differ strongly in depth.
- **Dataset-specific thresholds** were set from each dataset's own distribution:

| Dataset | Genes per cell | Mitochondrial % | Reasoning |
|---|---|---|---|
| GSE253355 | > 500 and < 7,000 | < 15% | Set from this dataset's distribution: higher complexity allows a higher floor |
| GSE169396 | > 200 and < 3,000 | < 20% | Set from this dataset's distribution: lower complexity (~1,000 genes/cell) needs a lower floor and ceiling |

- The upper gene limits also remove some doublets (cells with unusually high complexity). Doublets from two *different* cell types with normal complexity are handled separately (section 7).
- **Possible refinement for the public pipeline:** per-sample adaptive thresholds (cells more than 3 median absolute deviations from each sample's median), to compare against these fixed per-dataset cutoffs.

---

## 3. Mesenchymal subset

- Cells were integrated, clustered at resolution 1.0, and clusters with mesenchymal identity (CAR / stromal, osteoprogenitor, osteoblast-lineage) were kept.
- Result: **23,798 cells** (GSE253355: 23,247; GSE169396: 551).

**Observation:** Qiu contributes only ~2% of mesenchymal cells, since most of its cells are hematopoietic. Analyses therefore treat Bandyopadhyay as the main dataset and Qiu as a small external comparison. The planned osteoporosis vs control comparison in Qiu was **dropped**: with 4 donors and 66–250 mesenchymal cells each, it has no meaningful statistical power.

---

## 4. Memory-aware workflow

- Full integrated object (all cell types): ~7 GB on disk, too large for an 8 GB RAM desktop.
- Working approach: keep only raw counts, metadata and embeddings for daily work (a "lean" object; the full mesenchymal object took 3.85 GB in memory).
- Doublet detection is run **one sample at a time** from per-sample count files, so peak memory stays low.

---

## 5. scVI integration (GPU, Google Colab)

Two runs:
- **Exploratory run** on all 23,798 mesenchymal cells, batch = sample (16 samples). Used to review cluster quality; it flagged the doublet and low-quality clusters removed in sections 7–8.
- **Final run** on the 19,407 clean cells, batch = the 13-batch definition in section 9, so it can be compared with the other methods on identical cells and batches.

Settings (both runs):
- **Model:** scVI, 30 latent dimensions, 2 layers, negative binomial likelihood, up to 400 epochs (early stopping enabled; it did not trigger). Trained on a T4 GPU. About 10% of cells are held out to monitor training; latent coordinates are then computed for all cells.
- **Training check:** the training loss (negative ELBO; lower is better) fell steeply and plateaued, and the held-out validation loss tracked it closely, with no sign of overfitting. Loss values are not comparable between the two runs, because the cells, genes and batches differ.
- **Highly variable genes selected per dataset, not per sample.** Per-sample selection failed in the exploratory run: the smallest samples (66–250 cells) gave unstable smoothing fits. Genes detected in fewer than 10 cells were removed first. Batch correction during training is unaffected by this choice.

---

## 6. Exploratory scVI clusters vs the earlier Harmony clusters

- Caveat: the earlier labels come from clustering *all* cell types at resolution 1.0, which left only 6 clusters within the mesenchymal subset; the scVI clusters (also resolution 1.0) were computed on the mesenchymal cells alone, giving 17. The numbers of clusters are therefore not directly comparable.
- Distinct populations were preserved across both (earlier clusters 16, 9 and 25 each mapped mainly to one scVI cluster).
- The large central stromal population was divided differently. Marker genes were used to judge these splits.
- Most Qiu cells fell within shared clusters. One small cluster (23 cells) was almost entirely Qiu.

**Donor-enriched clusters:**

| scVI cluster | Dominant donor | Share | Interpretation |
|---|---|---|---|
| 4 | H23 | 65% | Normal QC and no distinct markers: cannot yet distinguish a donor-specific state from residual batch effect. Kept and flagged. |
| 15 | H23 | 87% | Same as cluster 4. Kept and flagged. |
| 7 | H21 | 63% | Distinct fibroblast / surface signature (PRG4, CLEC3B, COMP), which suggests a real cell population over-represented in this donor's sample. Kept. |

---

## 7. Doublet detection

- **Tool:** scDblFinder, run **per sample on all cell types, before subsetting**. Detecting a stromal + immune doublet requires real immune cells to be present, so running it on the mesenchymal subset alone would miss exactly these cases.
- Doublet rates per sample: **8–12%** of cells in the pre-filter objects. scDblFinder sets its expected rate from the number of cells per sample (about 1% per 1,000 cells), so these rates partly reflect that assumption; the cluster-level pattern below is the stronger evidence.
- About **2,800 of 23,798** mesenchymal cells (~12%) were called doublets that earlier QC had not removed.

**Independent confirmation:** two clusters already suspected from marker genes (in the exploratory scVI run) had high doublet scores. scDblFinder does not use those clusters, so the two lines of evidence are independent.

| scVI cluster | Marker evidence | Doublet share |
|---|---|---|
| 10 | Stromal + immune (PTPRC) markers, high gene counts | 80% |
| 14 | Stromal + endothelial (PECAM1) markers, high gene counts | 82% |

---

## 8. Cells removed

| Removed | Reason |
|---|---|
| All called doublets | scDblFinder |
| Cluster 8 (23 cells) | Very low complexity; too small to interpret |
| Cluster 10 | Doublet cluster (80%) |
| Cluster 12 | Low quality: low gene counts, broad mitochondrial %; only 2.5% doublets, so the problem is quality, not doublets |
| Cluster 14 | Doublet cluster (82%) |
| Cluster 16 (45 cells) | Weak markers plus elevated doublets (27%) |

**Result: 19,407 clean cells** (GSE253355: 19,073; GSE169396: 334).
A full list of removed cells and reasons is saved alongside the analysis.

---

## 9. Batch definition for integration

- After cleaning, two Qiu samples had only ~40 cells each.
- Anchor-based methods (Seurat RPCA and CCA) need enough cells per batch to find reliable anchors (the default weighting uses the nearest 100 anchors per cell).
- **Decision:** each Bandyopadhyay donor is its own batch (12 batches), and Qiu's 4 samples are pooled into one batch, giving **13 batches**.
- **Trade-off:** differences between Qiu donors are not corrected. This is acceptable because they share one lab, protocol and sequencing depth; the larger Qiu vs Bandyopadhyay difference is still corrected.
- The same batch definition is used for all integration methods so they are compared fairly.

---

## 10. Display choices

- Dot plots use `standard_scale = 'var'` (each gene scaled 0–1 across clusters) so lowly expressed genes still show a pattern.
- In these dot plots, dot size is the percentage of cells with any detected expression. CXCL12 is detected in most stromal cells, as expected for CXCL12-abundant reticular (CAR) cells, so its dots are large across stromal clusters; colour shows where expression is highest.
- Display settings are stated in each figure legend.

---

## 11. Final scVI run and annotation

- The final scVI run on the 19,407 clean cells gave **13 clusters** (Leiden, resolution 1.0). Immune (PTPRC) and endothelial (PECAM1) markers are essentially absent from every cluster, consistent with successful doublet and contaminant removal.
- **Cell types were assigned by the author from marker-gene expression** (dot plots and top-ranked markers per cluster):

| scVI clusters | Cell type | Basis |
|---|---|---|
| 0, 1, 4 | Adipo-CAR | High LEPR, CXCL12 with ADIPOQ / LPL |
| 2, 3, 5 | Stromal / Osteo-CAR | CAR markers without the strong ADIPOQ / LPL profile; see note below |
| 6, 8 | Pre-osteoblast | LIMCH1, ANGPT4, ITGA8, ITGA9, WIF1, NPNT, RUNX2, DLX5 |
| 9, 10 | Osteoblast | SP7, COL1A1, IBSP, SPP1, BGLAP, IRX5, BAMBI, PTPRZ1, MMP16, RAMP1 |
| 7 | Fibroblast / articular chondrocyte | PRG4, CLEC3B, COMP |
| 12 | Fibroblast | PDGFRA high, LEPR / CXCL12 low |
| 11 | Smooth muscle | ACTA2 high |

- **Clusters 2, 3, 5:** their top marker genes did not separate them clearly from other CAR clusters. The Osteo-CAR label is assigned **by exclusion** (they lack the strong ADIPOQ / LPL profile of clusters 0, 1, 4) rather than by positive markers, and is provisional. Cluster 5 shows modest RUNX2 expression, consistent with osteo-priming.
- **No osteocytes:** SOST is not detected and DMP1 only at trace levels, as expected for cells released by enzymatic digestion.
- **Donor-dominated clusters remain:** cluster 7 is mostly from donor H21 and cluster 12 mostly from donor H23 (see `cluster_by_batch.csv`). Both have distinct marker profiles, but with one donor dominating, a donor-specific or technical contribution cannot be excluded.
- **These labels are not used to score the integration benchmark.** They were derived from scVI clusters, so using them as the yardstick would favour scVI. The benchmark uses lineage labels from marker-gene scores on the expression data, which are independent of any integration method.

---

## Pending

- Integration benchmark: Harmony vs RPCA vs CCA vs scVI on the clean cells, scored for batch mixing and biology conservation.
- Clustering resolution choice (clustree and stability).
- Comparison of these labels with the original authors' stromal labels, if available.
- Osteolineage trajectory (pre-osteoblast → osteoblast).
