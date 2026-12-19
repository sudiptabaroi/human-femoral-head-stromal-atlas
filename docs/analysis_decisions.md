# Analysis decisions log

This file records each analysis choice in this project, the reason for it, and the evidence behind it. Entries are in the order the decisions were made.

---

## 1. Datasets

| Dataset | Study | Role |
|---|---|---|
| GSE253355 | Bandyopadhyay et al., *Cell* 2024 | Main atlas: 12 donors, enriched non-hematopoietic bone marrow cells |
| GSE169396 | Qiu et al., *Aging* 2021 | External comparison: 4 donors, whole femoral head tissue digest |

**Why these two:** both profile human femoral head, so tissue source is matched, but they differ in lab, enrichment strategy and sequencing depth. That makes them a realistic integration test.

**Known difference between studies:** Qiu et al. report about 1,035 genes detected per cell on average. Bandyopadhyay cells are roughly three times more complex. This depth difference is a technical factor that can separate the studies independently of biology. It is considered when interpreting where Qiu cells fall.

---

## 2. Quality control: per dataset, before merging

- QC metrics (genes per cell, UMIs per cell, mitochondrial %) were inspected **separately for each dataset** before combining, because the two studies differ strongly in depth.
- **Dataset-specific thresholds** were set from each dataset's own distribution:

| Dataset | Genes per cell | Mitochondrial % | Reasoning |
|---|---|---|---|
| GSE253355 | > 500 and < 7,000 | < 15% | Deeper sequencing: higher floor; tighter mitochondrial limit |
| GSE169396 | > 200 and < 3,000 | < 20% | Shallower sequencing (~1,000 genes/cell): lower floor and ceiling; slightly more lenient mitochondrial limit to avoid losing too many cells |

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
- Working approach: keep only raw counts, metadata and embeddings for daily work (a "lean" object, 3.85 GB → ~1 GB in memory).
- Doublet detection is run **one sample at a time** from per-sample count files, so peak memory stays low.

---

## 5. scVI integration (GPU, Google Colab)

- **Model:** scVI, 30 latent dimensions, 2 layers, negative binomial likelihood, up to 400 epochs with early stopping. Trained on a T4 GPU.
- **Training check:** training and validation loss fell steeply, then plateaued in parallel with a small, stable gap, so there was no sign of overfitting.
- **Highly variable genes selected per dataset, not per sample.** Per-sample selection failed: the smallest samples (66–250 cells) gave unstable smoothing fits. Genes detected in fewer than 10 cells were removed first. Batch correction during training still used sample identity.

---

## 6. Comparing scVI clusters with the earlier Harmony clusters

- Distinct populations were preserved across both methods (earlier clusters 16, 9 and 25 each mapped mainly to one scVI cluster).
- The large central stromal population was divided differently by the two methods: scVI split it more finely. Marker genes were used to judge these splits.
- Most Qiu cells fell within shared clusters. One small cluster (23 cells) was almost entirely Qiu.

**Donor-enriched clusters:**

| scVI cluster | Dominant donor | Share | Interpretation |
|---|---|---|---|
| 4 | H23 | 65% | Normal QC, no distinct markers, so likely a donor-specific state. Kept and flagged. |
| 15 | H23 | 87% | Same as cluster 4. Kept and flagged. |
| 7 | H21 | 63% | Distinct fibroblast / surface signature (PRG4, CLEC3B, COMP), so likely real biology. Kept. |

---

## 7. Doublet detection

- **Tool:** scDblFinder, run **per sample on all cell types, before subsetting**. Detecting a stromal + immune doublet requires real immune cells to be present, so running it on the mesenchymal subset alone would miss exactly these cases.
- Doublet rates per sample: **8–12%**, typical for 10x runs at these cell numbers.
- About **2,800 of 23,798** mesenchymal cells (~12%) were called doublets that earlier QC had not removed.

**Independent confirmation:** two clusters already suspected from marker genes were confirmed by doublet scores.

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
- CXCL12 is detected in most stromal cells, as expected for CXCL12-abundant reticular (CAR) cells. A minimum expression cutoff is used when dot size should reflect strong expression rather than any detection.
- Exact display settings are stated in each figure legend.

---

## Pending

- Integration benchmark: Harmony vs RPCA vs CCA vs scVI on the clean cells, scored for batch mixing and biology conservation.
- Final scVI run on the clean cells with the 13-batch definition.
- Clustering resolution choice (clustree and stability).
- Reference-based annotation and osteolineage trajectory (pre-osteoblast → transitional → mature osteoblast).
