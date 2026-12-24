# Analysis decisions log

This file records each analysis choice in this project, the reason for it, and the evidence behind it. Entries are in the order the decisions were made.

---

## 1. Datasets

| Dataset | Study | Role |
|---|---|---|
| GSE253355 | Bandyopadhyay et al., *Cell* 2024 | Main atlas: 12 donors, enriched non-hematopoietic bone marrow cells |
| GSE169396 | Qiu et al., *Aging* 2021 | External comparison: 4 donors, whole femoral head tissue digest |

**Donors:** GSE253355 has 12 hip-replacement patients with osteoarthritis (6 male, 6 female, age 52–74). GSE169396 has 4 hip-replacement patients (age 31–66) with osteoarthritis plus osteoporosis (1), osteopenia (2) or no BMD measurement (1). Neither study includes bone-healthy controls. Per-donor details and the comparisons they allow: `docs/donor_metadata.md`.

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
| 9 | Osteoblast | SP7, COL1A1, IBSP, SPP1, BGLAP, IRX5, BAMBI, MMP16, RAMP1 |
| 10 | Osteoblast/Early Osteocyte | Osteoblast markers with higher BAMBI, PTPRZ1 and RAMP1 than cluster 9 |
| 7 | Fibroblast / articular chondrocyte | PRG4, CLEC3B, COMP |
| 12 | Fibroblast | PDGFRA high, LEPR / CXCL12 low |
| 11 | Smooth muscle | ACTA2 high |

- **Clusters 2, 3, 5:** their top marker genes did not separate them clearly from other CAR clusters. The Osteo-CAR label is assigned **by exclusion** (they lack the strong ADIPOQ / LPL profile of clusters 0, 1, 4) rather than by positive markers, and is provisional. Cluster 5 shows modest RUNX2 expression, consistent with osteo-priming.
- **Early osteocyte features, no mature osteocytes:** cluster 10 shows higher BAMBI, PTPRZ1 and RAMP1 than the main osteoblast cluster (9), so it is labelled Osteoblast/Early Osteocyte. DMP1 and SOST are detected only at trace levels and do not clearly separate the two clusters in the final marker plots. Mature osteocytes are not captured, as expected for cells released by enzymatic digestion. In labels, "/" means the cluster carries features of both states.
- **Donor-dominated clusters remain:** cluster 7 is mostly from donor H21 and cluster 12 mostly from donor H23 (see `cluster_by_batch.csv`). Both have distinct marker profiles, but with one donor dominating, a donor-specific or technical contribution cannot be excluded.
- **These labels are not used to score the integration benchmark.** They were derived from scVI clusters, so using them as the yardstick would favour scVI. The benchmark uses lineage labels from marker-gene scores on the expression data, which are independent of any integration method.

---

## 12. Integration benchmark

**Design**
- Six versions of the cell coordinates, all on the same 19,407 cells and 13 batches: unintegrated PCA (baseline), Harmony, Seurat RPCA, Seurat CCA (all on LogNormalize), scVI (raw counts, its standard input), and SCT + Harmony.
- LogNormalize was used for the main Seurat runs to fit an 8 GB desktop. SCT + Harmony was added to check whether normalization changes the conclusion; SCTransform peaked near 6.7 GB and was run in a separate fresh session.
- **Scoring yardstick:** lineage labels from UCell marker-gene scores on the expression data (Stromal/CAR, Adipo-CAR, Pre-osteoblast, Osteoblast/Early Osteocyte, Fibroblast/Articular Chondrocyte, Smooth muscle cell), independent of any integration method. The Osteoblast/Early Osteocyte lineage is scored with osteoblast markers (e.g. SP7, BGLAP, IBSP) that remain expressed in early osteocytes; it covers late-stage osteoblasts and possibly early osteocytes. Cells whose top two lineage scores differed by < 0.02 were labelled "Ambiguous (no clear lineage)" and excluded from lineage scoring. These labels are a yardstick, not the cell-type annotation in section 11.
- **Metrics:** median iLISI (batch mixing), median cLISI (lineage mixing; 1 = lineages fully separate), and lineage silhouette averaged over 10 random 2,000-cell subsamples.

**Results**

| Method | iLISI (batch) | cLISI (lineage) |
|---|---|---|
| Unintegrated | 2.22 | 1.35 |
| Harmony | 4.17 | 1.38 |
| RPCA | 4.42 | 1.38 |
| CCA | 4.33 | 1.38 |
| scVI | 3.70 | 1.45 |
| SCT + Harmony | 4.11 | 1.43 |

- Every method increased batch mixing 1.7- to 2-fold compared with no integration (scVI 1.7-fold; the others 1.9- to 2.0-fold), while lineage mixing stayed close to the baseline. Differences between methods were small.
- The iLISI value expected if every neighbourhood matched overall batch proportions is 8.8. It is not a target here: donors differ in cell-type composition, so full mixing is neither expected nor desirable.
- Lineage silhouettes were near 0 for all methods (−0.005 to +0.009 on a −1 to +1 scale; 10 random subsamples per method, SD 0.002–0.005), as expected for a continuum of states (CAR → pre-osteoblast → osteoblast). Harmony, RPCA and CCA were slightly higher than scVI and the unintegrated baseline, by more than the subsampling variation, but the absolute difference (~0.01) is negligible, so silhouette is not used to rank methods.
- **Normalization:** SCT + Harmony scored close to LogNormalize + Harmony (iLISI 4.11 vs 4.17; cLISI 1.43 vs 1.38) with the same overall layout, so normalization choice made little difference.
- **Layouts:** all methods keep the pre-osteoblast → osteoblast continuum and a separate Fibroblast/Articular Chondrocyte island. RPCA splits the CAR population and the fibroblast island into more pieces than the other methods.
- **Known limitation of the yardstick:** a small group next to the Fibroblast/Articular Chondrocyte island is scored as Stromal/CAR in every method. It is the PDGFRA-high Fibroblast cluster from section 11 (scVI cluster 12, 393 cells): 81% of its cells were scored Stromal/CAR, because it lacks strong PRG4 / COMP and shares PDGFRA with the CAR marker set. It is ~2% of cells, so the scores are barely affected.
- **Ambiguous cells:** 3–8% of cells per batch had no clear lineage by marker scores.
- **Donor composition:** lineage proportions differ widely between batches (`02_lineage_by_batch.csv`). The osteolineage fraction (pre-osteoblast + osteoblast/early osteocyte) ranges from ~4–5% (H36, H41) to 37–54% (H21, H23, H24); Fibroblast/Articular Chondrocyte cells come mainly from H21 (20%) and GSE169396 (14%). This matches the donor colour pattern in the integrated UMAPs, where the osteolineage population is drawn mostly from H21, H23 and H24 and the CAR population mostly from H36, H38, H39 and H41. The pattern is therefore explained by differences in cell-type composition between samples, which integration should not remove; whether these reflect donor biology or differences in sampling and tissue processing cannot be determined from these data.

**Methods carried forward**
- **RPCA**, for its batch-mixing score and population separation.
- **scVI**, as a deep-learning model of raw counts, and because the scvi-tools framework will be used for planned work on other data types.
- **SCT + Harmony**, which matches the normalization of the original analysis and allows direct comparison with it.
- Key downstream results will be compared across the three, so conclusions do not rest on a single integration method.

---

## 13. Clustering resolution

**Evidence gathered** (each carried-forward method, Louvain clustering in Seurat, resolutions 0.2–1.6):
- **clustree** (visual inspection): scVI splits cleanly up to ~0.8 and RPCA up to ~1.2, with cells crossing between branches above these; SCT + Harmony shows crossings from low resolution.
- **Stability** (5 subsamples of 80% of cells; ARI against the full-data clusters): mostly 0.72–0.85 across 0.4–1.2 for all three methods, with overlapping error bars. scVI dropped to ~0.65 at 1.4–1.6.
- **Agreement between methods** (cluster-level ARI): 0.25–0.53, generally highest at low resolution.
- **Concordance with the cell-type annotation** (share of cells whose cluster's majority cell type matches their own label): scVI 92–93%, RPCA 83%, SCT + Harmony 71–72%. The annotation was made on scVI clusters, so this favours scVI.
- **Cell-type-level agreement between methods** (each cell labelled by its cluster's majority cell type): ARI 0.44–0.61, higher than at cluster level. The methods agree more on cell types than on cluster boundaries.

**Decision: resolution 1.0 for all three methods** (RPCA 17, scVI 16, SCT + Harmony 20 clusters). This matches the resolution of the original analysis. **Cell-type-level conclusions were insensitive to the choice between 0.8 and 1.0:** concordance and cell-type-level agreement changed by about 1 percentage point or less, apart from a drop from 0.47 to 0.44 in scVI vs SCT + Harmony agreement.

**What the methods agree and disagree on**
- The osteolineage (pre-osteoblast → osteoblast → osteoblast/early osteocyte) and the fibroblast populations form clean clusters in all methods.
- Much of the disagreement involves the boundary between Adipo-CAR and Stromal/Osteo-CAR, the boundary assigned by exclusion in section 11 (judged from the cell-type-by-cluster tables, not separately quantified). Whether these two groups are discrete states or part of a continuum would need trajectory or similar analysis and is not claimed here.
- RPCA subdivides Adipo-CAR into several clusters, each 81–95% Adipo-CAR, and has three mixed clusters (cell counts and donor shares measured at resolution 0.8; the same three clusters appear at 1.0): one on the CAR-subtype boundary (1,702 cells), one combining smooth muscle and CAR cells (264 cells; scVI separates smooth muscle cleanly) and one combining osteolineage and fibroblast/articular cells (184 cells, with GSE169396 cells enriched about fivefold). Each draws on many donors and none is dominated by a single batch, so none appears to be a single-batch artifact.
- SCT + Harmony mixes the two CAR subtypes in most of its CAR clusters at both resolutions, so this reflects its embedding rather than the resolution.

- **THY1-high Adipo-CAR:** at resolution 1.0, both RPCA (clusters 2 and 11) and scVI (clusters 2 and 6) separate THY1-high Adipo-CAR clusters from ADIPOQ / LPL-high ones (RPCA cluster 4, scVI cluster 1), seen in the per-method marker dot plots. Two methods finding the same split makes it worth testing; whether it is a distinct cell state has not been tested.

**All three methods are carried forward**, with results compared across them.

---

## 14. Comparison with the published mesenchymal subsets

**Purpose:** a check of how this project's scVI clusters (resolution 1.0) correspond to the mesenchymal subsets described by Bandyopadhyay et al. (*Cell* 2024; PMID 38714197): Adipo-MSC, THY1+ MSC, Osteo-MSC, Osteoblast, APOD+ MSC, Fibro-MSC and VSMC. **No cells were relabelled.**

**Method:** a dot plot of the paper's marker genes (its Figure 2B and S3B), and UCell scores for each subset's defining genes, averaged per cluster and compared after scaling within each subset. Raw scores are not compared between gene sets, because broadly expressed sets score high in every cluster.

**What corresponds** (from the scaled scores and the dot plot):
- **Adipo-CAR** clusters match **Adipo-MSC** (LPL, PPARG, CXCL12, LEPR); one Adipo-CAR cluster matches **THY1+ MSC** (THY1, LBP), reproducing the published THY1+ subset in an independent analysis.
- **Pre-osteoblast** clusters match **Osteo-MSC** (RUNX2, NCAM1); **Osteoblast** and **Osteoblast/Early Osteocyte** match **Osteoblast** (SP7, IBSP, BGLAP, SPP1).
- **Smooth muscle cell** matches **VSMC** (ACTA2, MYH11).
- The **Fibroblast/Articular Chondrocyte** clusters carry the **Fibro-MSC** signature (PDPN, HAS1, DPT, NT5E, CSPG4) as well as PRG4 / COMP, which the paper's marker panel does not include. Whether PRG4 / COMP reflect cells from near the joint surface, or are also expressed by Fibro-MSC, is not determined here.
- **APOD+ MSC genes:** GSN and DCN are detected in every cluster; only **APOD** is strongly expressed, and only in two clusters: the **Fibroblast** cluster (mostly donor H23; also CD34 and DPT) and one **Stromal/Osteo-CAR** cluster. The contrast in the APOD+ score therefore comes mainly from APOD itself, so the score is read as "APOD-high", not as evidence for a distinct APOD+ subset.
- Two Stromal/Osteo-CAR clusters match no published subset clearly (best scaled score below 0.5 SD), consistent with that label having been assigned by exclusion.

**Interpretation of APOD / GSN / DCN (author's note):** together these genes may mark a cell **state** involving cytoskeletal rearrangement, downstream of stable progenitor CAR cells, rather than a distinct progenitor type, unless progenitors also express them. A high score for this gene set is therefore not taken as identifying a cell type.

**Agreement with the paper's sample-level findings:** the paper's per-donor subset frequencies (its Figure S3C) show the same donor pattern as this project's lineage composition (osteolineage-rich H21, H23, H24; CAR-dominated H36, H41). The paper also removed a low-RNA MSC group on QC grounds, as this project did independently.

---

## Pending

- Marker genes for each method's clusters at resolution 1.0, including the THY1-high vs ADIPOQ / LPL-high Adipo-CAR split.
- Osteolineage trajectory (pre-osteoblast → osteoblast).
