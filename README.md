# Human Femoral Head Stromal Atlas

**Integrating two public single-cell datasets to map mesenchymal lineage cells in human bone and marrow**

**Author:** Sudipta Baroi, PhD
**Status:** In progress

---

## Question

How consistent are mesenchymal (stromal, osteoprogenitor, osteoblast-lineage) cell types across independent human femoral head datasets, and which integration and annotation choices give a trustworthy combined atlas?

---

## Data

| Dataset | Study | What it contains | Role here |
|---|---|---|---|
| **GSE253355** | Bandyopadhyay et al., *Cell* 2024 | Femoral head bone marrow from 12 hip-replacement patients with osteoarthritis (6 male, 6 female, age 52–74) | Main atlas |
| **GSE169396** | Qiu et al., *Aging* 2021 | Femoral head tissue from 4 hip-replacement patients (2 male, 2 female, age 31–66; osteoarthritis with osteoporosis or osteopenia, one without BMD) | Small external comparison from an independent lab and protocol |

Only **mesenchymal lineage cells** are kept: **19,407 cells** after QC, doublet removal and removal of low-quality clusters (19,073 GSE253355 · 334 GSE169396).
Every filtering and design choice, with its evidence, is recorded in [`docs/analysis_decisions.md`](docs/analysis_decisions.md). Per-donor details (sex, age, diagnosis) and the comparisons they allow are in [`docs/donor_metadata.md`](docs/donor_metadata.md).

**Note:** all donors in both studies had osteoarthritis and underwent hip replacement, so neither dataset includes bone-healthy controls.
All data are public and de-identified; original studies are credited in [References](#references).

---

## Analysis plan

1. **QC per dataset**: thresholds matched to each study's sequencing depth ✅
2. **Subset to mesenchymal lineage**: CAR / stromal, osteoprogenitor and osteoblast-lineage cells ✅
3. **Doublet detection**: scDblFinder per sample on all cell types, before subsetting; confirmed two marker-suspected doublet clusters (~80% doublets each) ✅
4. **Integration benchmark**: Harmony, Seurat RPCA, Seurat CCA, scVI (GPU, Google Colab) and SCT + Harmony against an unintegrated baseline, all on the same cells and 13-batch design; scored for batch mixing and lineage conservation ✅
5. **Clustering resolution**: clustree, subsampling stability, agreement between methods and concordance with the cell-type annotation; resolution 1.0 chosen for all three carried-forward methods ✅
6. **Annotation**: marker-based cell-type labels, compared with the marker signatures of the published mesenchymal subsets (Bandyopadhyay et al. 2024); cells were not relabelled ✅
7. **Osteolineage trajectory**: CytoTRACE2 potency to choose the starting point, Slingshot lineages and pseudotime, tradeSeq for genes changing along the lineages (run on a home Linux server) ✅
8. **Stromal fate programs**: UCell module scores for osteogenic vs adipogenic programs
9. **Donor-level variation**: pseudobulk across the 12 GSE253355 donors, with age as a continuous variable
10. **Interactive app**: R Shiny explorer for gene lookup, UMAPs, dot and violin plots

---

## Key results

### 1. Integration benchmark

![Benchmark metrics](results/figures/02_benchmark_metrics.png)

- All five integration approaches **increased batch mixing 1.7- to 2-fold** (median iLISI 3.7–4.4, vs 2.2 without integration) while **lineage mixing stayed close to the baseline** (median cLISI 1.35–1.45; 1 = lineages fully separate). Differences between methods were small.
- Changing the normalization (SCTransform instead of LogNormalize, both with Harmony) made little difference.
- Every method kept pre-osteoblasts, osteoblasts and osteoblast/early osteocytes in neighbouring regions of the map, and a separate fibroblast/articular chondrocyte population.

![UMAPs by lineage](results/figures/02_umap_by_lineage.png)

- Samples differ widely in cell-type composition (osteolineage cells range from ~4% to ~54% of a sample's cells), so integrated maps still show donor-enriched regions. This pattern is largely explained by composition, which integration should not remove; whether the composition differences are biological or come from sampling and tissue processing cannot be told from these data.
- **Carried forward:** RPCA, scVI and SCT + Harmony; key downstream results will be compared across all three.
- Lineage colours here are marker-score labels used to score the benchmark, not the final cell-type annotation. Full details, limitations and numbers: [`docs/analysis_decisions.md`](docs/analysis_decisions.md) (sections 11–12).

UMAPs coloured by batch: [`results/figures/02_umap_by_batch.png`](results/figures/02_umap_by_batch.png)

### 2. Clustering resolution

![Resolution summary](results/figures/03_resolution_summary.png)

- Clusters were reasonably stable across a broad middle range of resolutions (ARI ~0.72–0.85 when 20% of cells are left out). Resolution 1.0 was chosen for all three methods.
- Cell-type-level conclusions were insensitive to the choice between resolution 0.8 and 1.0.
- The three methods agree more on cell types than on exact cluster boundaries. Much of the disagreement involves the boundary between Adipo-CAR and Stromal/Osteo-CAR.
- Cell-type make-up of each method's clusters: [`results/figures/03b_cluster_celltype_composition.png`](results/figures/03b_cluster_celltype_composition.png).
- Details: [`docs/analysis_decisions.md`](docs/analysis_decisions.md) (section 13); cluster trees in `results/figures/03_clustree_*.png`.

### 3. Cell types

![UMAP by cell type](results/figures/03b_umap_celltype.png)

![Marker genes by cell type](results/figures/03b_dotplot_celltype.png)

- Cell types were assigned by the author from marker-gene expression on the scVI clusters.
- The osteolineage runs from pre-osteoblasts to osteoblasts and a small Osteoblast/Early Osteocyte population, distinguished from the main osteoblast population by higher BAMBI, PTPRZ1 and RAMP1 (DMP1 and SOST only at trace levels). Mature osteocytes are not captured, as expected after enzymatic digestion.
- "Stromal/Osteo-CAR" is assigned by exclusion (CAR cells without the strong ADIPOQ / LPL profile of Adipo-CAR) and is provisional.
- One fibroblast population and one fibroblast/articular chondrocyte population are each drawn mainly from a single donor's sample; see `docs/analysis_decisions.md` (section 11).

### 4. The three integrations side by side

![UMAPs of the three methods](results/figures/03c_umap_methods.png)

- Top row: the same cell-type labels on each method's map. Bottom row: each method's own clusters at resolution 1.0.
- Marker genes for each method's clusters, so they can be judged on their own terms rather than only against the scVI-based labels: [RPCA](results/figures/03c_dotplot_RPCA.png) · [scVI](results/figures/03c_dotplot_scVI.png) · [SCT + Harmony](results/figures/03c_dotplot_SCT_Harmony.png).
- Both RPCA and scVI split Adipo-CAR cells into an ADIPOQ / LPL-high subset and a THY1-high subset. The THY1-high cells correspond to the published THY1+ MSC subset (section 5).

### 5. Comparison with the published mesenchymal subsets

![Published marker panel by cluster](results/figures/04_published_markers_dotplot.png)

- Each scVI cluster was compared with the mesenchymal subsets of Bandyopadhyay et al. 2024 through their published marker genes (Fig 2B / S3B), using a dot plot and gene-set scores scaled within each subset. **No cells were relabelled.**
- Adipo-CAR clusters match Adipo-MSC, and one matches THY1+ MSC (THY1, LBP); pre-osteoblasts match Osteo-MSC; osteoblasts match Osteoblast; the smooth muscle cluster matches VSMC.
- The Fibroblast/Articular Chondrocyte clusters carry the Fibro-MSC signature (PDPN, HAS1, DPT, NT5E) as well as PRG4 / COMP, which the published panel does not include.
- Of the APOD+ MSC genes, GSN and DCN are detected in every cluster; only APOD is strongly expressed, in two clusters. A high score for this gene set is read as "APOD-high", not as a distinct subset.
- Scores per subset: [`results/figures/04_published_subset_scores.png`](results/figures/04_published_subset_scores.png). Details: [`docs/analysis_decisions.md`](docs/analysis_decisions.md) (section 14).

### 6. Osteolineage trajectory

![Slingshot lineages](results/figures/05_trajectory_lineages_umap.png)

- **Cells:** 15,011 cells from the CAR, pre-osteoblast, osteoblast and osteoblast/early osteocyte clusters (the THY1+ MSC-like, fibroblast and smooth muscle clusters were left out).
- **Starting point:** chosen from the data. One Adipo-CAR cluster (6) had the highest median CytoTRACE2 potency score, and was the highest of the three CAR clusters checked in 9 of 13 batches; differences between the other clusters were modest. A wider start (two Adipo-CAR clusters) gave the same lineages.
- **Lineages:** Slingshot ordered the clusters Adipo-CAR → Stromal/Osteo-CAR (one cluster) → Pre-osteoblast → Osteoblast → Osteoblast/Early Osteocyte, with a second branch ending at another pre-osteoblast cluster. Three short side branches to other CAR clusters were less stable and are not interpreted as fates.
- **No adipocyte branch is expected:** mature adipocytes do not survive cell isolation.
- Pseudotime is an ordering inferred from one snapshot of cells, starting from a chosen root; arrows show that order, not observed movement.

![CytoTRACE2](results/figures/05_cytotrace2_umap_violin.png)

![Top genes along lineage 1](results/figures/05_tradeseq_heatmap_lineage1.png)

- **tradeSeq** (8 knots, batch as covariate, 1,644 of 2,000 genes with a converged fit): **663 genes** differ between the start and end of the main lineage (FDR < 0.05; 456 higher at the start, 207 higher at the end).
- Genes fall into three broad phases: high near the starting point and falling (e.g. SFRP1, IGF1, RORA); peaking in the CAR clusters (e.g. CXCL12, VCAN, PAPPA, APOE); and rising toward the osteoblast end (e.g. IBSP, CADM1, then SPARC, SERPINF1, COL1A1, COL1A2).

![Published markers along the lineages](results/figures/05_tradeseq_published_markers_curves.png)

- The published marker panel, fixed before these results, follows the expected order. APOD, GSN and DCN peak together at the position of the APOD-high Stromal/Osteo-CAR cluster.
- **Limits:** the association test could not be computed for most genes and is supplementary only; genes confined to small parts of the path more often failed to converge; with this many cells, a significant result does not mean a large change; sharp peaks partly reflect clusters lying close together in pseudotime.
- More figures: [pseudotime per lineage](results/figures/05_trajectory_pseudotime_umap.png) · [top genes higher at the start and end](results/figures/05_tradeseq_top_genes_curves.png). Tables: `results/tables/05_*`. Details and all numbers: [`docs/analysis_decisions.md`](docs/analysis_decisions.md) (section 15).

---

## Repository structure

```
├── README.md
├── data/            # not committed; download scripts only
├── scripts/         # numbered R scripts, run in order
├── notebooks/       # Google Colab notebooks (scVI integration on GPU)
├── results/
│   ├── figures/
│   └── tables/
├── app/             # R Shiny explorer (planned)
├── env/             # environment record for the trajectory steps
└── docs/            # analysis decisions log
```

---

## How to reproduce

```bash
git clone https://github.com/sudiptabaroi/human-femoral-head-stromal-atlas.git
cd human-femoral-head-stromal-atlas
# Scripts are numbered and run in order; see each script's header for inputs and outputs.
Rscript scripts/01_doublets_cleanup.R
Rscript scripts/02_integrate_benchmark.R
Rscript scripts/02b_sct_harmony_check.R
Rscript scripts/02c_benchmark_figures.R
Rscript scripts/03_clustering_resolution.R
Rscript scripts/03b_annotation_figures.R
Rscript scripts/03c_method_comparison_figures.R
Rscript scripts/04_published_taxonomy_check.R
# Trajectory (05b, 05c, 05e, 05f, 05h ran on a Linux server; see env/README.md)
Rscript scripts/05a_export_osteolineage.R
Rscript scripts/05b_cytotrace2.R
Rscript scripts/05c_slingshot.R
Rscript scripts/05d_trajectory_figures.R
Rscript scripts/05e_tradeseq_knots.R
Rscript scripts/05f_tradeseq_fit.R
Rscript scripts/05h_tradeseq_extra_markers.R
Rscript scripts/05g_tradeseq_figures.R
```

- R steps up to 05a and the figure scripts are written for a standard desktop (developed on 8 GB RAM, CPU only). The trajectory steps ran on a home Linux server (4 cores, 11 GB RAM); CytoTRACE2 needed about 8 GB.
- The scVI step runs in `notebooks/` on Google Colab (free GPU tier).
- `01_doublets_cleanup.R` starts from intermediate objects built from the GEO downloads; a script that rebuilds these from the raw GEO files will be added.

---

## AI-assisted workflow

AI assistance (Claude) was used to draft code and documentation. All analysis was run, inspected and interpreted by the author, and every analysis decision is recorded with its evidence in `docs/analysis_decisions.md`.

---

## Tools

**Used so far:** R (Seurat v5, SCTransform, Harmony, scDblFinder, UCell, lisi, clustree, mclust, CytoTRACE2, Slingshot, tradeSeq, ggplot2) · Python (scanpy, scvi-tools) · Google Colab (GPU) · Linux server with conda · Git

**Planned:** DESeq2 (pseudobulk), Shiny

---

## References

- Bandyopadhyay S, et al. Mapping the cellular biogeography of human bone marrow niches using single-cell transcriptomics and proteomic imaging. *Cell*, 2024. doi:10.1016/j.cell.2024.04.013. GEO: GSE253355
- Qiu X, et al. Single-cell RNA sequencing of human femoral head in vivo. *Aging (Albany NY)*, 2021. doi:10.18632/aging.203124. GEO: GSE169396

---

## Contact

[LinkedIn](#) · [GitHub](https://github.com/sudiptabaroi)
