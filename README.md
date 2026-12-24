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
6. **Annotation**: marker-based cell-type labels, checked against the original authors' stromal labels where these are available
7. **Stromal fate programs**: UCell module scores for osteogenic vs adipogenic programs; Slingshot trajectory along pre-osteoblast → transitional → mature osteoblast
8. **Donor-level variation**: pseudobulk across the 12 GSE253355 donors (if donor age / sex metadata allow)
9. **Interactive app**: R Shiny explorer for gene lookup, UMAPs, dot and violin plots

---

## Key results

### 1. Integration benchmark

![Benchmark metrics](results/figures/02_benchmark_metrics.png)

- All five integration approaches **increased batch mixing 1.7- to 2-fold** (median iLISI 3.7–4.4, vs 2.2 without integration) while **lineage mixing stayed close to the baseline** (median cLISI 1.35–1.45; 1 = lineages fully separate). Differences between methods were small.
- Changing the normalization (SCTransform instead of LogNormalize, both with Harmony) made little difference.
- Every method kept the pre-osteoblast → osteoblast/early osteocyte continuum and a separate fibroblast/articular chondrocyte population.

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
- Both RPCA and scVI split Adipo-CAR cells into an ADIPOQ / LPL-high subset and a THY1-high subset. Whether the THY1-high cells form a distinct state has not yet been tested.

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
├── env/             # environment files (planned)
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
```

- R steps are written for a standard desktop (developed on 8 GB RAM, CPU only).
- The scVI step runs in `notebooks/` on Google Colab (free GPU tier).
- `01_doublets_cleanup.R` starts from intermediate objects built from the GEO downloads; a script that rebuilds these from the raw GEO files will be added.

---

## AI-assisted workflow

AI assistance (Claude) was used to draft code and documentation. All analysis was run, inspected and interpreted by the author, and every analysis decision is recorded with its evidence in `docs/analysis_decisions.md`.

---

## Tools

**Used so far:** R (Seurat v5, SCTransform, Harmony, scDblFinder, UCell, lisi, clustree, mclust, ggplot2) · Python (scanpy, scvi-tools) · Google Colab (GPU) · Git

**Planned:** Slingshot, DESeq2, Shiny

---

## References

- Bandyopadhyay S, et al. Mapping the cellular biogeography of human bone marrow niches using single-cell transcriptomics and proteomic imaging. *Cell*, 2024. doi:10.1016/j.cell.2024.04.013. GEO: GSE253355
- Qiu X, et al. Single-cell RNA sequencing of human femoral head in vivo. *Aging (Albany NY)*, 2021. doi:10.18632/aging.203124. GEO: GSE169396

---

## Contact

[LinkedIn](#) · [GitHub](https://github.com/sudiptabaroi)
