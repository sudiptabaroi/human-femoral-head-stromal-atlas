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
| **GSE253355** | Bandyopadhyay et al., *Cell* 2024 | Human femoral head bone marrow; enriched non-hematopoietic cells with annotated stromal subtypes | Annotated stromal reference |
| **GSE169396** | Qiu et al., *Aging* 2021 | Human femoral head tissue cells from 4 donors | Small external comparison from an independent lab and protocol |

Only **mesenchymal lineage cells** are kept: **19,407 cells** after QC, doublet removal and removal of low-quality clusters (19,073 GSE253355 · 334 GSE169396).
Every filtering and design choice, with its evidence, is recorded in [`docs/analysis_decisions.md`](docs/analysis_decisions.md).
All data are public and de-identified; original studies are credited in [References](#references).

---

## Analysis plan

1. **QC per dataset**: thresholds matched to each study's sequencing depth ✅
2. **Subset to mesenchymal lineage**: CAR / stromal, osteoprogenitor and osteoblast-lineage cells ✅
3. **Doublet detection**: scDblFinder per sample on all cell types, before subsetting; confirmed two marker-suspected doublet clusters (~80% doublets each) ✅
4. **Integration benchmark**: Harmony vs Seurat RPCA vs CCA (CPU), plus **scVI on GPU** (Google Colab), all using the same 13-batch design. Scored with batch-mixing and biology-conservation metrics (LISI, silhouette)
5. **Clustering resolution choice**: clustree and cluster stability across resolutions, with a documented rationale for the final resolution
6. **Reference-based annotation**: transfer Bandyopadhyay stromal labels onto Qiu cells; check agreement against marker genes
7. **Stromal fate programs**: UCell module scores for osteogenic vs adipogenic programs; Slingshot trajectory along pre-osteoblast → transitional → mature osteoblast
8. **Donor-level variation**: pseudobulk across the 12 GSE253355 donors (if donor age / sex metadata allow)
9. **Interactive app**: R Shiny explorer for gene lookup, UMAPs, dot and violin plots

---

## Key results

*To be added as analysis is completed: one figure and one sentence per finding.*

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
├── app/             # R Shiny explorer
├── env/             # renv lockfile / Python requirements
└── docs/            # methods notes, Claude Code workflow log
```

---

## How to reproduce

```bash
git clone https://github.com/sudiptabaroi/human-femoral-head-stromal-atlas.git
cd human-femoral-head-stromal-atlas
# Scripts are numbered and run in order; see each script's header for inputs and outputs.
Rscript scripts/01_doublets_cleanup.R
```

- R steps run on a standard desktop (8 GB RAM, CPU only).
- The scVI step runs in `notebooks/` on Google Colab (free GPU tier).

---

## AI-assisted workflow

Parts of this analysis were run with **Claude Code** as an agentic assistant. Prompts, project instructions (CLAUDE.md) and run logs are in `docs/`. Every agent-generated result was checked against a manual analysis, and discrepancies are documented.

---

## Tools

R (Seurat v5, Harmony, scDblFinder, DESeq2, UCell, Slingshot, clustree, Shiny) · Python (scanpy, scvi-tools) · Google Colab · Git · Claude Code

---

## References

- Bandyopadhyay S, et al. Mapping the cellular biogeography of human bone marrow niches using single-cell transcriptomics and proteomic imaging. *Cell*, 2024. doi:10.1016/j.cell.2024.04.013. GEO: GSE253355
- Qiu X, et al. *(verify author initials)* Single-cell RNA sequencing of human femoral head in vivo. *Aging (Albany NY)*, 2021. doi:10.18632/aging.203124. GEO: GSE169396

---

## Contact

[LinkedIn](#) · [GitHub](https://github.com/sudiptabaroi)
