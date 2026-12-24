#!/usr/bin/env Rscript
# ============================================================
# 02_integrate_benchmark.R
# Purpose : Compare four integration methods on the clean
#           mesenchymal cells, using the same 13-batch design:
#             Harmony, Seurat RPCA, Seurat CCA (run here)
#             scVI (trained on GPU in notebooks/04_scvi_integration.ipynb)
#           Harmony, RPCA and CCA share one normalised PCA input; scVI
#           models raw counts of its own variable genes (its standard input).
#           Each method is scored for
#             - batch mixing        (iLISI: higher = better mixed)
#             - biology conservation (cLISI: closer to 1 = better)
#             - silhouette by lineage, with subsampling uncertainty (table only;
#               near 0 is expected for a continuum of cell states)
# Input   : seu_mesenchymal_clean.rds   (from 01_doublets_cleanup.R)
#           scvi_latent.csv             (from the scVI notebook, clean run)
# Output  : results/tables/02_*.csv (final figures: 02c_benchmark_figures.R)
#           seu_mesenchymal_integrated.rds (working folder, not committed)
# Memory  : written for an 8 GB desktop; ~19,400 cells
# ============================================================

# ---- 0. Packages (first run only) ---------------------------
# install.packages(c("harmony", "mclust", "patchwork", "remotes"))
# BiocManager::install("UCell")
# remotes::install_github("immunogenomics/lisi")

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(UCell)
  library(lisi)
  library(cluster)
  library(ggplot2)
  library(patchwork)
})

WORK <- Sys.getenv("WORK_DIR", "path/to/working_data")
FIG  <- "results/figures"
TAB  <- "results/tables"
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)
set.seed(42)

# ---- 1. Load the clean object -------------------------------
seu <- readRDS(file.path(WORK, "seu_mesenchymal_clean.rds"))
DefaultAssay(seu) <- "RNA"
print(table(seu$batch))           # 12 GSE253355 donors + 1 pooled GSE169396 batch

# ---- 2. Shared preprocessing (identical for every method) ---
# LogNormalize instead of SCTransform: lighter on memory, and the same
# normalized input goes into all three Seurat-side methods.
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$batch)
seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu, nfeatures = 2000)
seu <- ScaleData(seu)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
gc()

# ---- 3. Integration methods ---------------------------------
# Each writes a new reduction; the PCA input is the same for all.
seu <- IntegrateLayers(seu, method = HarmonyIntegration,
                       orig.reduction = "pca", new.reduction = "harmony_new",
                       verbose = FALSE); gc()
seu <- IntegrateLayers(seu, method = RPCAIntegration,
                       orig.reduction = "pca", new.reduction = "rpca",
                       verbose = FALSE); gc()
seu <- IntegrateLayers(seu, method = CCAIntegration,
                       orig.reduction = "pca", new.reduction = "cca",
                       verbose = FALSE); gc()

seu[["RNA"]] <- JoinLayers(seu[["RNA"]])

# scVI: latent space from the clean-cell GPU run
lat <- read.csv(file.path(WORK, "scvi_latent.csv"), row.names = 1)
stopifnot(all(colnames(seu) %in% rownames(lat)))     # must be the CLEAN scVI run
lat <- as.matrix(lat[colnames(seu), ])
seu[["scvi"]] <- CreateDimReducObject(embeddings = lat, key = "scVI_", assay = "RNA")

methods <- c(Unintegrated = "pca", Harmony = "harmony_new",
             RPCA = "rpca", CCA = "cca", scVI = "scvi")

# ---- 4. Lineage labels, independent of any integration -------
# Labels come from marker-gene scores on the expression data itself,
# so no method is judged against labels it produced.
# Categories follow the author's cell-type annotation (docs/analysis_decisions.md,
# section 11), at lineage level; the scores are computed from expression only.
lineage_sets <- list(
  StromalCAR      = c("LEPR", "CXCL12", "PDGFRA"),
  AdipoCAR        = c("ADIPOQ", "LPL", "LEPR", "CXCL12"),
  PreOsteoblast   = c("LIMCH1", "ANGPT4", "ITGA8", "ITGA9", "WIF1", "NPNT", "RUNX2", "DLX5"),
  Osteoblast      = c("SP7", "IBSP", "SPP1", "BGLAP", "IRX5", "BAMBI", "PTPRZ1",
                      "BMP3", "MMP16", "RAMP1"),
  FibroArticular  = c("PRG4", "CLEC3B", "COMP"),
  SmoothMuscleCell = c("ACTA2", "TAGLN", "MYH11", "CNN1")
)
lineage_sets <- lapply(lineage_sets, function(g) intersect(g, rownames(seu)))
seu <- AddModuleScore_UCell(seu, features = lineage_sets, name = "_UCell")

score_cols <- paste0(names(lineage_sets), "_UCell")
S <- as.matrix(seu@meta.data[, score_cols])
top  <- apply(S, 1, max)
sec  <- apply(S, 1, function(x) sort(x, decreasing = TRUE)[2])
lab  <- names(lineage_sets)[max.col(S, ties.method = "first")]
lab[(top - sec) < 0.02] <- "Ambiguous"                   # low-confidence cells
seu$lineage <- lab
print(table(seu$lineage))
write.csv(as.data.frame(table(lineage = seu$lineage)),
          file.path(TAB, "02_lineage_label_counts.csv"), row.names = FALSE)

# ---- 5. UMAP + clustering per method ------------------------
for (m in names(methods)) {
  red <- methods[[m]]
  seu <- RunUMAP(seu, reduction = red, dims = 1:30,
                 reduction.name = paste0("umap_", m), verbose = FALSE)
  seu <- FindNeighbors(seu, reduction = red, dims = 1:30, verbose = FALSE)
  seu <- FindClusters(seu, resolution = 0.8, verbose = FALSE,
                      cluster.name = paste0("clusters_", m))
  gc()
}

# ---- 6. Scoring ---------------------------------------------
labelled <- seu$lineage != "Ambiguous"

score_method <- function(m) {
  emb  <- Embeddings(seu, methods[[m]])[, 1:30]
  meta <- seu@meta.data[, c("batch", "lineage")]

  # iLISI on all cells; cLISI on confidently labelled cells only, so that
  # 'Ambiguous' neighbours do not inflate it (neighbour-based, memory-friendly)
  Lb <- compute_lisi(emb, meta, "batch", perplexity = 30)
  Ll <- compute_lisi(emb[labelled, ], meta[labelled, ], "lineage", perplexity = 30)

  # Silhouette on a 3,000-cell subsample (a full distance matrix would not fit in RAM)
  idx <- sample(which(labelled), min(3000, sum(labelled)))
  d   <- dist(emb[idx, ])
  sil_bio   <- mean(silhouette(as.integer(factor(seu$lineage[idx])), d)[, 3])
  sil_batch <- mean(silhouette(as.integer(factor(seu$batch[idx])),   d)[, 3])

  data.frame(method       = m,
             iLISI_batch  = median(Lb$batch),    # higher = better mixing (max = 13 batches, unreachable with unequal batch sizes)
             cLISI_label  = median(Ll$lineage),  # closer to 1 = lineages kept apart
             sil_lineage  = sil_bio,                      # higher = lineages well separated
             sil_batch    = sil_batch,                    # closer to 0 or below = batches not separated
             n_clusters   = length(unique(seu[[paste0("clusters_", m)]][, 1])))
}

bench <- do.call(rbind, lapply(names(methods), score_method))
print(bench, digits = 3)
write.csv(bench, file.path(TAB, "02_integration_benchmark.csv"), row.names = FALSE)

# ---- 7. Supporting tables ------------------------------------
# All figures for this step are drawn by 02c_benchmark_figures.R.

# Silhouette by lineage, with uncertainty from 10 random 2,000-cell subsamples.
# Reported as a table only: values near 0 are expected for a continuum of states.
sil_boot <- do.call(rbind, lapply(names(methods), function(m) {
  emb <- Embeddings(seu, methods[[m]])[, 1:30]
  vals <- sapply(1:10, function(i) {
    set.seed(i)
    idx <- sample(which(labelled), 2000)
    mean(silhouette(as.integer(factor(seu$lineage[idx])), dist(emb[idx, ]))[, 3])
  })
  data.frame(method = m, sil_mean = mean(vals), sil_sd = sd(vals))
}))
print(sil_boot, digits = 3)
write.csv(sil_boot, file.path(TAB, "02_silhouette_bootstrap.csv"), row.names = FALSE)

# Lineage composition per batch (donor composition vs batch effect)
comp <- round(prop.table(table(seu$batch, seu$lineage), 1), 3)
print(comp)
write.csv(as.data.frame.matrix(comp), file.path(TAB, "02_lineage_by_batch.csv"))

# ---- 8. Save -------------------------------------------------
# Lineage labels, reused by 02b so every method is scored on the same yardstick
write.csv(data.frame(cell = colnames(seu), lineage = seu$lineage),
          file.path(WORK, "lineage_labels.csv"), row.names = FALSE)
saveRDS(seu, file.path(WORK, "seu_mesenchymal_integrated.rds"))
sessionInfo()
