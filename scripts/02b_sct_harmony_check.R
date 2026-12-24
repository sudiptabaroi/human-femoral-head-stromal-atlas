#!/usr/bin/env Rscript
# ============================================================
# 02b_sct_harmony_check.R
# Purpose : Check whether the normalization choice changes the
#           benchmark conclusion. Runs SCTransform + Harmony on the
#           same clean cells and 13 batches, and scores it exactly
#           like the methods in 02_integrate_benchmark.R
#           (same lineage labels, same metrics).
# Input   : seu_mesenchymal_clean.rds
#           lineage_labels.csv (saved at the end of 02_integrate_benchmark.R; see step 0)
# Output  : results/tables/02b_sct_harmony_scores.csv
# Memory  : run in a FRESH R session (restart R first); close browser tabs.
# ============================================================

# ---- 0. In the 02 session, BEFORE restarting R, save the lineage labels ----
# write.csv(data.frame(cell = colnames(seu), lineage = seu$lineage),
#           file.path(Sys.getenv("WORK_DIR"), "lineage_labels.csv"), row.names = FALSE)
# saveRDS(seu, file.path(Sys.getenv("WORK_DIR"), "seu_mesenchymal_integrated.rds"))   # section 8
# Then: Session > Restart R

# ---- Packages (first run only) ------------------------------
# BiocManager::install("glmGamPoi")   # makes SCTransform v2 faster and lighter

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(lisi)
  library(cluster)
})

setwd("~/projects/human-femoral-head-stromal-atlas")
WORK <- Sys.getenv("WORK_DIR", "~/projects/working_data")
TAB  <- "results/tables"
set.seed(42)

# ---- 1. Load clean cells and the shared lineage labels -------
seu <- readRDS(file.path(WORK, "seu_mesenchymal_clean.rds"))
DefaultAssay(seu) <- "RNA"
lab <- read.csv(file.path(WORK, "lineage_labels.csv"))
seu$lineage <- lab$lineage[match(colnames(seu), lab$cell)]
stopifnot(!any(is.na(seu$lineage)))

# Keep only what is needed: raw counts + metadata
seu <- DietSeurat(seu, assays = "RNA", layers = "counts")
gc()

# ---- 2. SCTransform v2, per batch ----------------------------
seu[["RNA"]] <- split(seu[["RNA"]], f = seu$batch)
seu <- SCTransform(seu, vst.flavor = "v2", variable.features.n = 2000,
                   conserve.memory = TRUE, verbose = FALSE)
gc()
seu <- RunPCA(seu, assay = "SCT", npcs = 30, verbose = FALSE)

# ---- 3. Harmony on SCT PCA -----------------------------------
seu <- IntegrateLayers(seu, method = HarmonyIntegration, normalization.method = "SCT",
                       orig.reduction = "pca", new.reduction = "harmony_sct",
                       verbose = FALSE)
gc()

# ---- 4. Score exactly as in 02 -------------------------------
labelled <- seu$lineage != "Ambiguous"
emb  <- Embeddings(seu, "harmony_sct")[, 1:30]
meta <- seu@meta.data[, c("batch", "lineage")]

Lb <- compute_lisi(emb, meta, "batch", perplexity = 30)
Ll <- compute_lisi(emb[labelled, ], meta[labelled, ], "lineage", perplexity = 30)

sil <- sapply(1:10, function(i) {
  set.seed(i)
  idx <- sample(which(labelled), 2000)
  mean(silhouette(as.integer(factor(seu$lineage[idx])), dist(emb[idx, ]))[, 3])
})

res <- data.frame(method      = "SCT + Harmony",
                  iLISI_batch = median(Lb$batch),
                  cLISI_label = median(Ll$lineage),
                  sil_mean    = mean(sil),
                  sil_sd      = sd(sil))
print(res, digits = 3)
write.csv(res, file.path(TAB, "02b_sct_harmony_scores.csv"), row.names = FALSE)

# ---- 5. Add to the benchmark table, export UMAP coordinates for 02c ----
bench <- read.csv(file.path(TAB, "02_integration_benchmark.csv"))
bench6 <- rbind(bench[, c("method", "iLISI_batch", "cLISI_label")],
                res[,   c("method", "iLISI_batch", "cLISI_label")])
write.csv(bench6, file.path(TAB, "02_integration_benchmark_all.csv"), row.names = FALSE)

seu <- RunUMAP(seu, reduction = "harmony_sct", dims = 1:30,
               reduction.name = "umap_sct_harmony", verbose = FALSE)
COORD <- file.path(WORK, "umap_coords"); dir.create(COORD, showWarnings = FALSE)
write.csv(data.frame(cell = colnames(seu),
                     Embeddings(seu, "umap_sct_harmony")[, 1:2],
                     batch = seu$batch, lineage = seu$lineage),
          file.path(COORD, "umap_SCT_Harmony.csv"), row.names = FALSE)
# 30-dimension SCT + Harmony embedding, for downstream clustering
write.csv(Embeddings(seu, "harmony_sct"), file.path(WORK, "sct_harmony_embedding.csv"))
# Figures for all methods are drawn by 02c_benchmark_figures.R

sessionInfo()
