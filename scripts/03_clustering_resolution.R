#!/usr/bin/env Rscript
# ============================================================
# 03_clustering_resolution.R
# Purpose : Choose a clustering resolution for each carried-forward
#           integration (RPCA, scVI, SCT + Harmony), using three
#           kinds of evidence:
#             1. clustree       - do clusters split cleanly as resolution rises?
#             2. stability      - do clusters hold up when 20% of cells are left out?
#             3. cross-method   - do the three integrations agree at that resolution?
# Input   : seu_mesenchymal_clean.rds            (counts + metadata)
#           rpca_embedding.csv                   (exported once, step 0)
#           scvi_latent.csv                      (scVI clean run)
#           sct_harmony_embedding.csv            (02b)
# Output  : results/figures/03_*.png, results/tables/03_*.csv
#           seu_mesenchymal_clusters.rds (working folder, not committed)
# Decision: resolution 1.0 for all three methods (see docs/analysis_decisions.md, section 13)
# Memory  : lean object (raw counts + three 30-D embeddings); 8 GB desktop
# ============================================================

# ---- 0. Once, in a FRESH session: export the RPCA embedding ----
# library(Seurat)
# WORK <- "~/projects/working_data"
# seu <- readRDS(file.path(WORK, "seu_mesenchymal_integrated.rds"))
# write.csv(Embeddings(seu, "rpca"), file.path(WORK, "rpca_embedding.csv"))
# rm(seu); gc()
# Then: Session > Restart R

# ---- Packages (first run only) ------------------------------
# install.packages(c("clustree", "mclust"))

suppressPackageStartupMessages({
  library(Seurat)
  library(clustree)
  library(mclust)
  library(ggplot2)
  library(patchwork)
})

setwd("~/projects/human-femoral-head-stromal-atlas")
WORK <- Sys.getenv("WORK_DIR", "~/projects/working_data")
FIG  <- "results/figures"
TAB  <- "results/tables"
set.seed(42)

# ---- 1. Lean object with three embeddings -------------------
seu <- readRDS(file.path(WORK, "seu_mesenchymal_clean.rds"))
seu <- DietSeurat(seu, assays = "RNA", layers = "counts")
DefaultAssay(seu) <- "RNA"
gc()

add_embedding <- function(obj, file, name, key) {
  e <- as.matrix(read.csv(file.path(WORK, file), row.names = 1))
  stopifnot(all(colnames(obj) %in% rownames(e)))          # same 19,407 cells
  e <- e[colnames(obj), 1:30]
  colnames(e) <- paste0(key, 1:30)
  obj[[name]] <- CreateDimReducObject(embeddings = e, key = key, assay = "RNA")
  obj
}
seu <- add_embedding(seu, "rpca_embedding.csv",        "rpca",        "rpca_")
seu <- add_embedding(seu, "scvi_latent.csv",           "scvi",        "scVI_")
seu <- add_embedding(seu, "sct_harmony_embedding.csv", "sct_harmony", "sctharmony_")

# Normalised values for later marker checks (does not affect clustering)
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
seu <- NormalizeData(seu, verbose = FALSE)

methods <- c(RPCA = "rpca", scVI = "scvi", SCT_Harmony = "sct_harmony")
res_grid <- seq(0.2, 1.6, by = 0.2)

# ---- 2. Cluster each embedding across resolutions -----------
for (m in names(methods)) {
  seu <- FindNeighbors(seu, reduction = methods[[m]], dims = 1:30,
                       graph.name = paste0(m, c("_nn", "_snn")), verbose = FALSE)
  for (r in res_grid) {
    seu <- FindClusters(seu, graph.name = paste0(m, "_snn"), resolution = r,
                        cluster.name = sprintf("%s_res%.1f", m, r), verbose = FALSE)
  }
  gc()
}

# Number of clusters at each resolution
n_cl <- do.call(rbind, lapply(names(methods), function(m) data.frame(
  method = m, resolution = res_grid,
  n_clusters = sapply(res_grid, function(r) length(unique(seu[[sprintf("%s_res%.1f", m, r)]][, 1]))))))
print(n_cl)
write.csv(n_cl, file.path(TAB, "03_n_clusters.csv"), row.names = FALSE)

# ---- 3. clustree per method ---------------------------------
for (m in names(methods)) {
  p <- clustree(seu@meta.data, prefix = paste0(m, "_res")) +
    ggtitle(paste(gsub("_", " + ", m), "- cluster splits across resolutions")) +
    theme(legend.position = "right")
  ggsave(file.path(FIG, paste0("03_clustree_", m, ".png")), p, width = 9, height = 10, dpi = 200)
}

# ---- 4. Stability: leave out 20% of cells, recluster, compare --
# For each method and resolution: 5 subsamples of 80% of cells; ARI between
# the subsample's clusters and the full-data clusters on the same cells.
# High ARI = the clustering does not depend on which cells happen to be included.
stab <- list()
for (m in names(methods)) {
  emb <- Embeddings(seu, methods[[m]])[, 1:30]
  for (i in 1:5) {
    set.seed(i)
    cells <- sample(colnames(seu), round(0.8 * ncol(seu)))
    sub <- subset(seu, cells = cells)
    sub <- FindNeighbors(sub, reduction = methods[[m]], dims = 1:30,
                         graph.name = c("tmp_nn", "tmp_snn"), verbose = FALSE)
    for (r in res_grid) {
      sub <- FindClusters(sub, graph.name = "tmp_snn", resolution = r,
                          cluster.name = "tmp_cl", verbose = FALSE)
      full <- seu@meta.data[colnames(sub), sprintf("%s_res%.1f", m, r)]   # same cell order as sub
      stab[[length(stab) + 1]] <- data.frame(method = m, resolution = r, rep = i,
                                             ARI = adjustedRandIndex(sub$tmp_cl, full))
    }
    rm(sub); gc()
  }
}
stab <- do.call(rbind, stab)
stab_sum <- aggregate(ARI ~ method + resolution, stab, function(x) c(mean = mean(x), sd = sd(x)))
stab_sum <- do.call(data.frame, stab_sum)
names(stab_sum)[3:4] <- c("ARI_mean", "ARI_sd")
print(stab_sum, digits = 3)
write.csv(stab_sum, file.path(TAB, "03_stability.csv"), row.names = FALSE)

# ---- 5. Agreement between methods at each resolution --------
pairs <- combn(names(methods), 2, simplify = FALSE)
cross <- list()
for (r in res_grid) {
  for (p in pairs) {
    a <- seu@meta.data[[sprintf("%s_res%.1f", p[1], r)]]
    b <- seu@meta.data[[sprintf("%s_res%.1f", p[2], r)]]
    cross[[length(cross) + 1]] <- data.frame(resolution = r,
                                             pair = paste(p, collapse = " vs "),
                                             ARI = adjustedRandIndex(a, b))
  }
}
cross <- do.call(rbind, cross)
print(cross, digits = 3)
write.csv(cross, file.path(TAB, "03_cross_method_agreement.csv"), row.names = FALSE)

# ---- 6. Summary figure --------------------------------------
pA <- ggplot(stab_sum, aes(resolution, ARI_mean, colour = method)) +
  geom_line() + geom_point() +
  geom_errorbar(aes(ymin = ARI_mean - ARI_sd, ymax = ARI_mean + ARI_sd), width = 0.04) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Resolution", y = "ARI vs full data (mean ± SD, 5 subsamples)",
       title = "Stability: clusters when 20% of cells are left out", colour = NULL) +
  theme_classic()
pB <- ggplot(cross, aes(resolution, ARI, colour = pair)) +
  geom_line() + geom_point() +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Resolution", y = "ARI between methods",
       title = "Agreement between integrations", colour = NULL) +
  theme_classic()
pC <- ggplot(n_cl, aes(resolution, n_clusters, colour = method)) +
  geom_line() + geom_point() +
  labs(x = "Resolution", y = "Number of clusters", title = "Clusters per resolution", colour = NULL) +
  theme_classic()
ggsave(file.path(FIG, "03_resolution_summary.png"), pC + pA + pB + plot_layout(ncol = 3),
       width = 16, height = 4.5, dpi = 200)

# ---- 7. Concordance with the cell-type annotation ------------
# Annotation (docs/analysis_decisions.md, section 11) was made on the
# final (clean-cell) scVI run; this check therefore slightly favours scVI.
ct <- read.csv(file.path(WORK, "scvi_clusters_celltypes.csv"), row.names = 1)
seu$celltype <- ct[colnames(seu), "celltype"]

conc <- list(); agree <- list()
for (r in c(0.8, 1.0)) {
  major <- list()
  for (m in names(methods)) {
    cl  <- seu@meta.data[[sprintf("%s_res%.1f", m, r)]]
    tab <- table(cl, seu$celltype)
    write.csv(as.data.frame.matrix(round(prop.table(tab, 1), 3)),
              file.path(TAB, sprintf("03_celltype_by_cluster_%s_res%.1f.csv", m, r)))
    major[[m]] <- colnames(tab)[apply(tab, 1, which.max)][match(cl, rownames(tab))]
    conc[[length(conc) + 1]] <- data.frame(method = m, resolution = r,
                                           concordance = mean(major[[m]] == seu$celltype))
  }
  for (p in pairs) {
    agree[[length(agree) + 1]] <- data.frame(resolution = r, pair = paste(p, collapse = " vs "),
                                             celltype_ARI = adjustedRandIndex(major[[p[1]]], major[[p[2]]]))
  }
}
conc <- do.call(rbind, conc); agree <- do.call(rbind, agree)
print(conc, digits = 3); print(agree, digits = 3)
write.csv(conc,  file.path(TAB, "03_celltype_concordance.csv"), row.names = FALSE)
write.csv(agree, file.path(TAB, "03_celltype_level_agreement.csv"), row.names = FALSE)

# ---- 8. Final choice: resolution 1.0 for all three methods ---
for (m in names(methods)) seu[[paste0(m, "_clusters")]] <- seu[[sprintf("%s_res%.1f", m, 1.0)]]

# ---- 9. Save (graphs dropped to keep the file small) ---------
seu <- DietSeurat(seu, assays = "RNA", layers = c("counts", "data"),
                  dimreducs = c("rpca", "scvi", "sct_harmony"), graphs = NULL)
saveRDS(seu, file.path(WORK, "seu_mesenchymal_clusters.rds"))
sessionInfo()
