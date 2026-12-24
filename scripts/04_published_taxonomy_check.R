#!/usr/bin/env Rscript
# ============================================================
# 04_published_taxonomy_check.R
# Purpose : Quick check of how this project's clusters correspond to the
#           mesenchymal subsets described by Bandyopadhyay et al. (Cell 2024;
#           PMID 38714197): Adipo-MSC, THY1+ MSC, Osteo-MSC, Osteoblast,
#           APOD+ MSC, Fibro-MSC, plus VSMC.
#           Marker genes are taken from the paper's Figure 2B and Figure S3B.
#           This is a comparison only: no cell is relabelled.
# Input   : seu_mesenchymal_clusters.rds (03)
# Output  : results/figures/04_*.png, results/tables/04_*.csv
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(UCell)
  library(ggplot2)
})

setwd("~/projects/human-femoral-head-stromal-atlas")
WORK <- Sys.getenv("WORK_DIR", "~/projects/working_data")
FIG  <- "results/figures"
TAB  <- "results/tables"

ct_levels <- c("Stromal/Osteo-CAR", "Adipo-CAR", "Pre-osteoblast", "Osteoblast",
               "Osteoblast/Early Osteocyte", "Fibroblast/Articular Chondrocyte",
               "Fibroblast", "Smooth muscle cell")

seu <- readRDS(file.path(WORK, "seu_mesenchymal_clusters.rds"))
seu$celltype <- factor(seu$celltype, levels = ct_levels)

# scVI clusters (resolution 1.0), labelled "cluster (majority cell type)" and
# ordered by cell type, as in the 03c figures
cl  <- seu$scVI_clusters
tab <- table(cl, seu$celltype)
maj <- colnames(tab)[apply(tab, 1, which.max)]
ord <- order(factor(maj, levels = ct_levels), -apply(prop.table(tab, 1), 1, max))
lab <- setNames(sprintf("%s (%s)", rownames(tab), maj), rownames(tab))[ord]
seu$cluster_lab <- factor(unname(lab[as.character(cl)]), levels = unname(rev(lab)))

# ---- 1. Published marker panel (Fig 2B + Fig S3B), plus PRG4 / COMP ----
panel <- list(
  "Pan-mesenchymal" = c("PDGFRA", "VIM", "CXCL12", "LEPR"),
  "Adipo-MSC"       = c("CEBPA", "PPARG", "LPL", "APOE"),
  "THY1+ MSC"       = c("THY1", "LBP"),
  "Osteo"           = c("RUNX2", "NCAM1", "SP7", "IBSP", "BGLAP", "SPP1", "COL1A1"),
  "APOD+ MSC"       = c("GSN", "APOD", "DCN"),
  "Fibro-MSC"       = c("PDPN", "HAS1", "DPT", "CD164", "NT5E", "CD34", "CSPG4"),
  "VSMC"            = c("ACTA2", "MYH11"),
  "Not in paper"    = c("PRG4", "COMP"))
panel <- lapply(panel, function(g) intersect(g, rownames(seu)))
missing_genes <- setdiff(unlist(list(
  c("PDGFRA","VIM","CXCL12","LEPR","CEBPA","PPARG","LPL","APOE","THY1","LBP","RUNX2","NCAM1",
    "SP7","IBSP","BGLAP","SPP1","COL1A1","GSN","APOD","DCN","PDPN","HAS1","DPT","CD164","NT5E",
    "CD34","CSPG4","ACTA2","MYH11","PRG4","COMP"))), rownames(seu))
cat("Panel genes not found:", if (length(missing_genes)) missing_genes else "none", "\n")

Idents(seu) <- "cluster_lab"
p_dot <- DotPlot(seu, features = panel, assay = "RNA", scale = TRUE) +
  scale_colour_gradient(low = "grey90", high = "#B2182B") +
  guides(colour = guide_colorbar(title = "Scaled average\nexpression"),
         size   = guide_legend(title = "Percent\nexpressed")) +
  labs(x = NULL, y = "scVI cluster (this project's cell type)",
       title = "Marker genes of the published mesenchymal subsets (Bandyopadhyay et al. 2024, Fig 2B / S3B)") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8),
        strip.text.x = element_text(size = 8),
        plot.title = element_text(face = "bold", size = 11))
ggsave(file.path(FIG, "04_published_markers_dotplot.png"), p_dot, width = 16, height = 7, dpi = 200)

# ---- 2. Gene-set scores for each published subset ------------
# Scores use the subset-defining genes only (pan-mesenchymal genes left out).
sets <- list(
  Adipo_MSC  = c("CEBPA", "PPARG", "LPL", "APOE"),
  THY1_MSC   = c("THY1", "LBP"),
  Osteo_MSC  = c("NCAM1", "RUNX2"),
  Osteoblast = c("SP7", "IBSP", "BGLAP", "SPP1"),
  APOD_MSC   = c("APOD", "GSN", "DCN"),
  Fibro_MSC  = c("PDPN", "HAS1", "DPT", "CD164", "NT5E", "CD34", "CSPG4"),
  VSMC       = c("ACTA2", "MYH11"))
sets <- lapply(sets, function(g) intersect(g, rownames(seu)))
seu <- AddModuleScore_UCell(seu, features = sets, name = "_pub")
score_cols <- paste0(names(sets), "_pub")

mean_scores <- aggregate(seu@meta.data[, score_cols],
                         by = list(cluster = seu$cluster_lab), FUN = mean)
rownames(mean_scores) <- mean_scores$cluster
M <- as.matrix(mean_scores[, score_cols]); colnames(M) <- names(sets)

# Correspondence table: the two best-matching published subsets per cluster,
# ranked on scores scaled within each subset (z), because raw UCell scores are
# not comparable between gene sets: broadly expressed sets (e.g. APOD/GSN/DCN)
# score high everywhere. A suggestion only; similar z-scores mean no clear match.
Mz <- scale(M)
best <- do.call(rbind, lapply(rownames(Mz), function(r) { x <- Mz[r, ]; o <- order(x, decreasing = TRUE)
  data.frame(cluster = r, best_match = names(x)[o[1]], best_z = round(x[o[1]], 2),
             second_match = names(x)[o[2]], second_z = round(x[o[2]], 2)) }))
best$n_cells <- as.vector(table(seu$cluster_lab)[best$cluster])
corr <- best[match(rev(levels(seu$cluster_lab)), best$cluster),
             c("cluster", "n_cells", "best_match", "best_z", "second_match", "second_z")]
print(corr, row.names = FALSE)
write.csv(corr, file.path(TAB, "04_published_subset_correspondence.csv"), row.names = FALSE)
write.csv(round(M, 4), file.path(TAB, "04_published_subset_scores_by_cluster.csv"))

# Heatmap: mean score per cluster, scaled within each published subset (column)
d <- data.frame(cluster = rep(rownames(Mz), ncol(Mz)),
                subset  = rep(colnames(Mz), each = nrow(Mz)),
                z = as.vector(Mz))
d$cluster <- factor(d$cluster, levels = levels(seu$cluster_lab))
d$subset  <- factor(d$subset, levels = names(sets))
p_hm <- ggplot(d, aes(subset, cluster, fill = z)) +
  geom_tile(colour = "white") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       name = "Mean score\n(scaled per subset)") +
  labs(x = "Published subset gene set", y = "scVI cluster (this project's cell type)",
       title = "Similarity of each cluster to the published subsets") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 11))
ggsave(file.path(FIG, "04_published_subset_scores.png"), p_hm, width = 9, height = 6.5, dpi = 200)

print(list.files(FIG, pattern = "^04"))
sessionInfo()
