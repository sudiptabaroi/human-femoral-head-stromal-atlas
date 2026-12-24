#!/usr/bin/env Rscript
# ============================================================
# 03c_method_comparison_figures.R
# Purpose : Side-by-side view of the three carried-forward integrations
#           (RPCA, scVI, SCT + Harmony) at resolution 1.0.
#   1. UMAPs coloured by the same per-cell annotation
#   2. UMAPs coloured by each method's own clusters
#   3. Marker dot plot for each method, grouped by its own clusters
# Note    : the cell-type annotation was made on scVI clusters. Panel 1
#           shows where those cell labels fall in each method's map;
#           panels 2 and 3 show each method's clusters on their own terms,
#           so its clusters can be judged from the markers directly.
# Input   : seu_mesenchymal_clusters.rds (03), umap_coords/umap_*.csv (02c)
# Output  : results/figures/03c_*.png
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

setwd("~/projects/human-femoral-head-stromal-atlas")
WORK <- Sys.getenv("WORK_DIR", "~/projects/working_data")
FIG  <- "results/figures"

methods <- c(RPCA = "RPCA", scVI = "scVI", SCT_Harmony = "SCT_Harmony")
titles  <- c(RPCA = "RPCA", scVI = "scVI", SCT_Harmony = "SCT + Harmony")

celltype_cols <- c("Stromal/Osteo-CAR"                = "#CC79A7",
                   "Adipo-CAR"                        = "#D55E00",
                   "Pre-osteoblast"                   = "#56B4E9",
                   "Osteoblast"                       = "#0072B2",
                   "Osteoblast/Early Osteocyte"       = "#00335C",
                   "Fibroblast/Articular Chondrocyte" = "#009E73",
                   "Fibroblast"                       = "#8FBC8F",
                   "Smooth muscle cell"               = "#E69F00")
ct_levels <- names(celltype_cols)

seu <- readRDS(file.path(WORK, "seu_mesenchymal_clusters.rds"))
seu$celltype <- factor(seu$celltype, levels = ct_levels)

# Clusters ordered by their majority cell type, labelled "cluster (majority type)"
order_clusters <- function(cl) {
  tab <- table(cl, seu$celltype)
  maj <- colnames(tab)[apply(tab, 1, which.max)]
  ord <- order(factor(maj, levels = ct_levels), -apply(prop.table(tab, 1), 1, max))
  data.frame(cluster = rownames(tab)[ord], majority = maj[ord])
}

# ---- 1 & 2. UMAPs ---------------------------------------------
read_umap <- function(m) {
  u <- read.csv(file.path(WORK, "umap_coords", paste0("umap_", m, ".csv")))
  names(u)[2:3] <- c("UMAP_1", "UMAP_2")
  i <- match(u$cell, colnames(seu))
  u$celltype <- seu$celltype[i]
  u$cluster  <- factor(seu@meta.data[[paste0(m, "_clusters")]][i])
  set.seed(1); u[sample(nrow(u)), ]
}

umap_celltype <- function(m) {
  ggplot(read_umap(m), aes(UMAP_1, UMAP_2, colour = celltype)) +
    geom_point(size = 0.5, stroke = 0, alpha = 0.8) +
    scale_colour_manual(values = celltype_cols, name = NULL, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    ggtitle(titles[[m]]) + coord_equal() + theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size = 11, face = "bold"))
}

umap_cluster <- function(m) {
  u <- read_umap(m)
  centres <- aggregate(cbind(UMAP_1, UMAP_2) ~ cluster, u, median)
  ggplot(u, aes(UMAP_1, UMAP_2, colour = cluster)) +
    geom_point(size = 0.5, stroke = 0, alpha = 0.8) +
    geom_label(data = centres, aes(label = cluster), colour = "black",
               size = 2.6, label.size = 0, fill = alpha("white", 0.7)) +
    ggtitle(paste(titles[[m]], "- clusters (resolution 1.0)")) +
    coord_equal() + theme_void() +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, size = 11, face = "bold"))
}

p_top <- wrap_plots(lapply(names(methods), umap_celltype), nrow = 1) +
  plot_layout(guides = "collect")
p_bot <- wrap_plots(lapply(names(methods), umap_cluster), nrow = 1)
ggsave(file.path(FIG, "03c_umap_methods.png"), p_top / p_bot,
       width = 17, height = 9.5, dpi = 200)

# ---- 3. Marker dot plots, one per method ---------------------
markers <- list(
  "Stromal/CAR"          = c("PDGFRA", "LEPR", "CXCL12", "THY1"),
  "Adipogenic"           = c("ADIPOQ", "LPL"),
  "Pre-osteoblast"       = c("LIMCH1", "ANGPT4", "ITGA8", "ITGA9", "WIF1", "NPNT", "RUNX2", "DLX5"),
  "Osteoblast/osteocyte" = c("SP7", "COL1A1", "IBSP", "SPP1", "BGLAP", "IRX5", "BAMBI",
                             "SOST", "DMP1", "PTPRZ1", "BMP3", "MMP16", "RAMP1"),
  "Chondro/fibro"        = c("ACAN", "COL2A1", "PRG4", "CLEC3B", "COMP"),
  "Smooth muscle"          = c("ACTA2", "MYH11"))
markers <- lapply(markers, function(g) intersect(g, rownames(seu)))

for (m in names(methods)) {
  cl  <- seu@meta.data[[paste0(m, "_clusters")]]
  ord <- order_clusters(cl)
  lab <- setNames(sprintf("%s (%s)", ord$cluster, ord$majority), ord$cluster)
  seu$plot_group <- factor(unname(lab[as.character(cl)]), levels = unname(rev(lab)))   # unnamed, so Seurat assigns by cell order
  Idents(seu) <- "plot_group"
  p <- DotPlot(seu, features = markers, assay = "RNA", scale = TRUE) +
    scale_colour_gradient(low = "grey90", high = "#B2182B") +
    guides(colour = guide_colorbar(title = "Scaled average\nexpression"),
           size   = guide_legend(title = "Percent\nexpressed")) +
    labs(x = NULL, y = paste(titles[[m]], "cluster (majority cell type)"),
                  title = paste(titles[[m]], "- marker genes by cluster (resolution 1.0)")) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8),
          axis.text.y = element_text(size = 8),
          strip.text.x = element_text(size = 8),
          plot.title = element_text(face = "bold", size = 11))
  ggsave(file.path(FIG, paste0("03c_dotplot_", m, ".png")), p,
         width = 17, height = 2 + 0.3 * nrow(ord), dpi = 200)
}

print(list.files(FIG, pattern = "^03c"))
