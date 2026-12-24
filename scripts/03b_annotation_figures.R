#!/usr/bin/env Rscript
# ============================================================
# 03b_annotation_figures.R
# Purpose : Figures for the cell-type annotation and the clustering step.
#   1. UMAP (scVI) coloured by the final cell-type annotation
#   2. Marker dot plot by cell type
#   3. Cell-type composition of each method's clusters (resolution 1.0)
# Input   : seu_mesenchymal_clusters.rds (03), umap_coords/umap_scVI.csv (02c),
#           results/tables/03_celltype_by_cluster_*_res1.0.csv (03)
# Output  : results/figures/03b_*.png
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

setwd("~/projects/human-femoral-head-stromal-atlas")
WORK <- Sys.getenv("WORK_DIR", "~/projects/working_data")
FIG  <- "results/figures"
TAB  <- "results/tables"

# Cell types in biological order, with colours matching the benchmark figures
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
stopifnot(all(seu$celltype %in% ct_levels))
seu$celltype <- factor(seu$celltype, levels = ct_levels)

# ---- 1. UMAP by cell type (scVI layout) ----------------------
u <- read.csv(file.path(WORK, "umap_coords", "umap_scVI.csv"))
names(u)[2:3] <- c("UMAP_1", "UMAP_2")
u$celltype <- seu$celltype[match(u$cell, colnames(seu))]
set.seed(1); u <- u[sample(nrow(u)), ]

p_umap <- ggplot(u, aes(UMAP_1, UMAP_2, colour = celltype)) +
  geom_point(size = 0.6, stroke = 0, alpha = 0.8) +
  scale_colour_manual(values = celltype_cols, name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  coord_equal() + theme_void() +
  ggtitle(sprintf("Human femoral head mesenchymal cells (n = %s), scVI", format(ncol(seu), big.mark = ","))) +
  theme(plot.title = element_text(hjust = 0.5, size = 11, face = "bold"))
ggsave(file.path(FIG, "03b_umap_celltype.png"), p_umap, width = 8.5, height = 4.8, dpi = 200)

# ---- 2. Marker dot plot by cell type -------------------------
markers <- list(
  "Stromal/CAR"            = c("PDGFRA", "LEPR", "CXCL12", "THY1"),
  "Adipogenic"             = c("ADIPOQ", "LPL"),
  "Pre-osteoblast"         = c("LIMCH1", "ANGPT4", "ITGA8", "ITGA9", "WIF1", "NPNT", "RUNX2", "DLX5"),
  "Osteoblast/osteocyte"   = c("SP7", "COL1A1", "IBSP", "SPP1", "BGLAP", "IRX5", "BAMBI",
                               "SOST", "DMP1", "PTPRZ1", "BMP3", "MMP16", "RAMP1"),
  "Chondro/fibro"          = c("ACAN", "COL2A1", "PRG4", "CLEC3B", "COMP"),
  "Smooth muscle"          = c("ACTA2", "MYH11"))
markers <- lapply(markers, function(g) intersect(g, rownames(seu)))

Idents(seu) <- "celltype"
p_dot <- DotPlot(seu, features = markers, assay = "RNA", scale = TRUE) +
  scale_colour_gradient(low = "grey90", high = "#B2182B") +
    guides(colour = guide_colorbar(title = "Scaled average\nexpression"),
           size   = guide_legend(title = "Percent\nexpressed")) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8),
        strip.text.x = element_text(angle = 0, size = 8))
ggsave(file.path(FIG, "03b_dotplot_celltype.png"), p_dot, width = 16, height = 4.5, dpi = 200)

# ---- 3. Cell-type composition of each method's clusters ------
comp_panel <- function(m) {
  t <- read.csv(file.path(TAB, sprintf("03_celltype_by_cluster_%s_res1.0.csv", m)),
                row.names = 1, check.names = FALSE)
  d <- data.frame(cluster  = rep(rownames(t), ncol(t)),
                  celltype = rep(colnames(t), each = nrow(t)),
                  share    = unlist(t))
  # Order clusters by their majority cell type, then by its share
  maj <- colnames(t)[apply(t, 1, which.max)]
  ord <- order(factor(maj, levels = ct_levels), -apply(t, 1, max))
  d$cluster  <- factor(d$cluster, levels = rownames(t)[ord])
  d$celltype <- factor(d$celltype, levels = rev(ct_levels))
  ggplot(d, aes(cluster, celltype, fill = share)) +
    geom_tile(colour = "white") +
    scale_fill_gradient(low = "white", high = "black", limits = c(0, 1), name = "Share of\ncluster") +
    labs(x = "Cluster (resolution 1.0)", y = NULL, title = gsub("_", " + ", m)) +
    theme_minimal() + theme(panel.grid = element_blank(),
                            plot.title = element_text(face = "bold", size = 11))
}
p_comp <- wrap_plots(lapply(c("RPCA", "scVI", "SCT_Harmony"), comp_panel), ncol = 1) +
  plot_layout(guides = "collect")
ggsave(file.path(FIG, "03b_cluster_celltype_composition.png"), p_comp, width = 10, height = 9, dpi = 200)

print(list.files(FIG, pattern = "^03"))
