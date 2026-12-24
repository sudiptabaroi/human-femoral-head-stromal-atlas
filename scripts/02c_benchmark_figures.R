#!/usr/bin/env Rscript
# ============================================================
# 02c_benchmark_figures.R
# Purpose : Final, consistent figures for the integration benchmark.
#           Plots from small CSV files (UMAP coordinates + labels),
#           so it runs without loading the large Seurat objects.
#   Part A  exports UMAP coordinates (run once, where the objects exist)
#   Part B  draws all figures from the CSVs
# Labels  : 'lineage' = marker-score lineage labels used to score the
#           benchmark (02_integrate_benchmark.R, section 4). They are a
#           scoring yardstick, not the final cell-type annotation.
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

setwd("~/projects/human-femoral-head-stromal-atlas")
WORK <- Sys.getenv("WORK_DIR", "~/projects/working_data")
FIG  <- "results/figures"
TAB  <- "results/tables"
COORD <- file.path(WORK, "umap_coords")
dir.create(COORD, showWarnings = FALSE)

# ---- Part A1: in the 02b session (SCT + Harmony), before closing it ----
# write.csv(data.frame(cell = colnames(seu),
#                      Embeddings(seu, "umap_sct_harmony")[, 1:2],
#                      batch = seu$batch, lineage = seu$lineage),
#           file.path(COORD, "umap_SCT_Harmony.csv"), row.names = FALSE)

# ---- Part A2: in a fresh session, from the integrated object ----------
# library(Seurat)
# seu <- readRDS(file.path(WORK, "seu_mesenchymal_integrated.rds"))
# for (m in c("Unintegrated", "Harmony", "RPCA", "CCA", "scVI")) {
#   write.csv(data.frame(cell = colnames(seu),
#                        Embeddings(seu, paste0("umap_", m))[, 1:2],
#                        batch = seu$batch, lineage = seu$lineage),
#             file.path(COORD, paste0("umap_", m, ".csv")), row.names = FALSE)
# }
# rm(seu); gc()

# ---- Part B: figures ----------------------------------------
methods <- c("Unintegrated", "Harmony", "RPCA", "CCA", "scVI", "SCT_Harmony")
titles  <- c(Unintegrated = "Unintegrated", Harmony = "Harmony", RPCA = "RPCA",
             CCA = "CCA", scVI = "scVI", SCT_Harmony = "SCT + Harmony")

# Display names: "/" means "or / combined", as in the cell-type annotation
lineage_names <- c(StromalCAR = "Stromal/CAR", AdipoCAR = "Adipo-CAR",
                   PreOsteoblast = "Pre-osteoblast", Osteoblast = "Osteoblast/Early Osteocyte",
                   FibroArticular = "Fibroblast/Articular Chondrocyte",
                   SmoothMuscle = "Smooth muscle cell", SmoothMuscleCell = "Smooth muscle cell",
                   Ambiguous = "Ambiguous (no clear lineage)")
lineage_cols <- c("Stromal/CAR" = "#CC79A7", "Adipo-CAR" = "#D55E00",
                  "Pre-osteoblast" = "#56B4E9", "Osteoblast/Early Osteocyte" = "#0072B2",
                  "Fibroblast/Articular Chondrocyte" = "#009E73",
                  "Smooth muscle cell" = "#E69F00",
                  "Ambiguous (no clear lineage)" = "grey80")

read_coords <- function(m) {
  d <- read.csv(file.path(COORD, paste0("umap_", m, ".csv")))
  names(d)[2:3] <- c("UMAP_1", "UMAP_2")
  d$lineage <- factor(lineage_names[d$lineage], levels = names(lineage_cols))
  d$method  <- titles[[m]]
  d
}
umaps <- lapply(methods, read_coords)

# Batch colours: GSE169396 in blue and drawn on top, so its few cells stay visible
batches   <- sort(unique(umaps[[1]]$batch))
donors    <- setdiff(batches, "GSE169396")
batch_cols <- c(setNames(scales::hue_pal()(length(donors)), donors), GSE169396 = "blue")

set.seed(1)
umap_panel <- function(d, colour_by) {
  d <- d[sample(nrow(d)), ]                         # random draw order: no batch hides another
  if (colour_by == "batch") d <- rbind(d[d$batch != "GSE169396", ], d[d$batch == "GSE169396", ])
  if (colour_by == "lineage") d <- rbind(d[d$lineage == "Ambiguous (no clear lineage)", ],
                                         d[d$lineage != "Ambiguous (no clear lineage)", ])
  ggplot(d, aes(UMAP_1, UMAP_2, colour = .data[[colour_by]])) +
    geom_point(size = 0.6, stroke = 0, alpha = 0.8) +
    scale_colour_manual(values = if (colour_by == "batch") batch_cols else lineage_cols,
                        drop = FALSE, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    ggtitle(unique(d$method)) + coord_equal() + theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size = 11, face = "bold"))
}

p_batch <- wrap_plots(lapply(umaps, umap_panel, colour_by = "batch"), ncol = 3) +
  plot_layout(guides = "collect")
p_lin   <- wrap_plots(lapply(umaps, umap_panel, colour_by = "lineage"), ncol = 3) +
  plot_layout(guides = "collect")
ggsave(file.path(FIG, "02_umap_by_batch.png"),   p_batch, width = 13, height = 8, dpi = 200)
ggsave(file.path(FIG, "02_umap_by_lineage.png"), p_lin,   width = 14, height = 8, dpi = 200)

# Benchmark metrics (all six), from the saved tables
bench <- read.csv(file.path(TAB, "02_integration_benchmark_all.csv"))
bench$method <- factor(bench$method, levels = bench$method)
p <- prop.table(table(umaps[[1]]$batch))
ilisi_max <- 1 / sum(p^2)

p1 <- ggplot(bench, aes(method, iLISI_batch)) +
  geom_col(fill = "grey45", width = 0.7) +
  geom_hline(yintercept = ilisi_max, linetype = "dashed") +
  annotate("text", x = 0.6, y = ilisi_max, vjust = -0.5, hjust = 0, size = 3,
           label = sprintf("If every neighbourhood matched overall batch proportions = %.1f", ilisi_max)) +
  geom_text(aes(label = sprintf("%.2f", iLISI_batch)), vjust = -0.4, size = 3) +
  scale_y_continuous(limits = c(0, ilisi_max * 1.15), expand = c(0, 0)) +
  labs(x = NULL, y = "Median iLISI", title = "Batch mixing (higher = more mixed)") +
  theme_classic() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
p2 <- ggplot(bench, aes(method, cLISI_label)) +
  geom_hline(yintercept = 1, linetype = "dashed") + geom_point(size = 3) +
  geom_text(aes(label = sprintf("%.2f", cLISI_label)), vjust = -1, size = 3) +
  scale_y_continuous(limits = c(1, 2)) +
  labs(x = NULL, y = "Median cLISI", title = "Lineage mixing (1 = lineages fully separate)") +
  theme_classic() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(FIG, "02_benchmark_metrics.png"), p1 + p2, width = 10, height = 4, dpi = 200)

# The separate SCT + Harmony UMAP is now part of the combined figures
unlink(file.path(FIG, c("02b_umap_sct_harmony.png", "02_benchmark_tradeoff.png")))
print(list.files(FIG))
