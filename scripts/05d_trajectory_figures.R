# 05d_trajectory_figures.R
# Figures for steps 4-5 of the trajectory analysis (runs on the desktop).
#
# Reads the server's results (CytoTRACE2, Slingshot run A = root cluster 6) and
# the saved scVI UMAP, and draws:
#   05_trajectory_lineages_umap.png   clusters, cluster centres and arrows for the Slingshot
#                                     tree, pointing away from the root
#   05_trajectory_pseudotime_umap.png pseudotime on each lineage (grey: not on it)
#   05_cytotrace2_umap_violin.png     CytoTRACE2 score on the UMAP, and per cluster
#                                     in the order of lineage 1
# Copies the small result tables into results/tables/.
#
# Before running, copy the results from the server:
#   scp -r star@starserver:~/traj/results ~/projects/working_data/traj_results

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

WORK_DIR <- Sys.getenv("WORK_DIR", "~/projects/working_data")
RES      <- file.path(WORK_DIR, "traj_results")
REPO     <- "~/projects/human-femoral-head-stromal-atlas"
FIG      <- file.path(REPO, "results", "figures")
TAB      <- file.path(REPO, "results", "tables")

# ---- Inputs -------------------------------------------------------------------
pt <- read.csv(file.path(RES, "05c_slingshot_A_pseudotime.csv"),
               check.names = FALSE, stringsAsFactors = FALSE)
ct <- read.csv(file.path(RES, "05b_cytotrace2_per_cell.csv"), stringsAsFactors = FALSE)
lin_txt <- readLines(file.path(RES, "05c_slingshot_A_lineages.txt"))

umap_file <- file.path(WORK_DIR, "umap_coords", "umap_scVI.csv")
if (!file.exists(umap_file)) {
  print(list.files(file.path(WORK_DIR, "umap_coords")))
  stop("Set umap_file to the scVI UMAP csv listed above.")
}
u <- read.csv(umap_file, stringsAsFactors = FALSE, check.names = FALSE)
# Cell names: first character column if present, else row names
idcol <- which(sapply(u, is.character))[1]
cells <- if (!is.na(idcol)) u[[idcol]] else rownames(u)
num   <- u[, sapply(u, is.numeric), drop = FALSE][, 1:2]
umap  <- data.frame(cell = cells, UMAP_1 = num[[1]], UMAP_2 = num[[2]])

d <- merge(pt, umap, by = "cell")
d <- merge(d, ct[, c("cell", "celltype", "CytoTRACE2_Score")], by = "cell")
cat("Cells with UMAP + pseudotime:", nrow(d), "of", nrow(pt), "\n")
stopifnot(nrow(d) > 0.99 * nrow(pt))

# Labels "cluster (majority cell type)", same style as figures 03-04
maj <- tapply(d$celltype, d$cluster, function(v) names(which.max(table(v))))
d$cluster_lab <- paste0(d$cluster, " (", maj[as.character(d$cluster)], ")")
# One fixed colour per cluster, used in every panel so colours match across figures
pal <- setNames(scales::hue_pal()(length(unique(d$cluster_lab))), sort(unique(d$cluster_lab)))

# Lineages from the text file: "Lineage1: 6 -> 1 -> 4 -> ..."
lin_lines <- grep("^Lineage", lin_txt, value = TRUE)
lineages  <- lapply(strsplit(sub("^Lineage\\d+: ", "", lin_lines), " -> "), trimws)
names(lineages) <- sub(":.*", "", lin_lines)

# ---- 1. Lineage paths on the UMAP ----------------------------------------------
cent <- aggregate(cbind(UMAP_1, UMAP_2) ~ cluster, data = d, FUN = median)
cent$cluster <- as.character(cent$cluster)
# Lineage label: end cluster with its majority cell type
end_lab <- sapply(lineages, function(v) { e <- tail(v, 1); paste0(e, " (", maj[[e]], ")") })

# Each tree edge once, as an arrow pointing away from the root. Edges on
# lineages 1-2 (osteoblast direction, stable to the root choice) are drawn
# solid; edges only on lineages 3-5 (short side branches) are drawn dashed grey.
main <- names(lineages)[1:2]
edges <- unique(do.call(rbind, lapply(names(lineages), function(l) {
  v <- lineages[[l]]
  data.frame(from = head(v, -1), to = v[-1])
})))
edges$type <- ifelse(paste(edges$from, edges$to) %in%
                       unlist(lapply(lineages[main], function(v)
                         paste(head(v, -1), v[-1]))),
                     "Osteoblast direction (lineages 1-2)",
                     "Side branches (lineages 3-5; less stable)")
f <- cent[match(edges$from, cent$cluster), c("UMAP_1", "UMAP_2")]
t <- cent[match(edges$to,   cent$cluster), c("UMAP_1", "UMAP_2")]
shrink <- 0.12   # stop short of the centre markers so arrowheads stay visible
edges$x    <- f$UMAP_1 + shrink * (t$UMAP_1 - f$UMAP_1)
edges$y    <- f$UMAP_2 + shrink * (t$UMAP_2 - f$UMAP_2)
edges$xend <- t$UMAP_1 - shrink * (t$UMAP_1 - f$UMAP_1)
edges$yend <- t$UMAP_2 - shrink * (t$UMAP_2 - f$UMAP_2)

p1 <- ggplot(d, aes(UMAP_1, UMAP_2)) +
  geom_point(aes(colour = cluster_lab), size = 0.15, alpha = 0.45) +
  geom_segment(data = edges,
               aes(x = x, y = y, xend = xend, yend = yend,
                   linetype = type, alpha = type),
               linewidth = 1.1, colour = "black",
               arrow = arrow(length = unit(0.28, "cm"), type = "closed")) +
  scale_linetype_manual(values = c("solid", "22"), name = NULL) +
  scale_alpha_manual(values = c(1, 0.55), name = NULL) +
  geom_point(data = cent, size = 3, shape = 21, fill = "white") +
  geom_text(data = cent[cent$cluster == lineages[[1]][1], ],
            aes(label = "root"), size = 3.3, fontface = "bold", vjust = 2) +
  geom_text(data = cent, aes(label = cluster), size = 3.2, vjust = -1.1) +
  scale_colour_manual(values = pal) +
  guides(colour = guide_legend(title = "scVI cluster", order = 1,
                               override.aes = list(size = 3, alpha = 1))) +
  labs(title = "Inferred order of osteolineage clusters (Slingshot, root: cluster 6)",
       subtitle = paste0("Arrows point away from the chosen root and show the inferred order, ",
                         "not observed movement.\nComputed on the scVI embedding; ",
                         "drawn on the UMAP between cluster centres for display.")) +
  theme_classic(base_size = 11)
ggsave(file.path(FIG, "05_trajectory_lineages_umap.png"), p1, width = 11, height = 7, dpi = 200)

# ---- 2. Pseudotime per lineage --------------------------------------------------
pcols <- grep("_pseudotime$", colnames(d), value = TRUE)
long <- do.call(rbind, lapply(pcols, function(cn) {
  l <- sub("_pseudotime$", "", cn)
  data.frame(lineage = paste0(l, " -> ", end_lab[[l]]),
             UMAP_1 = d$UMAP_1, UMAP_2 = d$UMAP_2, pseudotime = d[[cn]])
}))
long <- long[order(!is.na(long$pseudotime)), ]   # grey cells drawn first
p2 <- ggplot(long, aes(UMAP_1, UMAP_2, colour = pseudotime)) +
  geom_point(size = 0.1) +
  scale_colour_viridis_c(na.value = "grey85", name = "Pseudotime") +
  facet_wrap(~ lineage, ncol = 3) +
  labs(title = "Pseudotime on each Slingshot lineage (root: cluster 6)",
       subtitle = "Pseudotime rises with distance from the root (cluster 6) along each lineage; grey: cells not on that lineage") +
  theme_classic(base_size = 10)
ggsave(file.path(FIG, "05_trajectory_pseudotime_umap.png"), p2, width = 12, height = 7, dpi = 200)

# ---- 3. CytoTRACE2 --------------------------------------------------------------
ord <- lineages[[1]]
rest <- setdiff(unique(as.character(d$cluster)), ord)
lev <- unique(d$cluster_lab[match(c(ord, rest), d$cluster)])
d$cluster_lab <- factor(d$cluster_lab, levels = lev)

p3a <- ggplot(d[order(d$CytoTRACE2_Score), ], aes(UMAP_1, UMAP_2, colour = CytoTRACE2_Score)) +
  geom_point(size = 0.15) +
  scale_colour_viridis_c(option = "magma", direction = -1,   # light = low, dark = high
                        name = "CytoTRACE2 score\nhigh = less differentiated\nlow = more differentiated") +
  labs(title = "CytoTRACE2 potency score",
       subtitle = "Scale 0 (differentiated) to 1 (totipotent)") +
  theme_classic(base_size = 10)
p3b <- ggplot(d, aes(cluster_lab, CytoTRACE2_Score)) +
  geom_violin(aes(fill = cluster_lab), colour = NA, scale = "width", alpha = 0.85) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
  scale_fill_manual(values = pal, guide = "none") +
  labs(x = NULL, y = "CytoTRACE2 score\n(higher = less differentiated)",
       title = "By cluster: lineage 1 order first, then the other clusters",
       subtitle = "Box: median and interquartile range") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(FIG, "05_cytotrace2_umap_violin.png"), p3a + p3b + plot_layout(widths = c(1, 1.3)),
       width = 13, height = 5.5, dpi = 200)

# ---- Small tables into the repo -----------------------------------------------
for (f in c("05b_cytotrace2_by_cluster.csv", "05c_slingshot_A_by_cluster.csv",
            "05c_slingshot_B_by_cluster.csv", "05c_slingshot_A_vs_B.csv",
            "05c_slingshot_A_lineages.txt", "05c_slingshot_B_lineages.txt"))
  file.copy(file.path(RES, f), file.path(TAB, f), overwrite = TRUE)
cat("Figures and tables written.\n")
