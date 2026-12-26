# 05g_tradeseq_figures.R
# Step 7a of the trajectory analysis (runs on the desktop).
#
# Turns the tradeSeq results (05f, 8 knots, lineages 1-2 of Slingshot run A)
# into tables and figures. Only genes whose model fit converged are used, and
# FDR (Benjamini-Hochberg) is recomputed among those genes.
#
# Two gene panels, each with a stated source:
#   Data-driven : top genes of the start-vs-end test on lineage 1 (by Wald statistic)
#   Pre-specified: the published marker panel already used in step 04
#                  (Bandyopadhyay et al. 2024, Fig 2B / S3B), fixed before these results.
#
# Before running, copy the results from the server:
#   scp star@starserver:'~/traj/results/05f_*.csv' ~/projects/working_data/traj_results/
#
# Figures: 05_tradeseq_heatmap_lineage1.png, 05_tradeseq_top_genes_curves.png,
#          05_tradeseq_published_markers_curves.png
# Tables (top 100 genes per test in results/tables; complete tables, named 05_full_*,
#          in the working-data folder): 05_tradeseq_startVsEnd_lineage1.csv, 05_tradeseq_diffEnd.csv,
#          05_tradeseq_pattern.csv, 05_tradeseq_association_supplementary.csv,
#          05_tradeseq_marker_status.csv

suppressPackageStartupMessages({
  library(ggplot2)
})

WORK_DIR <- Sys.getenv("WORK_DIR", "~/projects/working_data")
RES  <- file.path(WORK_DIR, "traj_results")
REPO <- "~/projects/human-femoral-head-stromal-atlas"
FIG  <- file.path(REPO, "results", "figures")
TAB  <- file.path(REPO, "results", "tables")
N_HEAT  <- 50   # genes in the heatmap
N_CURVE <- 6    # genes up and genes down in the curve figure
TOP_N   <- 100  # rows per test in the public tables (results/tables); complete tables go to RES

# Complete table to the working-data folder, top TOP_N rows to the repo
write_pub <- function(df, name) {
  write.csv(df, file.path(RES, sub("^05_", "05_full_", name)), row.names = FALSE)
  write.csv(head(df, TOP_N), file.path(TAB, name), row.names = FALSE)
}

rd <- function(f) read.csv(file.path(RES, f), stringsAsFactors = FALSE, check.names = FALSE)
conv <- rd("05f_converged.csv")
ok   <- conv$gene[conv$converged %in% c(TRUE, "TRUE")]
cat("Converged genes:", length(ok), "of", nrow(conv), "\n")

# Keep converged genes, recompute FDR for one p-value column among them
tidy_test <- function(df, pcol, keep_cols) {
  df <- df[df$gene %in% ok & !is.na(df[[pcol]]), ]
  df$FDR <- p.adjust(df[[pcol]], method = "BH")
  df <- df[, c("gene", keep_cols, "FDR")]
  df[order(df$FDR, -df[[keep_cols[1]]]), ]
}
pick <- function(df, pattern) {
  hit <- grep(pattern, names(df), value = TRUE)
  if (!length(hit)) stop("No column matching ", pattern, " in: ", paste(names(df), collapse = ", "))
  hit[1]
}

# ---- Start vs end, lineage 1 (main result) -------------------------------------
sve <- rd("05f_startVsEnd.csv")
cat("startVsEnd columns:", paste(names(sve), collapse = ", "), "\n")
w1  <- pick(sve, "^waldStat_?(lineage)?1$")
p1  <- pick(sve, "^pvalue_?(lineage)?1$")
fc1 <- pick(sve, "^logFC.*1$")
s1 <- tidy_test(sve, p1, c(w1, fc1, p1))
names(s1) <- c("gene", "waldStat_L1", "logFC_end_vs_start_L1", "pvalue_L1", "FDR")
write_pub(s1, "05_tradeseq_startVsEnd_lineage1.csv")
cat("Start vs end, lineage 1: tested", nrow(s1), "| FDR < 0.05:", sum(s1$FDR < 0.05),
    "| higher at end:", sum(s1$FDR < 0.05 & s1$logFC_end_vs_start_L1 > 0),
    "| higher at start:", sum(s1$FDR < 0.05 & s1$logFC_end_vs_start_L1 < 0), "\n")

# ---- Different ends (cluster 15 vs cluster 9) -----------------------------------
de <- rd("05f_diffEnd.csv")
fcd <- grep("^logFC", names(de), value = TRUE)
d1 <- tidy_test(de, "pvalue", c("waldStat", fcd, "pvalue"))
write_pub(d1, "05_tradeseq_diffEnd.csv")
cat("Different ends (15 vs 9): tested", nrow(d1), "| FDR < 0.05:", sum(d1$FDR < 0.05), "\n")

# ---- Pattern (reported with caution) ---------------------------------------------
pt <- rd("05f_pattern.csv")
pa <- tidy_test(pt, "pvalue", c("waldStat", "pvalue"))
write_pub(pa, "05_tradeseq_pattern.csv")
cat("Pattern: tested", nrow(pa), "| FDR < 0.05:", sum(pa$FDR < 0.05), "\n")

# ---- Association, per lineage (supplementary: many p-values could not be computed)
as <- rd("05f_association.csv")
as <- as[as$gene %in% ok, c("gene", grep("^(waldStat|pvalue)_[12]$", names(as), value = TRUE))]
for (k in 1:2) {
  p <- as[[paste0("pvalue_", k)]]
  as[[paste0("FDR_", k)]] <- NA
  as[[paste0("FDR_", k)]][!is.na(p)] <- p.adjust(p[!is.na(p)], method = "BH")
}
as <- as[order(as$FDR_1, -as$waldStat_1, na.last = TRUE), ]
write_pub(as, "05_tradeseq_association_supplementary.csv")
cat("Association (supplementary): lineage 1 testable", sum(!is.na(as$pvalue_1)),
    "of", nrow(as), "converged genes; FDR < 0.05:", sum(as$FDR_1 < 0.05, na.rm = TRUE), "\n")

# ---- Fitted curves ----------------------------------------------------------------
sm <- rd("05f_smoothers.csv")
names(sm)[names(sm) == "yhat"] <- "expr"
sm$lineage <- paste0("Lineage ", gsub("\\D", "", sm$lineage))
sm$lineage_lab <- ifelse(sm$lineage == "Lineage 1",
                         "Lineage 1 (to cluster 15, Osteoblast/Early Osteocyte)",
                         "Lineage 2 (to cluster 9, Pre-osteoblast)")

# Cluster positions along lineage 1 (median pseudotime, from 05c)
bc <- rd("05c_slingshot_A_by_cluster.csv")
bc <- bc[bc$lineage == "Lineage1" & bc$pct_on_lineage >= 50 & !is.na(bc$median_pseudotime), ]
bc$lab <- bc$cluster
cl_key <- paste(tapply(bc$cluster, bc$majority_celltype, paste, collapse = ", "),
                names(tapply(bc$cluster, bc$majority_celltype, paste, collapse = ", ")),
                sep = " = ", collapse = "; ")

# ---- 1. Heatmap: top genes, lineage 1 --------------------------------------------
top <- head(s1$gene[s1$FDR < 0.05], N_HEAT)
h <- sm[sm$lineage == "Lineage 1" & sm$gene %in% top, ]
h$z <- ave(log1p(h$expr), h$gene, FUN = function(v) (v - mean(v)) / sd(v))
peak <- tapply(seq_len(nrow(h)), h$gene, function(i) h$time[i][which.max(h$z[i])])
h$gene <- factor(h$gene, levels = names(sort(peak, decreasing = TRUE)))
ph <- ggplot(h, aes(time, gene, fill = z)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       name = "Scaled\nexpression\n(z, per gene)") +
  geom_vline(xintercept = bc$median_pseudotime, colour = "grey40", linewidth = 0.3,
             linetype = "dashed") +
  scale_x_continuous(breaks = bc$median_pseudotime, labels = bc$lab,
                     sec.axis = dup_axis(name = "Pseudotime", breaks = waiver(),
                                         labels = waiver())) +
  labs(x = "Cluster (dashed line: its median pseudotime on lineage 1)", y = NULL,
       caption = paste("Clusters:", cl_key),
       title = sprintf("Top %d genes changing between start and end of lineage 1", length(top)),
       subtitle = paste0("Fitted tradeSeq curves (converged genes, FDR < 0.05, ranked by Wald statistic); ",
                         "genes ordered by where they peak")) +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text.x.bottom = element_text(size = 9, face = "bold"),
        plot.caption = element_text(hjust = 0, size = 8))
ggsave(file.path(FIG, "05_tradeseq_heatmap_lineage1.png"), ph, width = 10, height = 9, dpi = 200)

# ---- Curve plot helper --------------------------------------------------------------
curve_plot <- function(genes, title, subtitle, ncol = 4) {
  g <- sm[sm$gene %in% genes, ]
  g$gene <- factor(g$gene, levels = genes)
  ggplot(g, aes(time, expr, colour = lineage_lab)) +
    geom_line(linewidth = 0.9) +
    facet_wrap(~ gene, scales = "free_y", ncol = ncol) +
    scale_colour_manual(values = c("#1B7837", "#762A83"), name = NULL) +
    labs(x = "Pseudotime (root: cluster 6)", y = "Fitted expression\n(curve shape; levels not comparable between genes)",
         title = title, subtitle = subtitle) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom", strip.background = element_blank(),
          strip.text = element_text(face = "italic"))
}

# ---- 2. Top genes up and down along lineage 1 ----------------------------------------
sig <- s1[s1$FDR < 0.05, ]
up   <- head(sig$gene[sig$logFC_end_vs_start_L1 > 0], N_CURVE)
down <- head(sig$gene[sig$logFC_end_vs_start_L1 < 0], N_CURVE)
p2 <- curve_plot(c(down, up),
                 "Top genes higher at the start (first row) and at the end (second row) of lineage 1",
                 "Data-driven: ranked by the start-vs-end Wald statistic, converged genes, FDR < 0.05",
                 ncol = N_CURVE)
ggsave(file.path(FIG, "05_tradeseq_top_genes_curves.png"), p2, width = 14, height = 6, dpi = 200)

# ---- 3. Pre-specified published marker panel ------------------------------------------
# Seven panel genes were not among the 2,000 fitted genes; 05h fits them separately
# with identical settings. Used for this figure only, not for the tests above.
ok_all <- ok
if (file.exists(file.path(RES, "05h_smoothers_extra.csv"))) {
  ex  <- rd("05h_smoothers_extra.csv")
  exc <- rd("05h_converged_extra.csv")
  names(ex)[names(ex) == "yhat"] <- "expr"
  ex$lineage <- paste0("Lineage ", gsub("\\D", "", ex$lineage))
  ex$lineage_lab <- ifelse(ex$lineage == "Lineage 1",
                           "Lineage 1 (to cluster 15, Osteoblast/Early Osteocyte)",
                           "Lineage 2 (to cluster 9, Pre-osteoblast)")
  sm <- rbind(sm, ex[, names(sm)])
  ok_all <- c(ok, exc$gene[exc$converged %in% c(TRUE, "TRUE")])
  cat("Added separately fitted panel genes (05h):", paste(unique(ex$gene), collapse = ", "), "\n")
}
panel <- list(
  "Pan-mesenchymal / CAR" = c("PDGFRA", "CXCL12", "LEPR"),
  "Adipo-MSC"             = c("PPARG", "LPL", "APOE"),
  "Osteo / Osteoblast"    = c("RUNX2", "NCAM1", "SP7", "IBSP", "BGLAP", "SPP1", "COL1A1"),
  "APOD+ MSC"             = c("APOD", "GSN", "DCN"))
status <- do.call(rbind, lapply(names(panel), function(grp)
  data.frame(group = grp, gene = panel[[grp]],
             in_2000_genes = panel[[grp]] %in% conv$gene,
             converged = panel[[grp]] %in% ok_all)))
status$plotted <- status$converged
write.csv(status, file.path(TAB, "05_tradeseq_marker_status.csv"), row.names = FALSE)
cat("\nPublished marker panel:\n"); print(status, row.names = FALSE)

mk <- status$gene[status$plotted]
if (length(mk)) {
  p3 <- curve_plot(mk, "Published mesenchymal markers along the two lineages",
                   paste0("Pre-specified panel from Bandyopadhyay et al. 2024 (Fig 2B / S3B), as in step 04; ",
                          "same model for all genes; genes whose fit did not converge are not shown"))
  ggsave(file.path(FIG, "05_tradeseq_published_markers_curves.png"), p3,
         width = 12, height = 2.6 * ceiling(length(mk) / 4) + 1, dpi = 200)
}
cat("\nFigures and tables written.\n")
