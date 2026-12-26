# 05c_slingshot.R
# Step 5 of the trajectory analysis (runs on the server, sctraj environment).
#
# Infers lineages and pseudotime with Slingshot on the scVI embedding (30 dims),
# using scVI clusters (resolution 1.0) as cluster labels, with two root choices:
#   A: root = cluster 6 (highest CytoTRACE2 potency, section 15a)
#   B: root = clusters 1 + 6 merged (both Adipo-CAR), a wider starting group
# End points are not specified; Slingshot finds them, so they can be reported.
#
# Input : ~/traj/data/osteolineage_export.rds
# Output: ~/traj/results/05c_slingshot_<A|B>_lineages.txt
#         ~/traj/results/05c_slingshot_<A|B>_pseudotime.csv   (per cell: pseudotime + weight per lineage)
#         ~/traj/results/05c_slingshot_<A|B>_by_cluster.csv   (median pseudotime per cluster per lineage)
#         ~/traj/results/05c_slingshot_<A|B>.rds              (fitted object, for tradeSeq)
#         ~/traj/results/05c_slingshot_A_vs_B.csv             (agreement between the two roots)
#
# Run:  nohup ~/miniforge3/envs/sctraj/bin/Rscript ~/traj/scripts/05c_slingshot.R \
#         > ~/traj/results/05c_log.txt 2>&1 &

suppressPackageStartupMessages({
  library(Matrix)
  library(slingshot)
})

BASE <- Sys.getenv("TRAJ_DIR", "~/traj")
OUT  <- file.path(BASE, "results")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

x   <- readRDS(file.path(BASE, "data", "osteolineage_export.rds"))
emb <- x$scvi
cl  <- x$meta$scVI_clusters
names(cl) <- rownames(emb)
majority <- tapply(x$meta$celltype, cl, function(v) names(which.max(table(v))))
cat("Cells:", nrow(emb), "| scVI dims:", ncol(emb), "\n")

run_slingshot <- function(labels, start, tag) {
  t0 <- Sys.time()
  set.seed(14)
  sds <- slingshot(emb, clusterLabels = labels, start.clus = start,
                   approx_points = 150)
  lin <- slingLineages(sds)
  cat(sprintf("\n=== Run %s (root: %s) — %d lineage(s) ===\n", tag, start, length(lin)))
  txt <- sprintf("%s: %s", names(lin), sapply(lin, paste, collapse = " -> "))
  cat(txt, sep = "\n")
  writeLines(c(sprintf("Root: %s", start), txt),
             file.path(OUT, sprintf("05c_slingshot_%s_lineages.txt", tag)))

  pt <- slingPseudotime(sds, na = TRUE)
  w  <- slingCurveWeights(sds)
  colnames(pt) <- paste0(colnames(pt), "_pseudotime")
  colnames(w)  <- paste0(colnames(w), "_weight")
  per_cell <- data.frame(cell = rownames(emb), cluster = cl, label = labels,
                         pt, w, row.names = NULL)
  write.csv(per_cell, file.path(OUT, sprintf("05c_slingshot_%s_pseudotime.csv", tag)),
            row.names = FALSE)

  # Median pseudotime per original cluster on each lineage (cells on that lineage only)
  by_cl <- do.call(rbind, lapply(seq_along(lin), function(k) {
    p <- pt[, k]
    do.call(rbind, lapply(sort(unique(cl)), function(c0) {
      v <- p[cl == c0]
      data.frame(run = tag, lineage = names(lin)[k], cluster = c0,
                 majority_celltype = majority[[c0]],
                 n_cells = sum(cl == c0),
                 pct_on_lineage = round(100 * mean(!is.na(v)), 1),
                 median_pseudotime = if (all(is.na(v))) NA else round(median(v, na.rm = TRUE), 2))
    }))
  }))
  by_cl <- by_cl[order(by_cl$lineage, by_cl$median_pseudotime), ]
  print(by_cl[by_cl$pct_on_lineage > 0, ], row.names = FALSE)
  write.csv(by_cl, file.path(OUT, sprintf("05c_slingshot_%s_by_cluster.csv", tag)),
            row.names = FALSE)

  saveRDS(sds, file.path(OUT, sprintf("05c_slingshot_%s.rds", tag)))
  cat("Run", tag, "done in",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
  list(lin = lin, pt = slingPseudotime(sds, na = TRUE))
}

# Run A: root = cluster 6
A <- run_slingshot(cl, "6", "A")

# Run B: root = clusters 1 and 6 merged into one starting group
labB <- ifelse(cl %in% c("1", "6"), "1+6", cl); names(labB) <- names(cl)
B <- run_slingshot(labB, "1+6", "B")

# Agreement: match lineages by their end cluster, then compare pseudotime
# (Spearman correlation, cells placed on both lineages)
endA <- sapply(A$lin, function(v) tail(v, 1))
endB <- sapply(B$lin, function(v) tail(v, 1))
cmp <- do.call(rbind, lapply(names(endA), function(a) {
  b <- names(endB)[endB == endA[[a]]]
  if (!length(b)) return(data.frame(lineage_A = a, end_cluster = endA[[a]],
                                    lineage_B = NA, n_cells = NA, spearman = NA))
  ok <- !is.na(A$pt[, a]) & !is.na(B$pt[, b[1]])
  data.frame(lineage_A = a, end_cluster = endA[[a]], lineage_B = b[1],
             n_cells = sum(ok),
             spearman = round(cor(A$pt[ok, a], B$pt[ok, b[1]], method = "spearman"), 3))
}))
cat("\n=== Agreement between root A and root B ===\n")
print(cmp, row.names = FALSE)
write.csv(cmp, file.path(OUT, "05c_slingshot_A_vs_B.csv"), row.names = FALSE)
