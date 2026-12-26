# 05b_cytotrace2.R
# Step 4 of the trajectory analysis (runs on the server, sctraj environment).
#
# Scores each osteolineage cell's developmental potency with CytoTRACE2
# (absolute score, 0 = differentiated, 1 = totipotent), so the Slingshot root
# can be chosen from the data rather than assumed.
#
# Input : ~/traj/data/osteolineage_export.rds   (from 05a_export_osteolineage.R)
# Output: ~/traj/results/05b_cytotrace2_per_cell.csv
#         ~/traj/results/05b_cytotrace2_by_cluster.csv
#
# Run:  ~/miniforge3/envs/sctraj/bin/Rscript ~/traj/scripts/05b_cytotrace2.R

suppressPackageStartupMessages({
  library(Matrix)
  library(CytoTRACE2)
})

BASE <- Sys.getenv("TRAJ_DIR", "~/traj")
IN   <- file.path(BASE, "data", "osteolineage_export.rds")
OUT  <- file.path(BASE, "results")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

t0 <- Sys.time()
x <- readRDS(IN)
counts <- x$counts
meta   <- x$meta
cat("Cells:", ncol(counts), "| genes:", nrow(counts), "\n")

# CytoTRACE2 takes a dense genes x cells table. A dense copy of all cells needs
# ~3 GB plus working copies, and a first run with 8,000-cell chunks on 2 cores
# was stopped during prediction on this 11 GB server. Cells are therefore scored
# in random chunks of <= 4,000 on one core (no forked copies). Chunks are below
# the package's own batch_size of 10,000, so its batching is unchanged.
# Only the absolute CytoTRACE2_Score is used downstream; CytoTRACE2_Relative is
# rescaled within each run and is not comparable between chunks.
set.seed(14)
CHUNK  <- 4000
idx    <- sample(ncol(counts))
chunks <- split(idx, ceiling(seq_along(idx) / CHUNK))
cat("Chunks:", length(chunks), "\n")

res <- vector("list", length(chunks))
for (i in seq_along(chunks)) {
  cat(sprintf("Chunk %d of %d (%d cells) ...\n", i, length(chunks), length(chunks[[i]])))
  m <- as.data.frame(as.matrix(counts[, chunks[[i]]]))
  r <- cytotrace2(m, species = "human", is_seurat = FALSE, slot_type = "counts",
                  ncores = 1, parallelize_models = FALSE,
                  parallelize_smoothing = FALSE, seed = 14)
  res[[i]] <- r[, c("CytoTRACE2_Score", "CytoTRACE2_Potency",
                    "preKNN_CytoTRACE2_Score", "preKNN_CytoTRACE2_Potency")]
  rm(m, r); invisible(gc())
  saveRDS(res[1:i], file.path(OUT, "05b_cytotrace2_partial.rds"))  # resume point
}
ct <- do.call(rbind, res)
ct <- ct[colnames(counts), ]
stopifnot(identical(rownames(ct), rownames(meta)))

per_cell <- data.frame(cell = rownames(ct),
                       cluster = meta$scVI_clusters, celltype = meta$celltype,
                       ct, row.names = NULL)
if ("batch" %in% colnames(meta)) per_cell$batch <- meta$batch
write.csv(per_cell, file.path(OUT, "05b_cytotrace2_per_cell.csv"), row.names = FALSE)

# Per-cluster summary (base R, to avoid dplyr/plyr masking in this environment)
by_cl <- do.call(rbind, lapply(split(per_cell, per_cell$cluster), function(d) {
  q <- quantile(d$CytoTRACE2_Score, c(0.25, 0.5, 0.75))
  pot <- prop.table(table(factor(d$CytoTRACE2_Potency,
           levels = c("Differentiated", "Unipotent", "Oligopotent",
                      "Multipotent", "Pluripotent", "Totipotent"))))
  data.frame(cluster = d$cluster[1],
             majority_celltype = names(which.max(table(d$celltype))),
             n_cells = nrow(d),
             score_q25 = round(q[1], 3), score_median = round(q[2], 3),
             score_q75 = round(q[3], 3),
             t(round(100 * as.numeric(pot), 1)) |>
               `colnames<-`(paste0("pct_", names(pot))),
             row.names = NULL)
}))
by_cl <- by_cl[order(-by_cl$score_median), ]
print(by_cl, row.names = FALSE)
write.csv(by_cl, file.path(OUT, "05b_cytotrace2_by_cluster.csv"), row.names = FALSE)

cat("Done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
    "min | peak memory (MB):", round(sum(gc()[, 6])), "\n")
