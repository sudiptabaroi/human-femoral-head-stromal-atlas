# 05e_tradeseq_knots.R
# Step 6a of the trajectory analysis (runs on the server, sctraj environment).
#
# Prepares the tradeSeq input and, before the long fit:
#   1. chooses the number of knots (smoothness of each gene's curve) with
#      tradeSeq::evaluateK on a random sample of genes;
#   2. times fitGAM on 100 genes, to estimate how long all 2,000 will take.
#
# Choices (see decision log section 15):
#   - Lineages 1 and 2 of Slingshot run A (root cluster 6), the osteoblast-direction
#     paths that did not depend on the root choice.
#   - Cells from the clusters on those lineages only: 6, 1, 4, 0, 9, 3, 15.
#   - Batch (12 donors + pooled GSE169396) as a covariate.
#   - Offset = log library size computed from ALL genes, not only the 2,000.
#
# Input : ~/traj/data/osteolineage_export.rds
#         ~/traj/results/05c_slingshot_A_pseudotime.csv
# Output: ~/traj/data/tradeseq_input.rds          (inputs reused by 05f)
#         ~/traj/results/05e_evaluateK_aic.csv     (AIC per gene and knot number)
#         ~/traj/results/05e_evaluateK_summary.csv
#         ~/traj/results/05e_timing.txt
#
# Run:  nohup ~/miniforge3/envs/sctraj/bin/Rscript ~/traj/scripts/05e_tradeseq_knots.R \
#         > ~/traj/results/05e_log.txt 2>&1 &

suppressPackageStartupMessages({
  library(Matrix)
  library(tradeSeq)
  library(BiocParallel)
})

BASE <- Sys.getenv("TRAJ_DIR", "~/traj")
OUT  <- file.path(BASE, "results")
NCORES <- 3        # leave one core free on the 4-core server
bp <- MulticoreParam(workers = NCORES, RNGseed = 14)

x  <- readRDS(file.path(BASE, "data", "osteolineage_export.rds"))
pt <- read.csv(file.path(OUT, "05c_slingshot_A_pseudotime.csv"), stringsAsFactors = FALSE)
stopifnot(identical(pt$cell, colnames(x$counts)))

# ---- Cells and lineages -----------------------------------------------------------
KEEP_CL <- c("6", "1", "4", "0", "9", "3", "15")
ptm <- as.matrix(pt[, c("Lineage1_pseudotime", "Lineage2_pseudotime")])
wm  <- as.matrix(pt[, c("Lineage1_weight", "Lineage2_weight")])
keep <- pt$cluster %in% KEEP_CL & rowSums(wm) > 0
ptm <- ptm[keep, ]; wm <- wm[keep, ]
ptm[is.na(ptm)] <- 0                       # pseudotime is ignored where weight is 0
colnames(ptm) <- colnames(wm) <- c("Lineage1", "Lineage2")
rownames(ptm) <- rownames(wm) <- pt$cell[keep]
cat("Cells used:", sum(keep), "of", nrow(pt), "\n")
print(table(cluster = pt$cluster[keep]))

# ---- Counts, offset, batch design ---------------------------------------------------
offset <- log(Matrix::colSums(x$counts[, keep]))       # library size from all genes
counts <- x$counts[x$hvg, keep]
batch  <- droplevels(factor(x$meta$batch[keep]))
U      <- model.matrix(~ batch)
cat("Genes:", nrow(counts), "| batches:", nlevels(batch), "\n")
print(table(batch))

saveRDS(list(counts = counts, pseudotime = ptm, cellWeights = wm,
             offset = offset, U = U, batch = batch, kept_clusters = KEEP_CL),
        file.path(BASE, "data", "tradeseq_input.rds"))

# ---- 1. Number of knots -------------------------------------------------------------
set.seed(14)
t0 <- Sys.time()
aic <- evaluateK(counts = counts, pseudotime = ptm, cellWeights = wm,
                 U = U, offset = offset, k = 3:8, nGenes = 150,
                 BPPARAM = bp, plot = FALSE, verbose = FALSE)
cat("evaluateK done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
write.csv(aic, file.path(OUT, "05e_evaluateK_aic.csv"))

# Summary per k: mean AIC relative to k = 3 (lower is better), and how many genes
# have their lowest AIC at that k
rel <- aic - aic[, 1]
summ <- data.frame(k = 3:8,
                   mean_AIC_vs_k3 = round(colMeans(rel, na.rm = TRUE), 2),
                   genes_best_at_k = as.integer(table(factor(apply(aic, 1, which.min),
                                                             levels = 1:6))))
print(summ, row.names = FALSE)
write.csv(summ, file.path(OUT, "05e_evaluateK_summary.csv"), row.names = FALSE)

# ---- 2. Timing test: fitGAM on 100 genes with 6 knots --------------------------------
set.seed(14)
g100 <- sample(rownames(counts), 100)
t1 <- Sys.time()
invisible(fitGAM(counts = counts[g100, ], pseudotime = ptm, cellWeights = wm,
                 U = U, offset = offset, nknots = 6, BPPARAM = bp, verbose = FALSE))
sec <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
msg <- sprintf("fitGAM, 100 genes, 6 knots, %d cores: %.1f min -> estimate for 2,000 genes: %.1f h",
               NCORES, sec / 60, sec * 20 / 3600)
cat(msg, "\n")
writeLines(msg, file.path(OUT, "05e_timing.txt"))
