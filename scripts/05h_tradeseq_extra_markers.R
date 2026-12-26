# 05h_tradeseq_extra_markers.R
# Step 6c (runs on the server, sctraj environment). A few minutes.
#
# Seven genes of the pre-specified published marker panel (step 04) were not
# among the 2,000 variable genes fitted in 05f, so they had no curves:
# PDGFRA, LEPR, RUNX2, NCAM1, SP7, GSN, DCN.
# This fits them with exactly the same cells, lineages, weights, offset, batch
# design and knots (8) as 05f, for the marker figure only. They are kept out of
# the 2,000-gene tests and FDR, so the main results are unchanged.
#
# Output: ~/traj/results/05h_smoothers_extra.csv
#         ~/traj/results/05h_converged_extra.csv
#
# Run:  ~/miniforge3/envs/sctraj/bin/Rscript ~/traj/scripts/05h_tradeseq_extra_markers.R

suppressPackageStartupMessages({
  library(Matrix)
  library(tradeSeq)
  library(BiocParallel)
  library(SingleCellExperiment)
})

NKNOTS <- 8   # same as 05f
EXTRA  <- c("PDGFRA", "LEPR", "RUNX2", "NCAM1", "SP7", "GSN", "DCN")

BASE <- Sys.getenv("TRAJ_DIR", "~/traj")
OUT  <- file.path(BASE, "results")
inp  <- readRDS(file.path(BASE, "data", "tradeseq_input.rds"))
x    <- readRDS(file.path(BASE, "data", "osteolineage_export.rds"))

genes <- intersect(EXTRA, rownames(x$counts))
cat("Genes available (detected in >= 10 cells):", paste(genes, collapse = ", "), "\n")
if (length(setdiff(EXTRA, genes)))
  cat("Not available:", paste(setdiff(EXTRA, genes), collapse = ", "), "\n")

counts <- x$counts[genes, colnames(inp$counts), drop = FALSE]
stopifnot(identical(colnames(counts), rownames(inp$pseudotime)))

set.seed(14)
sce <- fitGAM(counts = counts, pseudotime = inp$pseudotime,
              cellWeights = inp$cellWeights, U = inp$U, offset = inp$offset,
              nknots = NKNOTS, BPPARAM = MulticoreParam(workers = 3, RNGseed = 14),
              verbose = FALSE)

conv <- data.frame(gene = rownames(sce), converged = rowData(sce)$tradeSeq$converged)
print(conv, row.names = FALSE)
write.csv(conv, file.path(OUT, "05h_converged_extra.csv"), row.names = FALSE)

sm <- predictSmooth(sce, gene = rownames(sce), nPoints = 100, tidy = TRUE)
write.csv(sm, file.path(OUT, "05h_smoothers_extra.csv"), row.names = FALSE)
cat("Done.\n")
