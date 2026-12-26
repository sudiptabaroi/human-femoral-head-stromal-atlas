# 05f_tradeseq_fit.R
# Step 6b of the trajectory analysis (runs on the server, sctraj environment).
#
# Fits tradeSeq GAMs for the 2,000 genes along Slingshot lineages 1 and 2
# (inputs prepared by 05e_tradeseq_knots.R) and runs the tests:
#   associationTest  - does expression change along each lineage?
#   startVsEndTest   - does expression differ between the start and end of a lineage?
#   diffEndTest      - does expression differ between the two ends (cluster 15 vs 9)?
#   patternTest      - does the shape of the curve differ between the two lineages?
# FDR (Benjamini-Hochberg) is added to each global p-value.
#
# Output: ~/traj/results/05f_tradeseq_sce.rds              (fitted model)
#         ~/traj/results/05f_association.csv, 05f_startVsEnd.csv,
#         05f_diffEnd.csv, 05f_pattern.csv
#         ~/traj/results/05f_smoothers.csv                 (fitted curves, 100 points per lineage)
#
# Run:  nohup ~/miniforge3/envs/sctraj/bin/Rscript ~/traj/scripts/05f_tradeseq_fit.R \
#         > ~/traj/results/05f_log.txt 2>&1 &

suppressPackageStartupMessages({
  library(Matrix)
  library(tradeSeq)
  library(BiocParallel)
  library(SingleCellExperiment)
})

NKNOTS <- 8        # chosen from 05e (evaluateK); change here if a different value is chosen
NCORES <- 3

BASE <- Sys.getenv("TRAJ_DIR", "~/traj")
OUT  <- file.path(BASE, "results")
inp  <- readRDS(file.path(BASE, "data", "tradeseq_input.rds"))
cat("Cells:", ncol(inp$counts), "| genes:", nrow(inp$counts), "| knots:", NKNOTS, "\n")

set.seed(14)
t0 <- Sys.time()
sce <- fitGAM(counts = inp$counts, pseudotime = inp$pseudotime,
              cellWeights = inp$cellWeights, U = inp$U, offset = inp$offset,
              nknots = NKNOTS,
              BPPARAM = MulticoreParam(workers = NCORES, RNGseed = 14),
              verbose = TRUE)
cat("fitGAM done in", round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 2), "h\n")
saveRDS(sce, file.path(OUT, "05f_tradeseq_sce.rds"))

conv <- rowData(sce)$tradeSeq$converged
cat("Genes whose fit converged:", sum(conv, na.rm = TRUE), "of", length(conv), "\n")

add_fdr <- function(df, pcol = "pvalue") {
  df$FDR <- p.adjust(df[[pcol]], method = "BH")
  df <- data.frame(gene = rownames(df), df, row.names = NULL)
  df[order(df$FDR, -df$waldStat), ]
}

assoc <- add_fdr(associationTest(sce, lineages = TRUE))
write.csv(assoc, file.path(OUT, "05f_association.csv"), row.names = FALSE)

sve <- add_fdr(startVsEndTest(sce, lineages = TRUE))
write.csv(sve, file.path(OUT, "05f_startVsEnd.csv"), row.names = FALSE)

dend <- add_fdr(diffEndTest(sce))
write.csv(dend, file.path(OUT, "05f_diffEnd.csv"), row.names = FALSE)

patt <- add_fdr(patternTest(sce))
write.csv(patt, file.path(OUT, "05f_pattern.csv"), row.names = FALSE)

cat("\nGenes at FDR < 0.05:\n")
cat("  changing along pseudotime (association):", sum(assoc$FDR < 0.05, na.rm = TRUE), "\n")
cat("  start vs end:                          ", sum(sve$FDR < 0.05, na.rm = TRUE), "\n")
cat("  different between the two ends:        ", sum(dend$FDR < 0.05, na.rm = TRUE), "\n")
cat("  different curve shape between lineages:", sum(patt$FDR < 0.05, na.rm = TRUE), "\n")
cat("\nTop 15 genes changing along pseudotime:\n")
print(head(assoc[, c("gene", "waldStat", "df", "pvalue", "FDR")], 15), row.names = FALSE)

# Fitted curves for plotting on the desktop (100 points per lineage)
sm <- predictSmooth(sce, gene = rownames(sce), nPoints = 100, tidy = TRUE)
write.csv(sm, file.path(OUT, "05f_smoothers.csv"), row.names = FALSE)
cat("\nAll done in", round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 2), "h\n")
