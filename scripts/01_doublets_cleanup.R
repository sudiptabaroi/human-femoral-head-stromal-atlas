#!/usr/bin/env Rscript
# ============================================================
# 01_doublets_existing_objects.R
# Purpose : Detect doublets per sample on the raw (all-cell-type)
#           objects, then remove them from the lean mesenchymal
#           object. Also flags the clusters identified as
#           low-quality / contaminant in the scVI review.
# Run     : in RStudio, one section at a time (memory-friendly)
# Note    : works from intermediate objects built earlier from the
#           GEO downloads (per-dataset QC + mesenchymal subset). The
#           full GEO-to-result pipeline is added in later scripts.
# ============================================================

# ---- 0. Packages (first run only) ---------------------------
# options(repos = c(CRAN = sprintf("https://packagemanager.posit.co/cran/__linux__/%s/latest",
#                                  system("lsb_release -cs", intern = TRUE))))
# install.packages("BiocManager")
# BiocManager::install(c("scDblFinder", "SingleCellExperiment"))

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(BiocParallel)
})

# Folder holding the per-dataset raw Seurat objects (seu_169_raw.rds, seu_253_raw.rds)
RAW_DIR <- Sys.getenv("RAW_DIR", "path/to/raw_objects")
WORK    <- Sys.getenv("WORK_DIR", "path/to/working_data")
set.seed(42)

# ---- 1. Split each raw object into small per-sample files ----
# Memory-light: never join layers or convert the whole object.
# Peak memory = one raw object, once. Then R works on one sample at a time.
SPLIT_DIR <- file.path(WORK, "per_sample_counts")
dir.create(SPLIT_DIR, showWarnings = FALSE)

split_to_samples <- function(rds_path) {
  message("Loading ", basename(rds_path))
  seu <- readRDS(rds_path)
  lyr <- Layers(seu[["RNA"]], search = "counts")
  message("  cells: ", ncol(seu), " | count layers: ", length(lyr))

  if (length(lyr) > 1) {
    # Already split by sample: save each layer as-is
    for (l in lyr) {
      m <- LayerData(seu, assay = "RNA", layer = l)
      m <- m[, colSums(m) > 0, drop = FALSE]
      saveRDS(m, file.path(SPLIT_DIR, paste0(l, ".rds")))
      message("  saved ", l, " (", ncol(m), " cells)")
      rm(m); gc()
    }
  } else {
    # One joined layer: split by the sample column
    m_all <- LayerData(seu, assay = "RNA", layer = lyr)
    smp <- seu$sample; dset <- unique(seu$dataset)
    rm(seu); gc()
    for (s in unique(smp)) {
      m <- m_all[, smp == s, drop = FALSE]
      saveRDS(m, file.path(SPLIT_DIR, paste0("counts.", s, ".", dset, ".rds")))
      message("  saved ", s, " (", ncol(m), " cells)")
      rm(m); gc()
    }
    rm(m_all)
  }
  if (exists("seu")) rm(seu)
  gc()
}

# Run ONE line, then restart R (Session > Restart R) before the next,
# so memory is fully released between the two large objects.
split_to_samples(file.path(RAW_DIR, "seu_169_raw.rds"))
# --- restart R, reload packages + RAW_DIR/WORK/SPLIT_DIR lines, then: ---
split_to_samples(file.path(RAW_DIR, "seu_253_raw.rds"))

# ---- 2. Call doublets one sample at a time -------------------
files <- list.files(SPLIT_DIR, pattern = "^counts\\..*\\.rds$", full.names = TRUE)
dbl_list <- list()
for (f in files) {
  tag <- sub("^counts\\.", "", sub("\\.rds$", "", basename(f)))   # e.g. H21.GSE253355
  out_csv <- file.path(SPLIT_DIR, paste0("dbl_", tag, ".csv"))
  if (file.exists(out_csv)) { message("skip ", tag, " (done)"); next }   # resume-safe

  m   <- readRDS(f)
  sce <- SingleCellExperiment(assays = list(counts = m)); rm(m)
  sce <- scDblFinder(sce, BPPARAM = SerialParam())
  res <- data.frame(cell      = colnames(sce),
                    sample    = sub("\\.GSE[0-9]+$", "", tag),
                    dataset   = ifelse(grepl("^S[0-9]", tag), "GSE169396", "GSE253355"),
                    dbl_score = sce$scDblFinder.score,
                    dbl_class = sce$scDblFinder.class)
  write.csv(res, out_csv, row.names = FALSE)
  message(tag, ": ", sum(res$dbl_class == "doublet"), " doublets / ", nrow(res))
  rm(sce, res); gc()
}

dbl <- do.call(rbind, lapply(list.files(SPLIT_DIR, "^dbl_.*\\.csv$", full.names = TRUE), read.csv))
write.csv(dbl, file.path(WORK, "doublet_calls_all.csv"), row.names = FALSE)
print(table(dbl$dataset, dbl$dbl_class))
print(round(prop.table(table(dbl$sample, dbl$dbl_class), 1), 3))

# ---- 3. Match barcodes to the lean mesenchymal object -------
lean <- readRDS(file.path(WORK, "seu_mesenchymal_lean.rds"))

# Cell names differ between objects (prefixes), so match on sample + core barcode.
# Core barcode = the part after the last underscore (e.g. AAACCCAGTGCGGTAA-1)
lean_key <- paste(lean$sample, sub(".*_", "", colnames(lean)))
dbl_key  <- paste(dbl$sample,  sub(".*_", "", dbl$cell))
message("Barcode match rate: ", round(mean(lean_key %in% dbl_key) * 100, 1), "%")

idx <- match(lean_key, dbl_key)
lean$dbl_class <- dbl$dbl_class[idx]
lean$dbl_score <- dbl$dbl_score[idx]
print(table(lean$dbl_class, useNA = "ifany"))

# ---- 4. Bring in scVI clusters from Colab (EXPLORATORY run, all 23,798 cells) ----
# Download scvi_clusters.csv from Drive (stromal_atlas/scvi_output/) into WORK first.
scvi <- read.csv(file.path(WORK, "scvi_clusters.csv"), row.names = 1)
lean$leiden_scvi <- as.character(scvi[colnames(lean), "leiden_scvi"])

# Validation: do doublets concentrate in the suspected clusters (10, 14)?
tab <- table(lean$leiden_scvi, lean$dbl_class, useNA = "ifany")
print(tab)
print(round(prop.table(tab, 1), 3))

# ---- 5. Clean -----------------------------------------------
# Remove: called doublets, plus clusters flagged in the scVI review
#   8  = Qiu-only, very low complexity (23 cells)
#   10 = stromal + immune (PTPRC) markers, high gene counts
#   12 = low complexity, broad mito %
#   14 = stromal + endothelial (PECAM1) markers, high gene counts
#   16 = weak markers + elevated doublet share (45 cells)
drop_clusters <- c("8", "10", "12", "14", "16")

keep <- (is.na(lean$dbl_class) | lean$dbl_class == "singlet") &
        !(lean$leiden_scvi %in% drop_clusters)

message("Cells before: ", ncol(lean), " | after: ", sum(keep),
        " | removed: ", sum(!keep))

clean <- subset(lean, cells = colnames(lean)[keep])
print(table(clean$dataset))
print(table(clean$sample))

# Batch for integration: each GSE253355 donor separate; GSE169396 samples pooled
# (individual GSE169396 samples have ~40-180 cells after cleaning; see docs/analysis_decisions.md)
clean$batch <- ifelse(clean$dataset == "GSE169396", "GSE169396", clean$sample)
print(table(clean$batch))

saveRDS(clean, file.path(WORK, "seu_mesenchymal_clean.rds"))

# ---- 6. Export clean counts for scVI (notebooks/04_scvi_integration.ipynb) ----
library(Matrix)
out <- file.path(WORK, "scvi_export_clean")
dir.create(out, showWarnings = FALSE)
writeMM(LayerData(clean, assay = "RNA", layer = "counts"), file.path(out, "counts.mtx"))
write.csv(data.frame(gene = rownames(clean)), file.path(out, "genes.csv"), row.names = FALSE)
write.csv(clean@meta.data, file.path(out, "metadata.csv"))

# Keep a record of which cells were removed and why
removed <- data.frame(
  cell        = colnames(lean)[!keep],
  sample      = lean$sample[!keep],
  leiden_scvi = lean$leiden_scvi[!keep],
  dbl_class   = lean$dbl_class[!keep]
)
write.csv(removed, file.path(WORK, "removed_cells.csv"), row.names = FALSE)

sessionInfo()
