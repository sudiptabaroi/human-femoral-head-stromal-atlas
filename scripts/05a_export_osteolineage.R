# 05a_export_osteolineage.R
# Step 1 of the trajectory analysis (runs on the desktop).
#
# Subsets the osteolineage cells (CAR -> Pre-osteoblast -> Osteoblast ->
# Osteoblast/Early Osteocyte) from the annotated mesenchymal object and exports
# them as plain R objects, so the server needs only Matrix, slingshot, tradeSeq
# and CytoTRACE2 (no Seurat).
#
# Excluded on purpose: THY1+ MSC-like cluster (2), Fibroblast,
# Fibroblast/Articular Chondrocyte, Smooth muscle cell.
#
# Output (in WORK_DIR, outside the repo; not committed):
#   osteolineage_export.rds  list(counts, hvg, scvi, umap, meta)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

WORK_DIR <- Sys.getenv("WORK_DIR", "~/projects/working_data")
REPO     <- "~/projects/human-femoral-head-stromal-atlas"
TAB      <- file.path(REPO, "results", "tables")

# ---- Choice: which scVI clusters (resolution 1.0) to keep --------------------
# Default: all CAR clusters except 2 (the THY1+ MSC match), plus the
# pre-osteoblast and osteoblast clusters. Edit this line to change it.
KEEP <- c("1", "6",            # Adipo-CAR (6 is between Adipo-MSC and THY1+ MSC)
          "4", "5", "7", "13", # Stromal/Osteo-CAR
          "0", "9",            # Pre-osteoblast
          "3",                 # Osteoblast
          "15")                # Osteoblast/Early Osteocyte

seu <- readRDS(file.path(WORK_DIR, "seu_mesenchymal_clusters.rds"))
stopifnot("scVI_clusters" %in% colnames(seu@meta.data),
          "celltype" %in% colnames(seu@meta.data),
          "scvi" %in% Reductions(seu))

sub <- subset(seu, cells = colnames(seu)[as.character(seu$scVI_clusters) %in% KEEP])
rm(seu); invisible(gc())
cat("Cells kept:", ncol(sub), "\n")
print(table(cluster = sub$scVI_clusters, celltype = sub$celltype)[KEEP, , drop = FALSE])

# ---- Counts: all genes (CytoTRACE2 needs the full gene set) ------------------
DefaultAssay(sub) <- "RNA"
if (length(Layers(sub, search = "counts")) > 1) sub <- JoinLayers(sub)
counts <- LayerData(sub, assay = "RNA", layer = "counts")
counts <- counts[Matrix::rowSums(counts > 0) >= 10, ]   # genes detected in >= 10 cells
cat("Genes kept (detected in >= 10 cells):", nrow(counts), "\n")

# ---- Genes for tradeSeq: top 2,000 variable genes within this subset ---------
# Mitochondrial and ribosomal genes are dropped first so they do not take slots.
sub <- FindVariableFeatures(sub, selection.method = "vst", nfeatures = 2500,
                            verbose = FALSE)
hvg <- VariableFeatures(sub)
hvg <- hvg[!grepl("^MT-|^RP[SL]\\d", hvg) & hvg %in% rownames(counts)][1:2000]
cat("Variable genes for tradeSeq:", length(hvg), "\n")

# ---- Embeddings ---------------------------------------------------------------
scvi <- Embeddings(sub, "scvi")
umap_red <- grep("umap", Reductions(sub), value = TRUE, ignore.case = TRUE)
umap_red <- umap_red[grepl("scvi", umap_red, ignore.case = TRUE)]
umap <- if (length(umap_red)) Embeddings(sub, umap_red[1]) else NULL
cat("scVI latent dims:", ncol(scvi),
    "| UMAP:", if (is.null(umap)) "not found (will use saved csv)" else umap_red[1], "\n")

# ---- Metadata -----------------------------------------------------------------
want <- c("scVI_clusters", "celltype", "batch", "sample", "orig.ident", "dataset",
          "nCount_RNA", "nFeature_RNA", "percent.mt")
meta <- sub@meta.data[, intersect(want, colnames(sub@meta.data)), drop = FALSE]
meta$scVI_clusters <- as.character(meta$scVI_clusters)

stopifnot(identical(colnames(counts), rownames(scvi)),
          identical(colnames(counts), rownames(meta)))

out <- list(counts = counts, hvg = hvg, scvi = scvi, umap = umap, meta = meta,
            kept_clusters = KEEP, created = Sys.time())
f <- file.path(WORK_DIR, "osteolineage_export.rds")
saveRDS(out, f)
cat("Saved:", f, "-", round(file.size(f) / 1e6), "MB\n")

# Small record of what went in (safe for the repo: counts only, no expression)
write.csv(as.data.frame(table(cluster = meta$scVI_clusters, celltype = meta$celltype)) |>
            subset(Freq > 0),
          file.path(TAB, "05_osteolineage_cells.csv"), row.names = FALSE)
writeLines(hvg, file.path(WORK_DIR, "05_osteolineage_tradeseq_genes.txt"))  # full list kept out of the repo
