#!/usr/bin/env Rscript
# 01a_gse234933_preprocess.R
# Build a merged Seurat object for GSE234933 (MGH HNSCC, 187K cells, 14 samples
# inc HPV+/-), enriched with the provided cell_annotation.txt.gz (subclustering,
# major_state, minor_state, projecTIL_subtype) and the sample_annotation
# (Sex/Age/HPV-Status/Smoking/anatomic site).
# Input:
#   /data/sequencing/hnscforgemini/hnsc/geo234933/{cell,sample}_annotation.txt.gz
#   /data/sequencing/hnscforgemini/hnsc/geo234933/GSE234933_MGH_HNSCC_gex_raw_counts.tar.gz
#   (contains one *_gex_raw_counts.rds per sample: sparse dgCMatrix)
# Output:
#   data/processed/scrna/gse234933_seurat.rds  (Seurat v5 with normalized data)
#
# Runtime: ~15-30 min for first build; ~6 GB RAM. Idempotent: skips if output
# already exists.

suppressPackageStartupMessages({
  library(data.table); library(Matrix)
  library(Seurat)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))

OUT <- "data/processed/scrna/gse234933_seurat.rds"
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
if (file.exists(OUT) && !as.logical(Sys.getenv("FORCE","FALSE"))) {
  cat("[skip] ", OUT, " exists. Set FORCE=TRUE to rebuild.\n"); quit(save="no")
}

RAW_DIR <- "/data/sequencing/hnscforgemini/hnsc/geo234933"
TAR <- file.path(RAW_DIR, "GSE234933_MGH_HNSCC_gex_raw_counts.tar.gz")
CELL_ANN <- file.path(RAW_DIR, "GSE234933_MGH_HNSCC_cell_annotation.txt.gz")
SAMP_ANN <- file.path(RAW_DIR, "GSE234933_MGH_HNSCC_sample_annotation.txt.gz")
stopifnot(file.exists(TAR), file.exists(CELL_ANN), file.exists(SAMP_ANN))

cell_ann <- fread(cmd = paste("zcat", CELL_ANN))
samp_ann <- fread(cmd = paste("zcat", SAMP_ANN))
setnames(samp_ann, gsub(" ", ".", names(samp_ann)))
cat(sprintf("cells annotated: %d  samples: %d\n", nrow(cell_ann), nrow(samp_ann)))

# Extract tar contents to a temp dir (once)
tmp <- file.path(tempdir(), "gse234933_tar")
if (!dir.exists(tmp)) {
  dir.create(tmp, recursive = TRUE)
  cat("Extracting tar to", tmp, " (~1 min)...\n")
  untar(TAR, exdir = tmp)
}
rds_files <- list.files(tmp, pattern = "_gex_raw_counts\\.rds$", full.names = TRUE)
cat(sprintf("sample-level RDS files: %d\n", length(rds_files)))

# Per-sample: read sparse count matrix, prefix cell barcodes with sample ID,
# then cbind into one big matrix. Use Matrix::cbind for speed.
mat_list <- list(); cells_kept <- character(0)
for (i in seq_along(rds_files)) {
  f <- rds_files[i]
  sid <- sub("_gex_raw_counts\\.rds$","", basename(f))
  mi  <- readRDS(f)
  # Per-sample RDS already has barcodes in the form "<sid>_AAACCTG...-1"
  # matching cell_ann$sample_barcode. Do NOT re-prefix.
  keep <- intersect(colnames(mi), cell_ann$sample_barcode)
  if (!length(keep)) { cat("  ",sid,": 0 annotated cells; skip\n"); next }
  mi <- mi[, keep, drop = FALSE]
  mat_list[[length(mat_list)+1]] <- mi
  cells_kept <- c(cells_kept, keep)
  cat(sprintf("  [%d/%d] %s  %d genes x %d cells\n",
              i, length(rds_files), sid, nrow(mi), ncol(mi)))
  flush.console()
}
# Align genes (intersect to common set if needed)
genes <- Reduce(intersect, lapply(mat_list, rownames))
cat(sprintf("common genes: %d\n", length(genes)))
mat_list <- lapply(mat_list, function(m) m[genes, , drop = FALSE])
big <- do.call(cbind, mat_list)
cat(sprintf("merged: %d genes x %d cells\n", nrow(big), ncol(big)))

# Build Seurat object + join metadata (cell_ann + sample_ann)
meta <- cell_ann[match(colnames(big), cell_ann$sample_barcode)]
meta <- merge(meta, samp_ann, by.x = "sample", by.y = "Sample", all.x = TRUE, sort = FALSE)
setDF(meta); rownames(meta) <- meta$sample_barcode

s <- CreateSeuratObject(counts = big, meta.data = meta,
                        project = "GSE234933")
cat(sprintf("Seurat object: %d genes x %d cells\n", nrow(s), ncol(s)))
s <- NormalizeData(s, verbose = FALSE)

saveRDS(s, OUT)
cat("Wrote ", OUT, "\n")
cat("HPV status:\n"); print(table(s$`HPV-Status`, useNA = "ifany"))
cat("Major state:\n"); print(table(s$major_state, useNA = "ifany"))
