#!/usr/bin/env Rscript
# ============================================================
# 06a_install_check_spacexr.R
# L3-6 Step 1: Attempt spacexr installation, report method
# ============================================================
# Output: writes DECONV_METHOD to cellmech/logs/deconv_method.txt
# Log: tee'd to cellmech/logs/layer3_06a.log

cat("=== 06a: spacexr installation check ===\n")
cat("Date:", format(Sys.time()), "\n\n")

LOG_DIR <- "cellmech/logs"
dir.create(LOG_DIR, showWarnings = FALSE, recursive = TRUE)
METHOD_FILE <- file.path(LOG_DIR, "deconv_method.txt")

# ---- 1. Check if spacexr already installed ----
spacexr_ok <- requireNamespace("spacexr", quietly = TRUE)
cat("spacexr pre-installed:", spacexr_ok, "\n")

if (!spacexr_ok) {
  cat("\nAttempting remotes::install_github('dmcable/spacexr') ...\n")
  tryCatch({
    if (!requireNamespace("remotes", quietly = TRUE)) {
      install.packages("remotes", repos = "https://cloud.r-project.org")
    }
    remotes::install_github("dmcable/spacexr",
                            upgrade = "never",
                            quiet = FALSE,
                            INSTALL_opts = "--no-test-load")
    spacexr_ok <- requireNamespace("spacexr", quietly = TRUE)
    cat("spacexr installed successfully:", spacexr_ok, "\n")
  }, error = function(e) {
    cat("spacexr installation FAILED:", conditionMessage(e), "\n")
    cat("=> Will fall back to native_cellxgene_columns method\n")
  })
}

# ---- 2. Set DECONV_METHOD ----
if (spacexr_ok) {
  DECONV_METHOD <- "RCTD"
  cat("\nDECONV_METHOD = RCTD (spacexr available)\n")
} else {
  DECONV_METHOD <- "native_cellxgene_columns"
  cat("\nDECONV_METHOD = native_cellxgene_columns (spacexr not available)\n")
  cat("NOTE: This method uses the author-provided deconvolution columns already present\n")
  cat("      in the CELLxGENE h5ad obs metadata. Lower-confidence than RCTD.\n")
  cat("      These will be mapped to the fixed ontology for consistency.\n")
}

writeLines(DECONV_METHOD, METHOD_FILE)
cat("Method written to:", METHOD_FILE, "\n")

# ---- 3. Reference QC report ----
cat("\n=== Reference QC ===\n")

REF_PATH <- "cellmech/results/layer3/objects/cxg_gzmk_harmonized.h5ad"

# Read reference info via Python (Python interop path)
# Per Global Constraint: export reference to TSV from Python, not load h5ad in R
# This script reports the reference metadata from what Python already established.

ref_qc <- list(
  ref_file     = REF_PATH,
  tissue_source = "gland",           # confirmed: all cells tissue_source=gland
  n_celltypes   = 14,                # confirmed from obs
  cell_counts   = c(
    Acinar = 31940, Fibroblast = 10344, Plasma = 6780,
    Endothelial = 5523, CD8_T = 4311, Myoepithelial = 3121,
    CD4_T = 3076, Ductal = 3003, Myeloid = 1503,
    B = 1077, Mural = 436, Other = 403, NK = 386, T = 110
  ),
  total_cells   = 72013,
  total_genes   = 35477,             # from raw.var (ENSG IDs)
  raw_counts_ok = TRUE,              # raw.X max=8195 (confirmed integer-like)
  gene_id_type  = "ENSG+symbol_mix", # main.var=symbol/ENSG mix; raw.var=ENSG
  # Overlap with CELLxGENE spatial (ENSG IDs): 31349 / 35477
  gene_overlap_with_cxg_sp = 31349,
  pct_overlap   = round(31349/35477*100, 1),
  immune_celltypes_present = c("B","CD4_T","CD8_T","Plasma","Myeloid","NK","T"),
  # Marker check (from prior target localization, script 01)
  cd3e_present  = TRUE,
  cd19_present  = TRUE,
  actb_present  = TRUE,
  cd40_present  = TRUE,
  cd40lg_present = TRUE,
  cxcl13_present = TRUE,
  preferred_for_cxg_spatial = TRUE,  # same study as CXG captures
  notes = paste(
    "Reference is gland-derived (salivary gland biopsies) from Sjogren study.",
    "14 harmonized cell types covering key immune (B, T, Plasma, Myeloid) and",
    "structural (Acinar, Ductal, Fibroblast, Endothelial, Myoepithelial) lineages.",
    "Gene overlap 88.3% with CXG spatial (ENSG IDs). Raw counts preserved in raw.X.",
    "PREFERRED reference for CXG spatial captures (same GZMK study).",
    sep = " "
  )
)

cat("\nReference file:", ref_qc$ref_file, "\n")
cat("Tissue source:", ref_qc$tissue_source, "(CONFIRMED gland)\n")
cat("Total cells:", ref_qc$total_cells, "\n")
cat("Cell types:", ref_qc$n_celltypes, "\n")
cat("Immune cell types present:", paste(ref_qc$immune_celltypes_present, collapse=", "), "\n")
cat("Gene overlap with CXG spatial:", ref_qc$gene_overlap_with_cxg_sp,
    "/", ref_qc$total_genes, "(", ref_qc$pct_overlap, "% )\n")
cat("Key genes present - CD40:", ref_qc$cd40_present,
    "CD40LG:", ref_qc$cd40lg_present,
    "CD3E:", ref_qc$cd3e_present,
    "CXCL13:", ref_qc$cxcl13_present, "\n")
cat("Raw counts valid:", ref_qc$raw_counts_ok, "\n")
cat("Notes:", ref_qc$notes, "\n")

# Write QC report
qc_df <- data.frame(
  check = names(unlist(ref_qc[c("tissue_source","n_celltypes","total_cells",
                                "total_genes","raw_counts_ok",
                                "gene_overlap_with_cxg_sp","pct_overlap",
                                "preferred_for_cxg_spatial")])),
  value = unlist(ref_qc[c("tissue_source","n_celltypes","total_cells",
                           "total_genes","raw_counts_ok",
                           "gene_overlap_with_cxg_sp","pct_overlap",
                           "preferred_for_cxg_spatial")]),
  stringsAsFactors = FALSE
)
qc_df <- rbind(qc_df,
  data.frame(check="immune_celltypes",
             value=paste(ref_qc$immune_celltypes_present, collapse="|")),
  data.frame(check="DECONV_METHOD", value=DECONV_METHOD),
  data.frame(check="notes", value=ref_qc$notes)
)
rownames(qc_df) <- NULL

QC_OUT <- "cellmech/results/layer3/tables/06_reference_qc.tsv"
dir.create(dirname(QC_OUT), showWarnings = FALSE, recursive = TRUE)
write.table(qc_df, QC_OUT, sep="\t", row.names=FALSE, quote=FALSE)
cat("\nReference QC written to:", QC_OUT, "\n")

cat("\n=== 06a DONE ===\n")
cat("DECONV_METHOD:", DECONV_METHOD, "\n")
