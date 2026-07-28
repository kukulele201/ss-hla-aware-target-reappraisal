#!/usr/bin/env Rscript
# 01_scrna_localize_tier1.R
# Stage B — single-cell cell-type localization of the MR-prioritized genes.
#
# Targets:
#   Tier-1 (pQTL triple-validated): AGER, HLA-E, FKBPL, CHMP1A, MESD, RBP7
#   Tier-2 (eQTL + HEADSpAcE replication, coloc equivocal): HLA-DRB5, ALDH2
#   Positive controls: HLA-DRA (MHC-II proxy), TXNRD1 (prior ferroptosis),
#                      EGFR (canonical HNSCC)
#
# Data sources (reuse from prior HNSCC ferroptosis project, read-only):
#   a. GSE103322 (Puram 2017, 5,902 cells, 10 cell types) — fastest starter
#   b. GSE234933 (MGH HNSCC, 187K cells, 14 samples incl HPV+/-) — needs raw
#      reload from tar if expression not pre-saved
#   c. CellxGENE HPV-neg atlas (3 h5ad) + oropharynx HPV+/- h5ad
#
# Outputs (under results/figures/ and results/tables/):
#   - FigS_scrna_dotplot.{pdf,png,meta.json}  (dot plot: gene x cell-type, per dataset)
#   - FigS_scrna_umap_<gene>.{pdf,png}        (UMAP overlay per target, 1 panel per gene)
#   - scrna_tier1_expression_summary.tsv      (mean/pct-expr per gene x celltype x dataset)
#
# NOTE: This script is a scaffold. Running it does NOT require Stage A full data;
# only the processed single-cell files below. It will fail cleanly with a
# "SKIP: no data" message if a given dataset isn't available.

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(ggplot2)
})
`%||%` <- function(a, b) if (is.null(a)) b else a
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R"); cfg <- load_config()

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables",  recursive = TRUE, showWarnings = FALSE)

TIER1  <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")
TIER2  <- c("HLA-DRB5","ALDH2")
CONTRL <- c("HLA-DRA","TXNRD1","EGFR")
TARGETS <- unique(c(TIER1, TIER2, CONTRL))
cat("Targets:", paste(TARGETS, collapse = ", "), "\n")

# =============================================================================
# Helper: per (cell-type, gene) mean expression + pct-expressed
# =============================================================================
expr_per_ct <- function(mat, ct_vec, genes) {
  stopifnot(ncol(mat) == length(ct_vec))
  g_hit <- intersect(rownames(mat), genes)
  if (!length(g_hit)) return(NULL)
  out <- list()
  ct_u <- unique(as.character(ct_vec))
  for (ct in ct_u) {
    cells <- which(ct_vec == ct)
    if (!length(cells)) next
    sub <- mat[g_hit, cells, drop = FALSE]
    out[[length(out)+1]] <- data.table(
      gene = g_hit,
      cell_type = ct,
      n_cells = length(cells),
      mean_expr = as.numeric(Matrix::rowMeans(sub)),
      pct_expr  = as.numeric(Matrix::rowSums(sub > 0)) / length(cells))
  }
  rbindlist(out)
}

# =============================================================================
# Dataset 1 — GSE103322 (Puram 2017, SCE of 5,902 cells)
# =============================================================================
GSE103322_RDS <- "/data/sequencing/hnscforgemini/data/processed/scrna_processed.rds"

tbl_all <- list()

if (file.exists(GSE103322_RDS)) {
  cat("\n[1/3] Loading GSE103322 (Puram 2017, n=5,902)...\n")
  obj <- readRDS(GSE103322_RDS)
  sce <- obj$data
  # Expression matrix — use logcounts if available else counts
  assay_nm <- if ("logcounts" %in% SummarizedExperiment::assayNames(sce)) "logcounts" else SummarizedExperiment::assayNames(sce)[1]
  mat <- SummarizedExperiment::assay(sce, assay_nm)
  ct  <- as.character(sce$cell_type)
  cat(sprintf("  matrix %s: %d genes x %d cells; cell types: %s\n",
              assay_nm, nrow(mat), ncol(mat),
              paste(table(ct), collapse = ", ")))
  d <- expr_per_ct(mat, ct, TARGETS)
  if (!is.null(d)) { d[, dataset := "GSE103322"]; tbl_all[[length(tbl_all)+1]] <- d }
} else {
  cat("[1/3] GSE103322 SCE not found — skipping.\n")
}

# =============================================================================
# Dataset 2 — GSE234933 (MGH HNSCC, 187K cells, 14 samples incl HPV+/-)
# =============================================================================
# The pre-processed merged.rds holds metadata only (no expression).
# Expression: must reload from raw tar + annotation if not already in a Seurat
# object. Placeholder — will be filled once we pre-process the tar.
# In the meantime, if gse234933_seurat.rds or similar exists, use that.
GSE234933_CANDIDATES <- c(
  "data/processed/scrna/gse234933_seurat.rds",
  "/data/sequencing/hnscforgemini/data/processed/gse234933_seurat.rds",
  "/data/sequencing/hnscforgemini/data/processed/gse234933_expr.rds"
)
gse234933_file <- GSE234933_CANDIDATES[file.exists(GSE234933_CANDIDATES)][1]
if (is.na(gse234933_file)) {
  cat("\n[2/3] GSE234933 Seurat not found. TODO: pre-process from\n")
  cat("  /data/sequencing/hnscforgemini/hnsc/geo234933/GSE234933_MGH_HNSCC_gex_raw_counts.tar.gz\n")
  cat("  + GSE234933_MGH_HNSCC_cell_annotation.txt.gz\n")
  cat("  Writing preprocessing stub to scripts/04_validation/01a_gse234933_preprocess.R ...\n")
} else {
  cat(sprintf("\n[2/3] Loading GSE234933 from %s ...\n", gse234933_file))
  s <- readRDS(gse234933_file)
  if (inherits(s, "Seurat")) {
    if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat required for GSE234933")
    mat <- Seurat::GetAssayData(s, layer = "data")
    ct  <- as.character(s$major_state %||% s$subclustering %||% s$celltype)
    cat(sprintf("  matrix: %d genes x %d cells; major_state: %s\n",
                nrow(mat), ncol(mat),
                paste(names(sort(table(ct), decreasing=TRUE)), collapse=", ")))
    d <- expr_per_ct(mat, ct, TARGETS)
    if (!is.null(d)) { d[, dataset := "GSE234933"]; tbl_all[[length(tbl_all)+1]] <- d }

    # HPV-stratified: cell-type x HPV status
    hpv <- as.character(s$`HPV-Status` %||% s$HPV_Status %||% s$HPV.Status)
    if (length(hpv) == ncol(mat) && any(!is.na(hpv))) {
      hpv2 <- ifelse(grepl("Pos|\\+", hpv, ignore.case = TRUE), "HPV+",
              ifelse(grepl("Neg|-",  hpv, ignore.case = TRUE), "HPV-", NA_character_))
      ct_hpv <- paste(ct, hpv2, sep = "|")
      ct_hpv[is.na(hpv2)] <- NA
      keep <- !is.na(ct_hpv)
      d_hpv <- expr_per_ct(mat[, keep, drop = FALSE], ct_hpv[keep], TARGETS)
      if (!is.null(d_hpv)) {
        d_hpv[, c("cell_type","hpv_status") := tstrsplit(cell_type, "\\|", fixed = FALSE)]
        fwrite(d_hpv, "results/tables/scrna_tier1_expression_gse234933_hpv.tsv", sep = "\t")
        cat(sprintf("  Wrote HPV-stratified table (%d rows)\n", nrow(d_hpv)))
      }
    } else {
      cat("  [note] HPV-Status metadata not found or length-mismatched — skipping HPV stratification\n")
    }
  }
}

# =============================================================================
# Dataset 3 — CellxGENE HPV-neg atlas (3 h5ad files, ~14 GB total)
# =============================================================================
# For scaffolding, only record file presence + defer read to a Python script
# (scanpy). We'll write a Python helper `01b_cellxgene_localize.py` below.
CX_DIR <- "/data/sequencing/hnscforgemini/hnsc/scRNA"
h5ads <- list.files(CX_DIR, pattern = "\\.h5ad$", full.names = TRUE)
cat(sprintf("\n[3/3] CellxGENE h5ad files found: %d\n", length(h5ads)))
for (f in h5ads) cat("  -", basename(f), "\n")
cat("  Python helper: scripts/04_validation/01b_cellxgene_localize.py (scanpy)\n")

# =============================================================================
# Combine + save summary table
# =============================================================================
if (!length(tbl_all)) {
  cat("\n[WARN] No expression summary produced from any dataset.\n")
} else {
  tbl <- rbindlist(tbl_all, fill = TRUE)
  fwrite(tbl, "results/tables/scrna_tier1_expression_summary.tsv", sep = "\t")
  cat(sprintf("\nWrote results/tables/scrna_tier1_expression_summary.tsv  (%d rows)\n", nrow(tbl)))

  # ------ Dot plot: gene x cell-type, first available dataset ------
  tbl[, tier := fifelse(gene %in% TIER1, "Tier1_pQTL",
                 fifelse(gene %in% TIER2, "Tier2_eQTL", "Control"))]
  p <- ggplot(tbl, aes(x = cell_type, y = factor(gene, levels = TARGETS),
                       size = pct_expr, color = mean_expr)) +
    geom_point() + facet_wrap(~ dataset, scales = "free_x", nrow = 1) +
    scale_color_viridis_c() +
    scale_size_continuous(range = c(0.5, 4), labels = scales::percent,
                          breaks = c(0.05, 0.2, 0.5, 0.8)) +
    theme_minimal(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid = element_blank(),
          strip.text = element_text(size = 7),
          legend.key.size = unit(0.4, "cm")) +
    labs(x = NULL, y = NULL, size = "% expressing", color = "mean log-expr",
         title = "Tier-1 MR targets: per-cell-type expression (HNSCC scRNA)")
  # NC-compliant width: single-column 8 cm, but dotplot for ~13 genes × ~10 CT
  # wants more; use 12 cm.
  w_cm <- 12
  ggsave("results/figures/FigS_scrna_dotplot_tier1.pdf", p, width = w_cm, height = 7,
         units = "cm", device = cairo_pdf)
  ggsave("results/figures/FigS_scrna_dotplot_tier1.png", p, width = w_cm, height = 7,
         units = "cm", dpi = 300)
  meta <- list(title = "Cell-type-resolved expression of Tier-1 MR targets",
               targets = TARGETS, datasets = unique(tbl$dataset),
               source_script = "scripts/04_validation/01_scrna_localize_tier1.R",
               source_data   = "results/tables/scrna_tier1_expression_summary.tsv")
  jsonlite::write_json(meta, "results/figures/FigS_scrna_dotplot_tier1.meta.json",
                       pretty = TRUE, auto_unbox = TRUE)
  cat("Saved FigS_scrna_dotplot_tier1.{pdf,png,meta.json}\n")
}

`%||%` <- function(a, b) if (is.null(a)) b else a
