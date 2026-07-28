#!/usr/bin/env Rscript
# 18_geo_bulk_de_stageE.R  — Stage E (bulk GEO meta-analysis)
# Independent bulk-tissue transcriptomic validation for Tier-1/2 candidates
# + classical positive controls.
#
# Datasets (per v5 plan):
#   GSE10334 — Demmer 2008, gingival biopsy, healthy vs perio-affected, ~247 samples
#   GSE16134 — Papapanou 2009, same paradigm, ~310 samples, HG-U133 Plus 2
#   GSE106090 — tertiary (smaller)
#   GSE79705  — tertiary
#
# Output:
#   results/tables/stageE_bulk_de_{gse}.tsv  (per-gene log2FC + adj.P)
#   results/tables/stageE_bulk_de_meta.tsv   (meta-analysis across datasets)

suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(data.table)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))
dir.create("data/gwas/geo_bulk", recursive=TRUE, showWarnings=FALSE)
options(GEOquery.inmemory.gpl = FALSE, timeout = 600)
Sys.setenv(VROOM_CONNECTION_SIZE = "262144")

# Target gene panel
TARGETS <- c("FGF2","AKT3","CXCL8","AGER",              # Tier-1/2
             "TNFSF11","TNFRSF11B","TNF","IL12B","IL4R","IL6","IL6R",  # positive controls
             "C3","AIF1","MMP9","MMP2","HMGB1","S100A8","S100A9",      # mechanism
             "PCSK9","LPA")                                               # negative controls

GSES <- c("GSE10334","GSE16134","GSE106090","GSE79705")

# ---- Helper: load one dataset ----
load_gse <- function(gse_id) {
  cat(sprintf("\n=== Loading %s ===\n", gse_id))
  geo_dir <- file.path("data/gwas/geo_bulk", gse_id)
  dir.create(geo_dir, showWarnings=FALSE, recursive=TRUE)
  gse <- tryCatch(
    getGEO(gse_id, destdir=geo_dir, GSEMatrix=TRUE, getGPL=TRUE),
    error = function(e){cat("  getGEO err:",conditionMessage(e),"\n"); NULL})
  if (is.null(gse)) return(NULL)
  # Handle multi-set GSEs
  es <- gse[[1]]
  cat(sprintf("  samples: %d  probes: %d\n", ncol(es), nrow(es)))
  cat(sprintf("  platform: %s\n", annotation(es)))
  es
}

# ---- Helper: get perio vs healthy labels (dataset-specific heuristics) ----
get_groups <- function(es, gse_id) {
  pd <- pData(es)
  # Search several candidate columns for healthy/diseased labels
  cand_cols <- c(
    "source_name_ch1", "title",
    "characteristics_ch1", "characteristics_ch1.1",
    "tissue", "disease_state", "disease status:ch1",
    "disease state:ch1", "tissue:ch1", "status:ch1")
  text_cols <- cand_cols[cand_cols %in% names(pd)]
  if (!length(text_cols)) text_cols <- grep("ch1", names(pd), value=TRUE)

  # Concatenate text per sample
  txt <- apply(pd[, text_cols, drop=FALSE], 1,
               function(x) paste(tolower(as.character(x)), collapse=" | "))
  # Classify
  dz <- character(length(txt))
  dz[] <- NA_character_
  # Positive: perio / affected / diseased / inflamed / lesion / PD+/PD affected
  dz[grepl("perio|affected|diseased|inflam|lesion|pd\\+|disease site|pd site", txt, ignore.case=TRUE)] <- "perio"
  dz[grepl("healthy|control|normal|unaffected|pd-|pd \\(.*neg|healthy site", txt, ignore.case=TRUE)] <- "healthy"
  cat("  Group assignment:\n"); print(table(dz, useNA="ifany"))
  if (sum(dz == "perio", na.rm=TRUE) < 3 || sum(dz == "healthy", na.rm=TRUE) < 3) {
    cat("  [WARN] too few samples in one group. Showing head of text columns for debugging:\n")
    print(head(pd[, text_cols, drop=FALSE], 5))
  }
  dz
}

# ---- Helper: map probes to gene symbols via fData ----
probe_to_symbol <- function(es) {
  fd <- fData(es)
  sym_cols <- c("Gene Symbol","gene_symbol","Symbol","GeneSymbol",
                "gene_assignment","geneSymbol","GENE_SYMBOL","symbol")
  pick <- intersect(sym_cols, names(fd))[1]
  if (is.na(pick) || !nzchar(pick)) {
    cat("  [WARN] no gene symbol column in fData. cols:",
        paste(head(names(fd), 10), collapse=", "),"\n")
    return(NULL)
  }
  sym <- as.character(fd[[pick]])
  # Some affy annotations have "SYM1 /// SYM2" — take first
  sym <- sub(" */// *.*$", "", sym)
  sym[sym == "" | sym == "---"] <- NA
  setNames(sym, rownames(fd))
}

# ---- DE per dataset ----
de_one_gse <- function(gse_id) {
  es <- load_gse(gse_id)
  if (is.null(es)) return(NULL)
  dz <- get_groups(es, gse_id)
  keep <- !is.na(dz)
  if (sum(keep) < 10) { cat("  too few classified samples — skip\n"); return(NULL) }
  es <- es[, keep]
  dz <- factor(dz[keep], levels=c("healthy","perio"))
  sym_map <- probe_to_symbol(es)
  if (is.null(sym_map)) return(NULL)

  X <- exprs(es)
  # Log-transform if data look like raw counts/intensities
  mx <- max(X, na.rm=TRUE)
  if (mx > 50) { X <- log2(X + 1); cat("  log2-transformed expr (max was ", mx, ")\n") }
  X[!is.finite(X)] <- NA

  design <- model.matrix(~dz)
  fit <- lmFit(X, design)
  fit <- eBayes(fit)
  tt  <- topTable(fit, coef="dzperio", number=Inf, sort.by="none")
  tt$probe <- rownames(tt)
  tt$gene  <- sym_map[tt$probe]

  # Collapse to gene level (take probe with lowest adj.P per gene)
  dt <- as.data.table(tt)
  dt <- dt[!is.na(gene) & gene != ""]
  dt_gene <- dt[order(adj.P.Val)][, .SD[1], by=gene]

  dt_gene[, gse := gse_id]
  dt_gene[, n_case := sum(dz == "perio")]
  dt_gene[, n_ctrl := sum(dz == "healthy")]
  dt_gene
}

# ---- Run all datasets ----
all_de <- list()
for (g in GSES) {
  res <- tryCatch(de_one_gse(g),
                  error = function(e){cat(sprintf("ERR %s: %s\n", g, conditionMessage(e))); NULL})
  if (!is.null(res)) all_de[[g]] <- res
}

if (!length(all_de)) { cat("\nNo datasets produced DE — aborting.\n"); quit(save="no") }

# ---- Per-target summary ----
cat("\n\n========== TARGETS ==========\n")
for (g in TARGETS) {
  cat(sprintf("\n--- %s ---\n", g))
  for (gse in names(all_de)) {
    sub <- all_de[[gse]][gene == g]
    if (!nrow(sub)) { cat(sprintf("  %-12s NOT detected\n", gse)); next }
    star <- ifelse(sub$adj.P.Val < 0.05, "***",
            ifelse(sub$P.Value  < 0.05, "**",
            ifelse(sub$P.Value  < 0.1,  "*", "")))
    cat(sprintf("  %-12s n=%d/%d  log2FC=%+.2f  P=%.2e  adj.P=%.2e %s\n",
                gse, sub$n_case, sub$n_ctrl,
                sub$logFC, sub$P.Value, sub$adj.P.Val, star))
  }
}

# ---- Save per-dataset ----
for (gse in names(all_de)) {
  out <- sprintf("results/tables/stageE_bulk_de_%s.tsv", tolower(gse))
  # keep only target rows + all druggable maybe
  fwrite(all_de[[gse]][gene %in% TARGETS], out, sep="\t")
  cat(sprintf("Saved per-gene target DE: %s\n", out))
}

# ---- Meta-analysis per gene (inverse-variance weighted on log2FC) ----
cat("\n========== META-ANALYSIS (IVW across datasets) ==========\n")
meta_rows <- list()
for (g in TARGETS) {
  rows <- rbindlist(lapply(all_de, function(dt) dt[gene == g]), fill=TRUE)
  if (!nrow(rows)) { cat(sprintf("  %s: no data in any GSE\n", g)); next }
  # Use log2FC + approximate SE from t-stat: SE = log2FC / t
  rows[, se_fc := abs(logFC / t)]
  rows <- rows[is.finite(se_fc) & se_fc > 0]
  if (!nrow(rows)) next
  wgts <- 1 / (rows$se_fc^2)
  b_m  <- sum(rows$logFC * wgts) / sum(wgts)
  se_m <- sqrt(1 / sum(wgts))
  p_m  <- 2 * pnorm(-abs(b_m / se_m))
  Q    <- sum(wgts * (rows$logFC - b_m)^2)
  df   <- nrow(rows) - 1
  Q_p  <- if (df > 0) pchisq(Q, df, lower.tail=FALSE) else NA_real_
  meta_rows[[g]] <- data.table(
    gene = g,
    n_datasets = nrow(rows),
    log2FC_meta = b_m,
    SE_meta = se_m,
    P_meta = p_m,
    Q_p = Q_p,
    direction = ifelse(b_m > 0, "UP", "DOWN"))
  cat(sprintf("  %-10s  k=%d  log2FC_meta=%+.3f  SE=%.3f  P=%.2e  Q_p=%s\n",
              g, nrow(rows), b_m, se_m, p_m,
              if (is.na(Q_p)) "NA" else sprintf("%.3f", Q_p)))
}
meta_dt <- rbindlist(meta_rows, fill=TRUE)
fwrite(meta_dt, "results/tables/stageE_bulk_de_meta.tsv", sep="\t")

# Stage K Column verdict
cat("\n========== Stage K Bulk-Tissue Column ==========\n")
stage_a_dir <- c(FGF2=+1, CXCL8=+1, AKT3=-1, AGER=-1)
for (g in c("FGF2","CXCL8","AKT3","AGER")) {
  row <- meta_dt[gene == g]
  if (!nrow(row)) { cat(sprintf("  %-6s  no data\n", g)); next }
  sd_ <- sign(row$log2FC_meta)
  match <- sd_ == stage_a_dir[g]
  cat(sprintf("  %-6s  Stage A dir = %+d  Bulk meta dir = %s  log2FC=%+.2f  P=%.2e  %s\n",
              g, stage_a_dir[g],
              ifelse(sd_ > 0, "UP", "DOWN"),
              row$log2FC_meta, row$P_meta,
              if (match) "✓ CONCORDANT" else "✗ discordant"))
}

cat("\nDone.\n")
