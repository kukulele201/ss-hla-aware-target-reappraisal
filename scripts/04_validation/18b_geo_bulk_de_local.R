#!/usr/bin/env Rscript
# 18b_geo_bulk_de_local.R  — Stage E using LOCAL GEO series-matrix files.
# getGEO() FTP kept timing out at 120s for large files; we pre-downloaded via
# aria2 multi-connection. Here we parse the series_matrix.txt.gz directly.
#
# Gene symbol mapping: GSE10334 + GSE16134 are both Affymetrix HG-U133 Plus 2
# (GPL570). We use `hgu133plus2.db` bioconductor annotation.
# GSE79705 dropped (all samples are healthy, from edentulous sites of perio
# patients — no contrast).
# GSE106090 handled with fData-embedded annotation if present.

suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(data.table)
  library(AnnotationDbi); library(hgu133plus2.db)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

TARGETS <- c("FGF2","AKT3","CXCL8","AGER",
             "TNFSF11","TNFRSF11B","TNF","IL12B","IL4R","IL6","IL6R",
             "C3","AIF1","MMP9","MMP2","HMGB1","S100A8","S100A9",
             "PCSK9","LPA")

# ---- Helper: parse local series_matrix.txt.gz into ExpressionSet ----
parse_local_gse <- function(path) {
  cat(sprintf("Parsing %s\n", path))
  gse <- getGEO(filename = path, GSEMatrix = TRUE, getGPL = FALSE)
  cat(sprintf("  samples: %d  probes: %d  platform: %s\n",
              ncol(gse), nrow(gse), annotation(gse)))
  gse
}

# ---- Group labeling (dataset-specific heuristics) ----
get_groups <- function(es, gse_id) {
  pd <- pData(es)
  # Use the main descriptor columns
  cand <- c("source_name_ch1","title","characteristics_ch1","characteristics_ch1.1",
            "tissue:ch1","disease state:ch1","tissue","status:ch1")
  cand <- intersect(cand, names(pd))
  txt <- apply(pd[, cand, drop=FALSE], 1,
               function(x) paste(tolower(as.character(x)), collapse=" | "))
  dz <- rep(NA_character_, length(txt))
  if (gse_id == "GSE10334") {
    # Demmer 2008: "healthy" vs "affected" gingival tissue (paired within subject)
    dz[grepl("affected|diseased|inflam", txt)] <- "perio"
    dz[grepl("healthy", txt)] <- "healthy"
  } else if (gse_id == "GSE16134") {
    # Papapanou 2009: "healthy" vs "diseased"
    dz[grepl("diseased|affected|inflam|perio", txt)] <- "perio"
    dz[grepl("healthy|control", txt)] <- "healthy"
  } else if (gse_id == "GSE106090") {
    dz[grepl("periodontitis|diseased|affected", txt)] <- "perio"
    dz[grepl("healthy|control", txt)] <- "healthy"
  }
  cat("  Group table:\n"); print(table(dz, useNA="ifany"))
  dz
}

# ---- Probe → symbol mapping ----
probe_to_symbol_affy <- function(probes) {
  # hgu133plus2.db SYMBOL for GPL570
  map <- AnnotationDbi::select(hgu133plus2.db,
                               keys = probes,
                               columns = c("SYMBOL"),
                               keytype = "PROBEID")
  setDT(map)
  # Take first non-NA symbol per probe
  map <- map[!is.na(SYMBOL)][!duplicated(PROBEID)]
  setNames(map$SYMBOL, map$PROBEID)
}
probe_to_symbol_fdata <- function(fd) {
  sym_cols <- c("Gene Symbol","gene_symbol","Symbol","GeneSymbol",
                "gene_assignment","GENE_SYMBOL","gene_name")
  pick <- intersect(sym_cols, names(fd))[1]
  if (is.na(pick)) return(NULL)
  sym <- as.character(fd[[pick]])
  sym <- sub(" */// *.*$", "", sym)
  sym[sym == "" | sym == "---"] <- NA
  setNames(sym, rownames(fd))
}

# ---- DE wrapper ----
de_one <- function(path, gse_id) {
  es <- tryCatch(parse_local_gse(path),
                 error = function(e) { cat("parse err:",conditionMessage(e),"\n"); NULL })
  if (is.null(es)) return(NULL)
  dz <- get_groups(es, gse_id)
  keep <- !is.na(dz)
  if (sum(keep) < 10 || !all(c("healthy","perio") %in% unique(dz[keep]))) {
    cat("  skip: insufficient groups\n"); return(NULL)
  }
  es <- es[, keep]
  dz <- factor(dz[keep], levels=c("healthy","perio"))

  # Gene symbol mapping
  if (annotation(es) == "GPL570") {
    sym_map <- probe_to_symbol_affy(rownames(es))
  } else {
    sym_map <- probe_to_symbol_fdata(fData(es))
  }
  if (is.null(sym_map) || !length(sym_map)) {
    cat("  no symbol mapping available — skip\n"); return(NULL)
  }

  X <- exprs(es)
  if (max(X, na.rm=TRUE) > 50) {
    X <- log2(X + 1); cat("  log2-transformed\n")
  }
  X[!is.finite(X)] <- NA
  design <- model.matrix(~dz)
  fit <- lmFit(X, design); fit <- eBayes(fit)
  tt  <- topTable(fit, coef="dzperio", number=Inf, sort.by="none")
  tt$probe <- rownames(tt)
  tt$gene  <- sym_map[tt$probe]
  dt <- as.data.table(tt)[!is.na(gene) & gene != ""]
  # Collapse to gene: choose probe with lowest adj.P
  dt <- dt[order(adj.P.Val)][, .SD[1], by=gene]
  dt[, gse := gse_id]
  dt[, n_perio := sum(dz == "perio")]
  dt[, n_healthy := sum(dz == "healthy")]
  dt
}

DATASETS <- list(
  GSE10334  = "data/gwas/geo_bulk/GSE10334/GSE10334_series_matrix.txt.gz",
  GSE16134  = "data/gwas/geo_bulk/GSE16134/GSE16134_series_matrix.txt.gz",
  GSE106090 = "data/gwas/geo_bulk/GSE106090/GSE106090_series_matrix.txt.gz")

all_de <- list()
for (g in names(DATASETS)) {
  cat(sprintf("\n========== %s ==========\n", g))
  res <- tryCatch(de_one(DATASETS[[g]], g),
                  error = function(e){cat("ERR:",conditionMessage(e),"\n"); NULL})
  if (!is.null(res)) all_de[[g]] <- res
}

cat(sprintf("\nSuccessful datasets: %d / %d\n", length(all_de), length(DATASETS)))
if (!length(all_de)) { cat("No DE produced.\n"); quit(save="no") }

# ---- Per-target print ----
cat("\n\n========== Target gene DE per dataset ==========\n")
for (tgt in TARGETS) {
  cat(sprintf("\n--- %s ---\n", tgt))
  for (g in names(all_de)) {
    sub <- all_de[[g]][gene == tgt]
    if (!nrow(sub)) { cat(sprintf("  %-10s NOT in dataset\n", g)); next }
    star <- ifelse(sub$adj.P.Val < 0.05, "***",
            ifelse(sub$P.Value < 0.05, "**",
            ifelse(sub$P.Value < 0.1, "*", "")))
    cat(sprintf("  %-10s n=%d/%d  log2FC=%+.2f  P=%.2e  adj.P=%.2e %s\n",
                g, sub$n_perio, sub$n_healthy, sub$logFC,
                sub$P.Value, sub$adj.P.Val, star))
  }
}

# ---- Save per-dataset ----
for (g in names(all_de)) {
  fwrite(all_de[[g]][gene %in% TARGETS],
         sprintf("results/tables/stageE_bulk_de_%s.tsv", tolower(g)),
         sep="\t")
}

# ---- Meta-analysis (IVW) ----
cat("\n========== Meta-analysis (IVW across datasets) ==========\n")
meta_rows <- list()
for (tgt in TARGETS) {
  rows <- rbindlist(lapply(all_de, function(dt) dt[gene == tgt]), fill=TRUE)
  if (!nrow(rows)) next
  rows[, se_fc := abs(logFC / t)]
  rows <- rows[is.finite(se_fc) & se_fc > 0]
  if (!nrow(rows)) next
  wgts <- 1 / rows$se_fc^2
  b_m  <- sum(rows$logFC * wgts) / sum(wgts)
  se_m <- sqrt(1 / sum(wgts))
  p_m  <- 2 * pnorm(-abs(b_m/se_m))
  Q    <- sum(wgts * (rows$logFC - b_m)^2)
  Q_p  <- if (nrow(rows) > 1) pchisq(Q, nrow(rows)-1, lower.tail=FALSE) else NA_real_
  meta_rows[[tgt]] <- data.table(
    gene = tgt, n_datasets = nrow(rows),
    log2FC_meta = b_m, SE_meta = se_m, P_meta = p_m,
    Q_p = Q_p,
    direction = ifelse(b_m > 0, "UP", "DOWN"),
    sig = ifelse(p_m < 0.05/length(TARGETS), "***Bonferroni",
          ifelse(p_m < 0.01, "**",
          ifelse(p_m < 0.05, "*", ""))))
  cat(sprintf("  %-10s k=%d  log2FC_meta=%+.3f  P=%.2e  Q_p=%s  %s\n",
              tgt, nrow(rows), b_m, p_m,
              if (is.na(Q_p)) "NA" else sprintf("%.3f", Q_p),
              meta_rows[[tgt]]$sig))
}
meta_dt <- rbindlist(meta_rows, fill=TRUE)
fwrite(meta_dt, "results/tables/stageE_bulk_de_meta.tsv", sep="\t")

# ---- Stage K Column: Tier-1/2 direction concordance ----
cat("\n\n========== Stage K Column — Bulk-Tissue Direction vs Stage A ==========\n")
# Stage A signed directions:
#   FGF2  Stage A β>0 (risk, sensitivity OR=1.04) → expect bulk log2FC > 0
#   CXCL8 Stage A β>0 (risk, hard OR=1.40)        → expect bulk log2FC > 0
#   AKT3  Stage A β<0 (protective, par OR=0.66)   → MR says high-AKT3 = risk
#                                                    but MR direction interpreted as
#                                                    "genetic high = risk" → bulk perio
#                                                    should show UP (infiltration)
#                                                    → expect log2FC > 0 for risk-concordant
#   AGER  Stage A β<0 (plasma sRAGE decoy)        → tissue AGER ambiguous; see Byrd scRNA
STAGE_A <- data.table(
  gene = c("FGF2","CXCL8","AKT3","AGER"),
  stageA_beta = c(+0.038, +0.339, -0.420, -0.127),
  stageA_dir  = c(+1, +1, -1, -1),
  expected_bulk_sign = c(+1, +1, +1, "??"))  # AKT3 inferred risk direction; AGER ambiguous
for (i in 1:4) {
  g <- STAGE_A$gene[i]
  row <- meta_dt[gene == g]
  if (!nrow(row)) { cat(sprintf("  %-6s no meta data\n", g)); next }
  sign_bulk <- sign(row$log2FC_meta)
  cat(sprintf("  %-6s  Stage A β=%+.3f  Bulk meta log2FC=%+.3f (P=%.2e, k=%d)  dir=%s\n",
              g, STAGE_A$stageA_beta[i], row$log2FC_meta, row$P_meta,
              row$n_datasets, ifelse(sign_bulk > 0, "UP in perio", "DOWN in perio")))
}

cat("\nDone.\n")
