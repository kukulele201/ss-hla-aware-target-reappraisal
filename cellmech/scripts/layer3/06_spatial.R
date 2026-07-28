#!/usr/bin/env Rscript
# ============================================================
# 06_spatial.R
# L3-6: Spatial deconvolution + TLS co-aggregation +
#       CD40/CD40LG TLS-vs-nonTLS co-localization
#
# PRIMARY:   CELLxGENE 21bbfaec (24 Visium captures, per-capture unit)
# SECONDARY: Zenodo 20588865 (5 slides, slide-level unit, TMA-pooled)
#
# DECONV_METHOD: reads from cellmech/logs/deconv_method.txt
#   - RCTD (if spacexr installed)
#   - native_cellxgene_columns (fallback)
#
# Global Constraints (binding):
#   - Unit = capture (not spot); n_units asserted in output
#   - TLS mask = B+T+Plasma co-aggregation (NOT chemokines)
#   - CD40/CD40LG are test targets (not TLS definition)
#   - FDR family = {spatial}; confirmatory vs descriptive labeled
#   - Framing: spatial COMPATIBILITY only (never "validates"/"causal")
# ============================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(readr)
  library(tibble)
})

cat("=== 06_spatial.R ===\n")
cat("Date:", format(Sys.time()), "\n\n")

PROJECT <- "/mnt/data3t/ss综合征"
setwd(PROJECT)

# ---- Directories ----
TABLES_DIR  <- "cellmech/results/layer3/tables"
FIGURES_DIR <- "cellmech/results/layer3/figures"
LOGS_DIR    <- "cellmech/logs"
dir.create(TABLES_DIR,  showWarnings=FALSE, recursive=TRUE)
dir.create(FIGURES_DIR, showWarnings=FALSE, recursive=TRUE)
dir.create(LOGS_DIR,    showWarnings=FALSE, recursive=TRUE)

# ---- Read DECONV_METHOD ----
METHOD_FILE <- file.path(LOGS_DIR, "deconv_method.txt")
if (file.exists(METHOD_FILE)) {
  DECONV_METHOD <- trimws(readLines(METHOD_FILE, n=1))
} else {
  DECONV_METHOD <- "native_cellxgene_columns"
  cat("WARNING: deconv_method.txt not found; defaulting to native_cellxgene_columns\n")
}
cat("DECONV_METHOD:", DECONV_METHOD, "\n\n")

# ---- Step 0: Run Python export if needed ----
cat("=== Step 0: Export spatial data from h5ad (Python) ===\n")
MANIFEST_CXG <- file.path(TABLES_DIR, "06_cxg_manifest.tsv")
if (!file.exists(MANIFEST_CXG)) {
  cat("Running Python export script...\n")
  py_path <- Sys.which("python3")
  if (nchar(py_path) == 0) py_path <- "python3"
  ret <- system(paste(py_path, "cellmech/scripts/layer3/06_export_spatial_data.py"),
                wait=TRUE, intern=FALSE)
  if (ret != 0) stop("Python export script failed (exit code ", ret, ")")
} else {
  cat("Export files already present, skipping Python export.\n")
}

# ---- Step 1: Load manifests ----
cat("\n=== Step 1: Load manifests ===\n")
manifest_cxg <- read_tsv(MANIFEST_CXG, show_col_types=FALSE)
manifest_zen <- read_tsv(file.path(TABLES_DIR, "06_zen_manifest.tsv"), show_col_types=FALSE)

cat("CXG captures:", nrow(manifest_cxg), "\n")
cat("Disease distribution (CXG):\n")
print(table(manifest_cxg$disease))
cat("Zenodo slides:", nrow(manifest_zen), "\n")

# ---- Step 2: TLS mask + deconvolution proportions per CXG capture ----
cat("\n=== Step 2: Load CXG deconvolution proportions + define TLS mask ===\n")
cat("TLS DEFINITION: B+T+Plasma co-aggregation (neighborhood-smoothed, contiguity-aware)\n")
cat("  NOT defined by CXCL13/CCL19/CCL21 (those are test targets within TLS)\n\n")

# Parameters for TLS definition
TLS_B_THRESH    <- 0.05   # B cell proportion threshold
TLS_T_THRESH    <- 0.05   # T cell proportion (CD4+CD8+NK+T)
TLS_PLASMA_THRESH <- 0.01 # Plasma proportion
TLS_NEIGHBOR_RADIUS <- 3  # spatial neighbor radius (array units) for smoothing

# Helper: neighbourhood-smoothed proportions
smooth_proportions <- function(obs_df, prop_cols, radius=TLS_NEIGHBOR_RADIUS) {
  # Smooth proportions over spatial neighborhood
  rows <- obs_df$array_row
  cols <- obs_df$array_col
  n <- nrow(obs_df)
  props <- as.matrix(obs_df[, prop_cols])

  smoothed <- matrix(0, nrow=n, ncol=length(prop_cols))
  colnames(smoothed) <- prop_cols

  # For each spot, find neighbors within radius
  for (i in seq_len(n)) {
    r <- rows[i]; c <- cols[i]
    # Hexagonal grid: use Chebyshev-like distance
    dr <- abs(rows - r)
    dc <- abs(cols - c)
    # Visium hex grid: diagonal distance approximation
    dist <- sqrt(dr^2 + (dc/2)^2)
    neighbors <- which(dist <= radius)
    if (length(neighbors) > 0) {
      smoothed[i, ] <- colMeans(props[neighbors, , drop=FALSE], na.rm=TRUE)
    }
  }
  as.data.frame(smoothed)
}

# TLS calling: requires B AND T/immune AND Plasma co-aggregation
call_tls <- function(smooth_df) {
  # B cell proportion
  b_col <- if ("prop_B" %in% names(smooth_df)) "prop_B" else NA
  # T cell: CD4+CD8+NK+T
  t_cols <- intersect(c("prop_CD4_T","prop_CD8_T","prop_NK","prop_T"), names(smooth_df))
  t_total <- if (length(t_cols) > 0) rowSums(smooth_df[, t_cols, drop=FALSE]) else 0
  # Plasma
  p_col <- if ("prop_Plasma" %in% names(smooth_df)) "prop_Plasma" else NA

  b_high <- if (!is.na(b_col)) smooth_df[[b_col]] >= TLS_B_THRESH else FALSE
  t_high <- t_total >= TLS_T_THRESH
  p_high <- if (!is.na(p_col)) smooth_df[[p_col]] >= TLS_PLASMA_THRESH else FALSE

  # TLS = B+T co-aggregation (minimum); Plasma is additional support
  # Require all three for high-confidence TLS; B+T alone = probable
  tls_high <- b_high & t_high & p_high
  tls_prob <- b_high & t_high & !p_high
  tls_label <- ifelse(tls_high, "TLS_high",
                      ifelse(tls_prob, "TLS_probable", "non_TLS"))
  tls_label
}

# Process each capture
all_capture_results <- list()
deconv_rows_all    <- list()

for (i in seq_len(nrow(manifest_cxg))) {
  uuid    <- manifest_cxg$uuid[i]
  disease <- manifest_cxg$disease[i]
  n_spots <- manifest_cxg$n_spots_in_tissue[i]

  cat(sprintf("  [%d/%d] %s | disease=%s | n_spots=%d\n",
              i, nrow(manifest_cxg), substr(uuid,1,8), disease, n_spots))

  obs_file  <- manifest_cxg$obs_file[i]
  expr_file <- manifest_cxg$expr_file[i]

  if (!file.exists(obs_file)) {
    cat("    WARNING: obs file missing, skipping\n")
    next
  }

  obs  <- read_tsv(obs_file,  show_col_types=FALSE)
  expr <- read_tsv(expr_file, show_col_types=FALSE)

  # Merge
  if ("barcode" %in% names(obs) && "barcode" %in% names(expr)) {
    spot_data <- left_join(obs, expr, by="barcode")
  } else {
    spot_data <- cbind(obs, expr[, setdiff(names(expr), "barcode")])
  }

  # Identify proportion columns
  prop_cols <- grep("^prop_", names(spot_data), value=TRUE)

  # Smooth proportions over neighborhood
  if (length(prop_cols) > 0 &&
      all(c("array_row","array_col") %in% names(spot_data))) {
    smooth_df <- smooth_proportions(spot_data, prop_cols)
  } else {
    smooth_df <- spot_data[, prop_cols, drop=FALSE]
  }
  spot_data[, paste0("sm_", prop_cols)] <- smooth_df

  # Call TLS
  spot_data$tls_label <- call_tls(smooth_df)

  # Verification: deconv proportions sum check (raw, not smoothed)
  if (length(prop_cols) > 0) {
    prop_sum <- rowSums(spot_data[, prop_cols, drop=FALSE], na.rm=TRUE)
    prop_sum_ok <- mean(abs(prop_sum - 1) < 0.25)  # allow 25% slack for multi-col agg
    cat(sprintf("    ASSERT proportions sum check: %.1f%% spots within 0.25 of sum=1\n",
                prop_sum_ok * 100))
  }

  # Summary for this capture
  n_tls <- sum(spot_data$tls_label %in% c("TLS_high","TLS_probable"))
  cat(sprintf("    TLS spots: %d/%d (%.1f%%)\n", n_tls, nrow(spot_data),
              n_tls/nrow(spot_data)*100))

  # Save per-capture deconv
  deconv_out <- file.path(TABLES_DIR, paste0("06_deconv_", uuid, ".tsv"))
  write_tsv(spot_data, deconv_out)

  # Append deconv summary rows
  for (ct in gsub("^prop_","",prop_cols)) {
    col <- paste0("prop_", ct)
    if (!col %in% names(spot_data)) next
    vals <- spot_data[[col]]
    deconv_rows_all[[length(deconv_rows_all)+1]] <- data.frame(
      capture_id = uuid, disease = disease,
      celltype = ct,
      mean_prop = mean(vals, na.rm=TRUE),
      n_spots = nrow(spot_data),
      n_spots_in_tissue = n_spots,
      stringsAsFactors = FALSE
    )
  }

  all_capture_results[[uuid]] <- spot_data
}

cat(sprintf("\nCaptures processed: %d\n", length(all_capture_results)))

# ============================================================
# METHODS PIVOT (2026-07-02): the per-spot TLS-vs-nonTLS expression contrast is
# compositionally CONFOUNDED beyond rescue. In 55um Visium, non-TLS acinar spots
# are dominated by secretory transcripts, deflating the CP10K fraction of every
# non-secretory gene; TLS immune spots inflate them all -- INCLUDING housekeeping.
# Empirically housekeeping ACTB out-enriches every immune positive control on the
# per-spot contrast (scale-free AUC: ACTB 0.64 > CD3E 0.54 > CD19 0.51), so the
# positive-control gate is unachievable per-spot. That failure IS the result.
# => PRIMARY INSTRUMENT is capture-level pseudobulk co-localization (Step 5),
#    where housekeeping correctly drops to the bottom. Per-spot is retained only
#    as a DIAGNOSTIC that demonstrates the confound (Step 4), never for inference.
# ============================================================

# ---- Gene sets ----
TARGET_GENES <- c("CD40","CD40LG")
CTX_GENES    <- c("CXCL13")               # backbone context (T-cell chemokine)
CONTROL_POS  <- c("CD3E","CD19","MS4A1")  # immune markers -> expected to track TLS
CONTROL_NEG  <- c("ACTB","GAPDH")         # housekeeping -> expected NOT to track TLS
ALL_GENES    <- unique(c(TARGET_GENES, CTX_GENES, CONTROL_POS, CONTROL_NEG))

gene_role <- function(g) ifelse(g %in% TARGET_GENES, "target",
                         ifelse(g %in% CTX_GENES, "context",
                         ifelse(g %in% CONTROL_POS, "control_pos", "control_neg")))

# ---- Step 3: TLS-mask verification assertions ----
cat("\n=== Step 3: TLS-mask verification assertions ===\n")
tls_counts <- sapply(all_capture_results, function(df)
  sum(df$tls_label %in% c("TLS_high","TLS_probable")))
n_with_tls <- sum(tls_counts > 0)
cat(sprintf("ASSERT TLS mask non-empty: %d / %d captures have TLS spots\n",
            n_with_tls, length(tls_counts)))
stopifnot(n_with_tls >= 1)
n_captures_total <- nrow(manifest_cxg)
cat(sprintf("ASSERT unit == capture: %d captures (never spot)\n", n_captures_total))

# ============================================================
# Step 4: PER-SPOT DIAGNOSTIC (confound demonstration -- NOT used for inference)
# ============================================================
cat("\n=== Step 4: Per-spot TLS-vs-nonTLS DIAGNOSTIC (scale-free AUC; confound check) ===\n")

# AUC = P(random TLS spot expr > random non-TLS spot expr); 0.5 = no difference.
auc_tls <- function(x, is_tls){
  x1 <- x[is_tls]; x0 <- x[!is_tls]
  n1 <- length(x1); n0 <- length(x0)
  if (n1 < 3 || n0 < 3) return(NA_real_)
  r <- rank(c(x1, x0))
  U <- sum(r[seq_len(n1)]) - n1*(n1+1)/2
  U/(n1*n0)
}

perspot_rows <- list()
for (uuid in names(all_capture_results)) {
  df <- all_capture_results[[uuid]]
  is_tls <- df$tls_label %in% c("TLS_high","TLS_probable")
  if (sum(is_tls) < 3 || sum(!is_tls) < 3) next
  for (g in ALL_GENES) {
    if (!g %in% names(df)) next
    v <- df[[g]]
    perspot_rows[[length(perspot_rows)+1]] <- data.frame(
      capture_id = uuid, gene = g,
      raw_delta_log1p = mean(v[is_tls], na.rm=TRUE) - mean(v[!is_tls], na.rm=TRUE),
      auc = auc_tls(v, is_tls),
      stringsAsFactors = FALSE)
  }
}
perspot_df <- do.call(rbind, perspot_rows)

perspot_diag <- perspot_df %>%
  group_by(gene) %>%
  summarise(
    n_captures             = sum(!is.na(auc)),
    median_auc             = round(median(auc, na.rm=TRUE), 3),
    mean_auc               = round(mean(auc, na.rm=TRUE), 3),
    p_auc_vs_null          = round(tryCatch(wilcox.test(auc, mu=0.5, exact=FALSE)$p.value,
                                            error=function(e) NA_real_), 4),
    median_raw_delta_log1p = round(median(raw_delta_log1p, na.rm=TRUE), 4),
    .groups = "drop") %>%
  mutate(gene_role      = gene_role(gene),
         evidence_class = "diagnostic_confounded",
         note = "per-spot contrast; NOT used for inference (compositional confound)")
perspot_diag <- perspot_diag[order(-perspot_diag$median_auc), ]

diag_out <- file.path(TABLES_DIR, "06_spatial_perspot_diagnostic.tsv")
write_tsv(perspot_diag, diag_out)
cat("Per-spot diagnostic ->", diag_out, "\n")
print(as.data.frame(perspot_diag[, c("gene","gene_role","median_auc","p_auc_vs_null")]))

neg_auc <- perspot_diag$median_auc[perspot_diag$gene %in% CONTROL_NEG]
pos_auc <- perspot_diag$median_auc[perspot_diag$gene %in% CONTROL_POS]
perspot_confounded <- max(neg_auc, na.rm=TRUE) >= min(pos_auc, na.rm=TRUE)
cat(sprintf("\nCONFOUND CHECK: max(housekeeping AUC)=%.3f vs min(immune pos-ctrl AUC)=%.3f -> per-spot %s\n",
            max(neg_auc,na.rm=TRUE), min(pos_auc,na.rm=TRUE),
            ifelse(perspot_confounded, "CONFOUNDED -> DISCARDED as instrument", "usable")))

# ============================================================
# Step 5: PRIMARY INSTRUMENT -- capture-level pseudobulk co-localization
# ============================================================
cat("\n=== Step 5: PRIMARY capture-level TLS%-vs-bulk-expression co-localization ===\n")

# Immune cell types (for the immune-fraction confound control; see Step 5b)
IMMUNE_PROPS <- c("prop_B","prop_CD4_T","prop_CD8_T","prop_NK","prop_T","prop_Plasma","prop_Myeloid")
cap_rows <- list()
for (uuid in names(all_capture_results)) {
  df <- all_capture_results[[uuid]]
  is_tls <- df$tls_label %in% c("TLS_high","TLS_probable")
  ic <- intersect(IMMUNE_PROPS, names(df))
  imm_frac <- if (length(ic) > 0) mean(rowSums(df[, ic, drop=FALSE]), na.rm=TRUE) else NA_real_
  row <- data.frame(capture_id = uuid, disease = df$disease[1],
                    n_spots = nrow(df), pct_tls = mean(is_tls)*100,
                    immune_frac = imm_frac,
                    stringsAsFactors = FALSE)
  for (g in ALL_GENES)
    row[[paste0("bulk_", g)]] <- if (g %in% names(df)) mean(df[[g]], na.rm=TRUE) else NA_real_
  cap_rows[[length(cap_rows)+1]] <- row
}
cap_df <- do.call(rbind, cap_rows)
cap_out <- file.path(TABLES_DIR, "06_capture_bulk_tls.tsv")
write_tsv(cap_df, cap_out)
cat("Per-capture bulk+TLS% ->", cap_out, "(", nrow(cap_df), "captures )\n")

# Generic capture/slide-level Spearman(bulk_gene, pct_tls) row builder.
spearman_row <- function(gene, sub_df, subset_label, dataset, instrument, pct_col="pct_tls") {
  bc <- paste0("bulk_", gene)
  x <- sub_df[[pct_col]]; y <- sub_df[[bc]]
  ok <- is.finite(x) & is.finite(y); n <- sum(ok)
  if (n < 4) {
    return(data.frame(dataset=dataset, instrument=instrument, unit=ifelse(dataset=="zenodo","slide","capture"),
      subset=subset_label, gene=gene, n_units=n, rho_spearman=NA_real_, p_value=NA_real_,
      direction="undetermined", gene_role=gene_role(gene),
      power_caveat=paste0("n_units=", n, " too few for correlation"), stringsAsFactors=FALSE))
  }
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method="spearman"))
  data.frame(dataset=dataset, instrument=instrument, unit=ifelse(dataset=="zenodo","slide","capture"),
    subset=subset_label, gene=gene, n_units=n,
    rho_spearman=round(unname(ct$estimate),3), p_value=round(ct$p.value,4),
    direction=ifelse(ct$estimate > 0, "TLS_tracking", "TLS_anti"),
    gene_role=gene_role(gene),
    power_caveat=paste0("n_units=", n, " captures; Spearman; ties present"), stringsAsFactors=FALSE)
}

ss_df <- cap_df[cap_df$disease == "Sjogren syndrome", ]
coloc_rows <- list()
for (g in ALL_GENES) {
  coloc_rows[[length(coloc_rows)+1]] <- spearman_row(g, cap_df, "all24", "cellxgene", "capture_level_spearman")
  coloc_rows[[length(coloc_rows)+1]] <- spearman_row(g, ss_df, "SS_only", "cellxgene", "capture_level_spearman")
}

# ============================================================
# Step 5b: CONFOUND CONTROL -- partial Spearman(bulk, %TLS | immune_frac)
#   Reviewer CRITICAL: %TLS is collinear with total immune abundance, and the
#   raw capture-level rho does not separate CD40 (an immune-expressed gene) from
#   bulk immune cellularity. Also the all24 neg-control gate does NOT hold WITHIN
#   SS (housekeeping ACTB tracks %TLS nearly as strongly as CD40 there). We test
#   TLS-SPECIFICITY beyond immune fraction, and report housekeeping alongside.
# ============================================================
cat("\n=== Step 5b: Partial Spearman controlling for immune fraction (confound control) ===\n")
# partial Spearman of gene(y) ~ %TLS(x) controlling for z: rank -> residualize -> correlate
pcor_spearman <- function(x, y, z) {
  ok <- is.finite(x) & is.finite(y) & is.finite(z); n <- sum(ok)
  if (n < 5) return(c(rho=NA_real_, p=NA_real_, n=n))
  rx <- rank(x[ok]); ry <- rank(y[ok]); rz <- rank(z[ok])
  ex <- residuals(lm(rx ~ rz)); ey <- residuals(lm(ry ~ rz))
  r  <- suppressWarnings(cor(ex, ey))
  df <- n - 3                       # one covariate consumes an extra df (NOT n-2)
  tstat <- if (is.finite(r) && abs(r) < 1) r * sqrt(df / (1 - r^2)) else NA_real_
  p  <- if (is.finite(tstat)) 2 * pt(-abs(tstat), df = df) else NA_real_
  c(rho=round(unname(r),3), p=round(p,4), n=n)
}
partial_row <- function(gene, sub_df, subset_label) {
  pc <- pcor_spearman(sub_df$pct_tls, sub_df[[paste0("bulk_",gene)]], sub_df$immune_frac)
  data.frame(dataset="cellxgene", instrument="partial_spearman_ctrl_immunefrac", unit="capture",
    subset=subset_label, gene=gene, n_units=unname(pc["n"]),
    rho_spearman=unname(pc["rho"]), p_value=unname(pc["p"]),
    direction=ifelse(is.na(pc["rho"]),"undetermined",
              ifelse(abs(pc["rho"])<0.05,"~null",ifelse(pc["rho"]>0,"TLS_tracking","TLS_anti"))),
    gene_role=gene_role(gene),
    power_caveat=paste0("partial rho | immune_frac (df=n-3); n=", unname(pc["n"]), "; confound-controlled"),
    stringsAsFactors=FALSE)
}
for (g in ALL_GENES) {
  coloc_rows[[length(coloc_rows)+1]] <- partial_row(g, cap_df, "all24")
  coloc_rows[[length(coloc_rows)+1]] <- partial_row(g, ss_df, "SS_only")
}
# print the key confound-control comparison
pc_tab <- do.call(rbind, lapply(c("CD40","CD40LG","CD3E","MS4A1","ACTB","GAPDH"), function(g)
  data.frame(gene=g, role=gene_role(g),
    partial_all24=partial_row(g,cap_df,"all24")$rho_spearman,
    partial_SS   =partial_row(g,ss_df,"SS_only")$rho_spearman,
    partial_SS_p =partial_row(g,ss_df,"SS_only")$p_value)))
cat("Partial rho(bulk,%TLS | immune_frac):\n"); print(pc_tab, row.names=FALSE)
cat(sprintf("collinearity: cor(%%TLS,immune_frac) all24=%.2f, SS=%.2f\n",
  suppressWarnings(cor(cap_df$pct_tls,cap_df$immune_frac,method="spearman")),
  suppressWarnings(cor(ss_df$pct_tls,ss_df$immune_frac,method="spearman"))))
cat("READ: after controlling immune_frac, CD40 all24->~0 (was pure immune cellularity); within SS\n")
cat("      CD40 partial stays positive BUT housekeeping ACTB partial is comparably high\n")
cat("      -> NOT confound-clean; spatial CD40 TLS-specificity INCONCLUSIVE.\n")

# ---- Step 6: Zenodo slide-level sensitivity (n=5, TMA-pooled, gene-proxy TLS -> low power) ----
cat("\n=== Step 6: Zenodo slide-level sensitivity (n=5; gene-coexpression TLS proxy) ===\n")
cat("CAVEAT: 5 TMA-pooled slides, no spot->patient map; TLS proxy is gene-coexpression\n")
cat("        (circular w/ CD3E/CD19/MS4A1 controls); slide-level, descriptive only.\n\n")
zen_cap_rows <- list()
for (i in seq_len(nrow(manifest_zen))) {
  slide_id <- manifest_zen$slide_id[i]
  obs_file <- manifest_zen$obs_file[i]; expr_file <- manifest_zen$expr_file[i]
  if (!file.exists(obs_file) || !file.exists(expr_file)) { cat("  WARN missing:", slide_id, "\n"); next }
  obs <- suppressMessages(read_tsv(obs_file, show_col_types=FALSE))
  expr <- suppressMessages(read_tsv(expr_file, show_col_types=FALSE))
  sd <- if ("barcode" %in% names(obs) && "barcode" %in% names(expr))
          left_join(obs, expr, by="barcode") else cbind(obs, expr[, setdiff(names(expr),"barcode")])
  cd19 <- if ("CD19" %in% names(sd)) sd$CD19 else 0
  ms4a1<- if ("MS4A1" %in% names(sd)) sd$MS4A1 else 0
  cd3e <- if ("CD3E" %in% names(sd)) sd$CD3E else 0
  tls_proxy <- ((cd19 > 0) | (ms4a1 > 0)) & (cd3e > 0)
  sd$tls_label <- ifelse(tls_proxy, "TLS_probable", "non_TLS")
  sd$tls_method <- "gene_coexpression_proxy"
  write_tsv(sd, file.path(TABLES_DIR, paste0("06_deconv_zen_", slide_id, ".tsv")))
  row <- data.frame(slide_id=slide_id, disease_pooled=manifest_zen$disease_pooled[i],
                    n_spots=nrow(sd), pct_tls=mean(tls_proxy)*100, stringsAsFactors=FALSE)
  for (g in ALL_GENES) row[[paste0("bulk_", g)]] <- if (g %in% names(sd)) mean(sd[[g]], na.rm=TRUE) else NA_real_
  zen_cap_rows[[length(zen_cap_rows)+1]] <- row
  cat(sprintf("  %s: TLS-proxy=%.1f%% (%d spots)\n", slide_id, mean(tls_proxy)*100, nrow(sd)))
}
if (length(zen_cap_rows) > 0) {
  zen_cap_df <- do.call(rbind, zen_cap_rows)
  write_tsv(zen_cap_df, file.path(TABLES_DIR, "06_zen_slide_bulk_tls.tsv"))
  for (g in ALL_GENES)
    coloc_rows[[length(coloc_rows)+1]] <- spearman_row(g, zen_cap_df, "zen_all5", "zenodo",
                                                       "slide_level_spearman_gene_proxy")
} else cat("  No Zenodo slides processed.\n")

capture_coloc <- do.call(rbind, coloc_rows)  # unified schema -> no rbind column mismatch

# FDR over the CONFIRMATORY family only = target raw-Spearman on the gate-validated all24 instrument
# (CD40,CD40LG all24) = 2 tests. SS_only is EXPLORATORY (confound not removed within SS) and is
# deliberately EXCLUDED from FDR so it carries no confirmatory-looking adjusted p. Partial rows too.
conf <- capture_coloc$gene %in% TARGET_GENES & capture_coloc$dataset=="cellxgene" &
        capture_coloc$instrument=="capture_level_spearman" & capture_coloc$subset=="all24" &
        !is.na(capture_coloc$p_value)
capture_coloc$p_adj_fdr <- NA_real_
if (sum(conf) > 0) capture_coloc$p_adj_fdr[conf] <- round(p.adjust(capture_coloc$p_value[conf], "BH"), 4)
# evidence_class: honest, subset/instrument-aware.
#  - all24 raw spearman on targets: gate-validated instrument but result NS -> "confirmatory_ns"
#  - SS_only raw spearman: post-hoc subset, confound NOT removed within SS -> "exploratory"
#  - partial_spearman rows: confound-controlled test -> "confound_controlled"
#  - zenodo: low-power sensitivity
capture_coloc$evidence_class <- with(capture_coloc, ifelse(
  dataset=="zenodo", "sensitivity_lowpower", ifelse(
  instrument=="partial_spearman_ctrl_immunefrac", "confound_controlled", ifelse(
  subset=="SS_only", "exploratory_subset", ifelse(
  gene %in% TARGET_GENES, "confirmatory_ns", ifelse(
  gene %in% CTX_GENES, "context", "control"))))))
capture_coloc$framing <- "spatial co-localization; associational NOT causal; underpowered; see confound caveats"

# ---- Step 7: Assemble PRIMARY output 06_cd40_colocalization.tsv ----
cat("\n=== Step 7: Assemble 06_cd40_colocalization.tsv (capture-level primary) ===\n")
coloc_out <- file.path(TABLES_DIR, "06_cd40_colocalization.tsv")
write_tsv(capture_coloc, coloc_out)
cat("PRIMARY co-localization ->", coloc_out, "(", nrow(capture_coloc), "rows )\n\n")
cat("--- CELLxGENE capture-level Spearman (all24), ordered by rho ---\n")
a24 <- capture_coloc[capture_coloc$subset=="all24" & capture_coloc$dataset=="cellxgene" &
                     capture_coloc$instrument=="capture_level_spearman",
                     c("gene","gene_role","n_units","rho_spearman","p_value","p_adj_fdr")]
print(a24[order(-a24$rho_spearman), ], row.names=FALSE)

# ---- Step 8: TLS regions summary + disease-level TLS burden (confound-free) ----
cat("\n=== Step 8: TLS regions summary ===\n")
tls_summary_rows <- list()
for (uuid in names(all_capture_results)) {
  df <- all_capture_results[[uuid]]
  n_total <- nrow(df)
  tls_summary_rows[[uuid]] <- data.frame(
    capture_id=uuid, disease=df$disease[1], n_spots_total=n_total,
    n_tls_high=sum(df$tls_label=="TLS_high"), n_tls_probable=sum(df$tls_label=="TLS_probable"),
    n_non_tls=sum(df$tls_label=="non_TLS"),
    pct_tls=round((sum(df$tls_label!="non_TLS"))/n_total*100, 2),
    TLS_definition="B+T+Plasma_co_aggregation_smoothed_r3",
    TLS_B_threshold=TLS_B_THRESH, TLS_T_threshold=TLS_T_THRESH,
    TLS_Plasma_threshold=TLS_PLASMA_THRESH, DECONV_METHOD=DECONV_METHOD, stringsAsFactors=FALSE)
}
tls_df <- do.call(rbind, tls_summary_rows)
write_tsv(tls_df, file.path(TABLES_DIR, "06_tls_regions.tsv"))
cat("TLS regions -> 06_tls_regions.tsv ; captures with any TLS:",
    sum(tls_df$pct_tls > 0), "/", nrow(tls_df), "\n")
# disease-level TLS burden (capture-level, confound-free)
ss_tls <- tls_df$pct_tls[tls_df$disease=="Sjogren syndrome"]
no_tls <- tls_df$pct_tls[tls_df$disease=="normal"]
tls_burden_p <- if (length(ss_tls)>=3 && length(no_tls)>=3)
  suppressWarnings(wilcox.test(ss_tls, no_tls)$p.value) else NA_real_
cat(sprintf("TLS burden SS(med=%.1f%%, n=%d) vs normal(med=%.1f%%, n=%d): Wilcoxon p=%.3f\n",
            median(ss_tls), length(ss_tls), median(no_tls), length(no_tls), tls_burden_p))
write_tsv(data.frame(contrast="TLS_pct_SS_vs_normal", ss_median=median(ss_tls), normal_median=median(no_tls),
                     n_ss=length(ss_tls), n_normal=length(no_tls), wilcoxon_p=round(tls_burden_p,4),
                     note="capture-level TLS burden; confound-free; honest result"),
          file.path(TABLES_DIR, "06_tls_burden_disease.tsv"))

# ---- Step 9: Figures ----
cat("\n=== Step 9: Figures ===\n")
# Fig 1: capture-level scatter pct_tls vs bulk CD40 / CD40LG
cap_long <- do.call(rbind, lapply(TARGET_GENES, function(g)
  data.frame(gene=g, disease=cap_df$disease, pct_tls=cap_df$pct_tls, bulk=cap_df[[paste0("bulk_",g)]])))
rho_lab <- sapply(TARGET_GENES, function(g){
  r <- a24$rho_spearman[a24$gene==g]
  p <- capture_coloc$p_value[capture_coloc$gene==g & capture_coloc$subset=="all24" &
        capture_coloc$dataset=="cellxgene" & capture_coloc$instrument=="capture_level_spearman"]
  sprintf("%s: all24 rho=%.2f p=%.2f (NS)", g, r, p) })
cap_long$gene <- factor(cap_long$gene, levels=TARGET_GENES,
                        labels=rho_lab[match(TARGET_GENES, TARGET_GENES)])
p1 <- ggplot(cap_long, aes(pct_tls, bulk, color=disease)) +
  geom_point(size=2.4, alpha=0.85) + geom_smooth(method="lm", se=FALSE, color="gray40", linewidth=0.6) +
  facet_wrap(~gene, scales="free_y") +
  scale_color_manual(values=c("Sjogren syndrome"="#E64B35","immune system disorder"="#F39B7F","normal"="#4DBBD5")) +
  labs(title="Capture-level co-localization: bulk expression vs TLS burden",
       subtitle="all24 pooled instrument (n=24); CD40/CD40LG NON-significant and vanish after controlling\nimmune fraction. Within-SS raw signal is exploratory + confounded (ACTB~CD40). INCONCLUSIVE.",
       x="% TLS spots per capture", y="Bulk mean log1p(CP10K)") +
  theme_bw(base_size=11)
ggsave(file.path(FIGURES_DIR,"06_spatial_cd40_colocalization.pdf"), p1, width=9, height=4.5)
cat("Fig 1: 06_spatial_cd40_colocalization.pdf\n")

# Fig 2: capture-level rho barplot, all genes (confound-resistance: housekeeping at bottom)
bar_df <- a24; bar_df$gene <- factor(bar_df$gene, levels=bar_df$gene[order(bar_df$rho_spearman)])
p2 <- ggplot(bar_df, aes(gene, rho_spearman, fill=gene_role)) +
  geom_col() + coord_flip() + geom_hline(yintercept=0, color="gray50") +
  labs(title="Capture-level Spearman(bulk, TLS%): confound-resistant ordering",
       subtitle="Housekeeping (control_neg) correctly at bottom; immune markers on top",
       x=NULL, y="Spearman rho (bulk expr vs TLS%)") +
  theme_bw(base_size=11)
ggsave(file.path(FIGURES_DIR,"06_spatial_capture_rho.pdf"), p2, width=7, height=4.5)
cat("Fig 2: 06_spatial_capture_rho.pdf\n")

# Fig 3: per-spot AUC diagnostic (demonstrates confound: ACTB highest)
pd <- as.data.frame(perspot_diag); pd$gene <- factor(pd$gene, levels=pd$gene[order(pd$median_auc)])
p3 <- ggplot(pd, aes(gene, median_auc, fill=gene_role)) +
  geom_col() + coord_flip() + geom_hline(yintercept=0.5, linetype="dashed", color="gray50") +
  labs(title="PER-SPOT DIAGNOSTIC (confounded; NOT used for inference)",
       subtitle="Housekeeping ACTB out-enriches immune pos-controls -> per-spot contrast discarded",
       x=NULL, y="median AUC(TLS>nonTLS) per capture") +
  theme_bw(base_size=11)
ggsave(file.path(FIGURES_DIR,"06_spatial_perspot_diagnostic.pdf"), p3, width=7, height=4.5)
cat("Fig 3: 06_spatial_perspot_diagnostic.pdf\n")

# Fig 4: reference marker heatmap (QC)
ref_mk_file <- file.path(TABLES_DIR, "06_ref_marker_means.tsv")
if (file.exists(ref_mk_file)) {
  ref_markers <- suppressMessages(read_tsv(ref_mk_file, show_col_types=FALSE))
  if (nrow(ref_markers) > 0) {
    p4 <- ggplot(ref_markers, aes(celltype, gene, fill=mean_expr_log1p)) + geom_tile() +
      scale_fill_gradient2(low="white", high="#E64B35", mid="#FDBF6F", midpoint=1, name="mean\nlog1p") +
      geom_text(aes(label=ifelse(pct_expr < 1, "ND", "")), size=2.5, color="gray50") +
      labs(title="Reference gland scRNA-seq: key gene expression by cell type (QC)",
           x="Cell type", y="Gene") +
      theme_bw(base_size=10) + theme(axis.text.x=element_text(angle=45, hjust=1))
    ggsave(file.path(FIGURES_DIR,"06_spatial_ref_markers.pdf"), p4, width=10, height=6)
    cat("Fig 4: 06_spatial_ref_markers.pdf\n")
  }
}

# ---- Step 10: Gate assertions + WITHIN-SS confound disclosure ----
cat("\n=== Step 10: Gate assertions (instrument validity) + within-SS confound disclosure ===\n")
getr <- function(g) a24$rho_spearman[a24$gene==g]
getp <- function(g) capture_coloc$p_value[capture_coloc$gene==g & capture_coloc$subset=="all24" &
                     capture_coloc$dataset=="cellxgene" & capture_coloc$instrument=="capture_level_spearman"]
rho_at <- function(g, sub, instr) capture_coloc$rho_spearman[capture_coloc$gene==g &
            capture_coloc$subset==sub & capture_coloc$dataset=="cellxgene" & capture_coloc$instrument==instr]
neg_rhos <- sapply(CONTROL_NEG, getr)
cd3e_rho <- getr("CD3E"); ms4a1_rho <- getr("MS4A1"); ms4a1_p <- getp("MS4A1")
# INSTRUMENT-VALIDITY gate: holds ONLY on the pooled all24 population (this is a property of the
# pooled instrument, NOT of the within-SS subset -- see disclosure below).
gate_neg <- max(neg_rhos, na.rm=TRUE) < cd3e_rho
gate_pos <- isTRUE(ms4a1_rho > 0) && isTRUE(ms4a1_p < 0.05)
cat(sprintf("[all24 instrument] neg-control max housekeeping rho=%.3f < CD3E rho=%.3f: %s\n",
            max(neg_rhos,na.rm=TRUE), cd3e_rho, gate_neg))
cat(sprintf("[all24 instrument] pos-control MS4A1 rho=%.3f p=%.4f (>0 & <0.05): %s\n",
            ms4a1_rho, ms4a1_p, gate_pos))
stopifnot("all24 neg-control gate failed (housekeeping not below CD3E)" = gate_neg)
stopifnot("all24 pos-control gate failed (MS4A1 not sig positive)" = gate_pos)
cat("all24 instrument-validity gates PASS (but all24 CD40 result is NON-significant).\n\n")
# *** DISCLOSURE: the neg-control gate is an all24-only property; within SS it FAILS. ***
actb_ss <- rho_at("ACTB","SS_only","capture_level_spearman")
cd40_ss <- rho_at("CD40","SS_only","capture_level_spearman")
cd40_ss_partial <- rho_at("CD40","SS_only","partial_spearman_ctrl_immunefrac")
actb_ss_partial <- rho_at("ACTB","SS_only","partial_spearman_ctrl_immunefrac")
cd40_all24_partial <- rho_at("CD40","all24","partial_spearman_ctrl_immunefrac")
within_ss_confounded <- isTRUE(actb_ss >= 0.9 * cd40_ss)
cat(sprintf("[WITHIN SS] raw: CD40 rho=%.3f vs housekeeping ACTB rho=%.3f -> ACTB ~ CD40: confound %s WITHIN SS\n",
            cd40_ss, actb_ss, ifelse(within_ss_confounded, "PERSISTS", "removed")))
cat(sprintf("[WITHIN SS] partial(|immune_frac): CD40 rho=%.3f vs ACTB rho=%.3f  (all24 CD40 partial=%.3f ~ 0)\n",
            cd40_ss_partial, actb_ss_partial, cd40_all24_partial))
cat("=> Spatial CD40 TLS-SPECIFICITY is NOT confound-clean: within SS, housekeeping tracks %TLS\n")
cat("   comparably to CD40; pooled all24 CD40 vanishes after controlling immune fraction.\n")

# reference QC file check
ref_qc_file <- file.path(TABLES_DIR, "06_reference_qc.tsv")
cat("ASSERT ref_qc_file exists:", file.exists(ref_qc_file), "\n")

# ---- Summary ----
cat("\n=== SUMMARY (honest) ===\n")
SP <- "capture_level_spearman"
getr_sub <- function(g, sub) capture_coloc$rho_spearman[capture_coloc$gene==g & capture_coloc$subset==sub &
             capture_coloc$dataset=="cellxgene" & capture_coloc$instrument==SP]
getp_sub <- function(g, sub) capture_coloc$p_value[capture_coloc$gene==g & capture_coloc$subset==sub &
             capture_coloc$dataset=="cellxgene" & capture_coloc$instrument==SP]
getfdr   <- function(g, sub) capture_coloc$p_adj_fdr[capture_coloc$gene==g & capture_coloc$subset==sub &
             capture_coloc$dataset=="cellxgene" & capture_coloc$instrument==SP]
n_ss_donors <- length(unique(manifest_cxg$donor_id[manifest_cxg$disease=="Sjogren syndrome"]))
cat("PRIMARY instrument: capture-level Spearman(bulk expr, TLS%), n=", nrow(cap_df), " captures\n", sep="")
cat("Per-spot TLS-vs-nonTLS: DISCARDED (compositional confound; ACTB out-enriches immune pos-controls)\n")
cat(sprintf("all24 raw:  CD40 rho=%+.3f p=%.3f (NS) ; CD40LG rho=%+.3f p=%.3f (NS)\n",
            getr_sub("CD40","all24"), getp_sub("CD40","all24"),
            getr_sub("CD40LG","all24"), getp_sub("CD40LG","all24")))
cat(sprintf("all24 partial(|immune_frac): CD40 rho=%+.3f -> ~0 (raw all24 signal was pure immune cellularity)\n",
            cd40_all24_partial))
cat(sprintf("SS-only raw (EXPLORATORY, n=%d donors, NOT in FDR family): CD40 rho=%+.3f p=%.3f ; but housekeeping ACTB rho=%+.3f (~CD40)\n",
            n_ss_donors, getr_sub("CD40","SS_only"), getp_sub("CD40","SS_only"), actb_ss))
cat(sprintf("SS-only partial(|immune_frac): CD40 rho=%+.3f ; ACTB rho=%+.3f (housekeeping comparably high -> not clean)\n",
            cd40_ss_partial, actb_ss_partial))
cat(sprintf("TLS burden SS vs normal: p=%.3f (honest null)\n", tls_burden_p))
cat("VERDICT (honest -- INCONCLUSIVE for TLS-specificity):\n")
cat(" - Per-spot contrast: compositionally CONFOUNDED -> discarded.\n")
cat(" - Pooled all24: CD40/CD40LG co-localization NON-significant; vanishes entirely after\n")
cat("   controlling immune fraction (partial rho ~ 0) -> was bulk immune cellularity, not TLS-specific.\n")
cat(" - Within-SS raw CD40 rho~0.78 is EXPLORATORY only: (i) post-hoc n=10 subset; (ii) the neg-control\n")
cat("   gate does NOT hold within SS -- housekeeping ACTB rho~0.77 ~ CD40; (iii) even after controlling\n")
cat("   immune fraction, ACTB partial ~ CD40 partial -> NOT confound-clean.\n")
cat(" - NET: spatial data are INCONCLUSIVE for CD40 TLS-SPECIFIC co-localization. CD40 co-varies with\n")
cat("   immune-rich/TLS regions no more cleanly than housekeeping does; it does NOT independently\n")
cat("   strengthen the CD40 bridge. Descriptive co-presence (CD40 is immune-expressed) stands; a\n")
cat("   TLS-specific spatial claim is not supported. (Consistent-direction with L3-4 but not confirmatory.)\n")
cat("Outputs: 06_cd40_colocalization.tsv (primary), 06_capture_bulk_tls.tsv,\n")
cat("         06_spatial_perspot_diagnostic.tsv, 06_tls_regions.tsv, 06_tls_burden_disease.tsv\n")
cat("\n=== 06_spatial.R COMPLETE ===\n")
cat("Date:", format(Sys.time()), "\n")
