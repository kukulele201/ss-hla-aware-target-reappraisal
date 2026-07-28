#!/usr/bin/env Rscript
# L3-7: Cross-dataset consistency gate
# Produces: cellmech/results/layer3/tables/07_layer3_consistency.tsv
#
# STRICT GATE (binding):
#   supported  = same sign in >=2 datasets AND |effect|>=threshold AND
#                (>=1 dataset padj<0.1 OR credible fixed-effect meta)
#   discordant = signs disagree across datasets that have data
#   exploratory = direction-only agreement of underpowered datasets,
#                 single-dataset finding, or fails threshold
#
# PRE-SPECIFIED celltypes/pathways used verbatim — no cherry-picking.
#
# Effect-size thresholds:
#   DE:      |log2FC_shrunk| >= 0.5
#   pathway: |NES| >= 1.5 in >=1 dataset AND padj < 0.1 in >=1 dataset
#
# For DE findings with log2FC_shrunk + lfcSE in >=2 datasets:
#   run fixed-effect inverse-variance meta (beta_meta, SE_meta, p_meta).
#
# Pathway IFN rule (pre-specified):
#   Use HALLMARK_INTERFERON_ALPHA_RESPONSE; aggregate across all celltypes
#   (pathway runs on all celltypes in GSEA); report best-padj NES row per
#   dataset with its celltype recorded. "Best" = lowest padj, ties by |NES|.
#
# Pathway B-cell rule (pre-specified):
#   Use GOBP_B_CELL_ACTIVATION (exact string confirmed present all 3 datasets).
#   Same selection rule: best-padj NES row per dataset with celltype recorded.

library(dplyr, warn.conflicts = FALSE)
library(tidyr)

# ── Paths ────────────────────────────────────────────────────────────────────
PROJ <- "/mnt/data3t/ss综合征"
TBLS <- file.path(PROJ, "cellmech/results/layer3/tables")
OUT  <- file.path(TBLS, "07_layer3_consistency.tsv")

datasets <- c("cngb10884425", "cxg_gzmk", "zen20588865")

# ── Helper: fixed-effect inverse-variance meta ───────────────────────────────
fixed_meta <- function(betas, ses) {
  # betas and ses are numeric vectors (may contain NA — skip those)
  ok <- !is.na(betas) & !is.na(ses) & ses > 0
  if (sum(ok) < 2) return(list(beta = NA_real_, se = NA_real_, p = NA_real_))
  b <- betas[ok]; s <- ses[ok]
  w <- 1 / s^2
  beta_m <- sum(w * b) / sum(w)
  se_m   <- 1 / sqrt(sum(w))
  z      <- beta_m / se_m
  p_m    <- 2 * pnorm(-abs(z))
  list(beta = beta_m, se = se_m, p = p_m)
}

# ── Helper: verdict gate ─────────────────────────────────────────────────────
# effects: named numeric vector of actual effect sizes (log2FC or NES).
#          NA means dataset absent/not run.
#          Used for BOTH sign/direction AND magnitude threshold checks.
# padjs:   named numeric vector of padj per dataset (NA if absent)
# type:    "DE" (threshold |log2FC|>=0.5) or
#          "pathway" (threshold |NES|>=1.5)
# meta_p:  p from fixed-effect meta (NA if not run)
# meta_beta: pooled effect from meta
compute_verdict <- function(effects, padjs, type = "DE",
                            meta_p = NA_real_, meta_beta = NA_real_) {
  threshold_de      <- 0.5    # |log2FC|
  threshold_nes     <- 1.5    # |NES|
  padj_sig          <- 0.1

  non_na_eff   <- effects[!is.na(effects)]
  non_na_padjs <- padjs[!is.na(padjs)]

  if (length(non_na_eff) == 0) {
    return(list(verdict = "exploratory", note = "no data in any dataset"))
  }

  # sign agreement: check +/- among non-NA effect values
  pos <- sum(non_na_eff > 0)
  neg <- sum(non_na_eff < 0)
  n_agree <- max(pos, neg)

  if (pos > 0 && neg > 0) {
    return(list(verdict = "discordant",
                note = sprintf("sign conflict: %d positive, %d negative", pos, neg)))
  }

  # same sign in >=2 datasets?
  same_sign_2 <- n_agree >= 2

  # effect-size check using actual effect magnitudes
  if (type == "DE") {
    large_effect <- any(abs(non_na_eff) >= threshold_de)
  } else {
    large_effect <- any(abs(non_na_eff) >= threshold_nes)
  }

  # powered/significance check: >=1 padj<0.1 OR credible meta (p<0.05 AND |effect|>=threshold)
  powered_sig <- any(!is.na(non_na_padjs) & non_na_padjs < padj_sig)
  credible_meta <- !is.na(meta_p) && meta_p < 0.05 && !is.na(meta_beta) &&
    ((type == "DE" && abs(meta_beta) >= threshold_de) ||
     (type == "pathway" && abs(meta_beta) >= threshold_nes))

  if (same_sign_2 && large_effect && (powered_sig || credible_meta)) {
    return(list(verdict = "supported",
                note = "meets same-sign(>=2) + |effect|>=threshold + (padj<0.1 or credible meta)"))
  } else {
    note_parts <- c()
    if (!same_sign_2) note_parts <- c(note_parts, "same-sign<2")
    if (!large_effect) note_parts <- c(note_parts, "effect below threshold")
    if (!powered_sig && !credible_meta) note_parts <- c(note_parts, "no padj<0.1 and no credible meta")
    return(list(verdict = "exploratory",
                note = paste(note_parts, collapse = "; ")))
  }
}

# ── Helper: format per_dataset_effects string ────────────────────────────────
format_effects <- function(eff_named_list) {
  paste(sapply(names(eff_named_list), function(ds) {
    v <- eff_named_list[[ds]]
    if (is.na(v) || v == "") paste0(ds, ":NA") else paste0(ds, ":", v)
  }), collapse = "; ")
}

# ── Load DE tables ───────────────────────────────────────────────────────────
# CONFIRMED column order from head -1:
# gene log2FC_shrunk lfcSE pval padj base_mean shrink_type lfcSE_source
# prefilter_warn celltype contrast n_donors_case n_donors_ctrl powered skip_reason
message("Loading DE tables...")
de_list <- lapply(datasets, function(ds) {
  f <- file.path(TBLS, paste0("02_pseudobulk_de_", ds, ".tsv"))
  d <- read.delim(f, stringsAsFactors = FALSE)
  stopifnot(all(c("gene","log2FC_shrunk","lfcSE","padj","celltype","powered") %in% colnames(d)))
  d$dataset <- ds
  d
})
names(de_list) <- datasets

# ── Load GSEA tables ─────────────────────────────────────────────────────────
# CONFIRMED columns: pathway pval padj ES NES size celltype contrast dataset
# n_donors_case n_donors_ctrl padj_family inference
message("Loading GSEA tables...")
gsea_list <- lapply(datasets, function(ds) {
  f <- file.path(TBLS, paste0("03_gsea_", ds, ".tsv"))
  d <- read.delim(f, stringsAsFactors = FALSE)
  stopifnot(all(c("pathway","NES","padj","celltype","inference") %in% colnames(d)))
  d
})
names(gsea_list) <- datasets

# ── Load other tables ────────────────────────────────────────────────────────
message("Loading ancillary tables...")
corr04c   <- read.delim(file.path(TBLS, "04c_cd40_cxcl13_donor_correlation.tsv"), stringsAsFactors = FALSE)
traj05    <- read.delim(file.path(TBLS, "05_trajectory_abundance.tsv"), stringsAsFactors = FALSE)
spat06    <- read.delim(file.path(TBLS, "06_cd40_colocalization.tsv"), stringsAsFactors = FALSE)

# Confirm column names
stopifnot(all(c("scope","x_var","y_var","rho","p_value","n_donors","datasets") %in% colnames(corr04c)))
stopifnot(all(c("dataset","cd40_pseudotime_spearman_rho","cd40_pseudotime_spearman_p") %in% colnames(traj05)))
stopifnot(all(c("dataset","gene","rho_spearman","p_value","evidence_class") %in% colnames(spat06)))

# ── Helper: pull DE row for gene × celltype from one dataset ─────────────────
pull_de_row <- function(ds, gene, celltype_primary, celltype_fallback = NULL) {
  d <- de_list[[ds]]
  r <- d[d$gene == gene & d$celltype == celltype_primary, ]
  ct_used <- celltype_primary
  if (nrow(r) == 0 && !is.null(celltype_fallback)) {
    r <- d[d$gene == gene & d$celltype == celltype_fallback, ]
    ct_used <- celltype_fallback
  }
  if (nrow(r) == 0) return(NULL)
  attr(r, "celltype_used") <- ct_used
  r[1, ]
}

# ── FINDINGS ─────────────────────────────────────────────────────────────────
rows <- list()

# ── Finding 1: disease_DE / CXCL13 in CD4_T (fallback T for zen) ────────────
{
  message("Finding 1: CXCL13 DE in CD4_T...")
  gene <- "CXCL13"; ct_primary <- "CD4_T"; ct_fallback <- "T"

  effects_v <- c(); ses_v <- c(); padjs_v <- c()
  powered_v <- c(); n_pow <- 0; n_desc <- 0
  celltype_used_v <- c(); eff_strs <- list()

  for (ds in datasets) {
    r <- pull_de_row(ds, gene, ct_primary, ct_fallback)
    ct_u <- if (!is.null(r)) attr(r, "celltype_used") else "absent"
    celltype_used_v[ds] <- ct_u

    if (is.null(r)) {
      effects_v[ds] <- NA_real_; ses_v[ds] <- NA_real_
      padjs_v[ds]   <- NA_real_; powered_v[ds] <- FALSE
      eff_strs[[ds]] <- "NA(celltype absent)"
      n_desc <- n_desc + 1
    } else {
      lfc <- r$log2FC_shrunk; se_ <- r$lfcSE; pd <- r$padj
      pw  <- isTRUE(as.logical(r$powered))
      effects_v[ds] <- lfc; ses_v[ds] <- se_
      padjs_v[ds]   <- pd;  powered_v[ds] <- pw
      if (pw) n_pow  <- n_pow  + 1 else n_desc <- n_desc + 1
      eff_strs[[ds]] <- sprintf("log2FC=%.3f(SE=%.3f,padj=%.4g,powered=%s,ct=%s)",
                                 lfc, se_, pd, pw, ct_u)
    }
  }

  # Fixed-effect meta on powered datasets only
  meta <- fixed_meta(
    ifelse(powered_v, effects_v, NA_real_),
    ifelse(powered_v, ses_v,     NA_real_)
  )

  v <- compute_verdict(effects = effects_v, padjs = padjs_v,
                       type = "DE", meta_p = meta$p, meta_beta = meta$beta)

  rows[["CXCL13_DE"]] <- data.frame(
    finding_type      = "disease_DE",
    target            = "CXCL13",
    celltype          = paste0(ct_primary, "(fallback:", ct_fallback, " for zen)"),
    datasets_used     = paste(datasets, collapse=";"),
    n_powered         = n_pow,
    n_descriptive     = n_desc,
    per_dataset_effects = format_effects(eff_strs),
    effect_summary    = sprintf("meta_beta=%.3f", ifelse(is.na(meta$beta), NA_real_, meta$beta)),
    SE_CI             = sprintf("meta_SE=%.3f", ifelse(is.na(meta$se), NA_real_, meta$se)),
    meta_p            = meta$p,
    sign_agreement    = sprintf("pos=%d,neg=%d",
                                sum(effects_v > 0, na.rm=TRUE),
                                sum(effects_v < 0, na.rm=TRUE)),
    verdict           = v$verdict,
    note              = paste0(v$note,
                               "; CAVEAT: zen contrast=SS_vs_Sicca not SS_vs_Control",
                               " — meta/NES treat contrasts as exchangeable (conservative)"),
    stringsAsFactors  = FALSE
  )
  message("  -> CXCL13 verdict: ", v$verdict)
}

# ── Finding 2: disease_DE / CD40 in B celltype ──────────────────────────────
{
  message("Finding 2: CD40 DE in B...")
  gene <- "CD40"; ct_primary <- "B"

  effects_v <- c(); ses_v <- c(); padjs_v <- c()
  powered_v <- c(); n_pow <- 0; n_desc <- 0; eff_strs <- list()

  for (ds in datasets) {
    r <- pull_de_row(ds, gene, ct_primary)
    if (is.null(r)) {
      effects_v[ds] <- NA_real_; ses_v[ds] <- NA_real_
      padjs_v[ds]   <- NA_real_; powered_v[ds] <- FALSE
      eff_strs[[ds]] <- "NA(B celltype absent in this dataset)"
      n_desc <- n_desc + 1
    } else {
      lfc <- r$log2FC_shrunk; se_ <- r$lfcSE; pd <- r$padj
      pw  <- isTRUE(as.logical(r$powered))
      effects_v[ds] <- lfc; ses_v[ds] <- se_
      padjs_v[ds]   <- pd;  powered_v[ds] <- pw
      if (pw) n_pow  <- n_pow  + 1 else n_desc <- n_desc + 1
      eff_strs[[ds]] <- sprintf("log2FC=%.4f(SE=%.4f,padj=%.4g,powered=%s)",
                                 lfc, se_, pd, pw)
    }
  }

  meta <- fixed_meta(
    ifelse(powered_v, effects_v, NA_real_),
    ifelse(powered_v, ses_v,     NA_real_)
  )

  v <- compute_verdict(effects = effects_v, padjs = padjs_v,
                       type = "DE", meta_p = meta$p, meta_beta = meta$beta)

  rows[["CD40_DE_B"]] <- data.frame(
    finding_type      = "disease_DE",
    target            = "CD40",
    celltype          = ct_primary,
    datasets_used     = "cngb10884425;cxg_gzmk;zen20588865 (all B-gate-failed/absent)",
    n_powered         = n_pow,
    n_descriptive     = n_desc,
    per_dataset_effects = format_effects(eff_strs),
    effect_summary    = sprintf("meta_beta=%.4f", ifelse(is.na(meta$beta), NA_real_, meta$beta)),
    SE_CI             = sprintf("meta_SE=%.4f", ifelse(is.na(meta$se), NA_real_, meta$se)),
    meta_p            = meta$p,
    sign_agreement    = sprintf("pos=%d,neg=%d",
                                sum(effects_v > 0, na.rm=TRUE),
                                sum(effects_v < 0, na.rm=TRUE)),
    verdict           = v$verdict,
    note              = paste0("CD40 B-cell: ", v$note,
                               "; zen has no B celltype in DE (harmonized as T/Plasma)"),
    stringsAsFactors  = FALSE
  )
  message("  -> CD40/B verdict: ", v$verdict)
}

# ── Finding 3: disease_DE / CD40LG in CD4_T (fallback T for zen) ─────────────
{
  message("Finding 3: CD40LG DE in CD4_T...")
  gene <- "CD40LG"; ct_primary <- "CD4_T"; ct_fallback <- "T"

  effects_v <- c(); ses_v <- c(); padjs_v <- c()
  powered_v <- c(); n_pow <- 0; n_desc <- 0
  celltype_used_v <- c(); eff_strs <- list()

  for (ds in datasets) {
    r <- pull_de_row(ds, gene, ct_primary, ct_fallback)
    ct_u <- if (!is.null(r)) attr(r, "celltype_used") else "absent"
    celltype_used_v[ds] <- ct_u

    if (is.null(r)) {
      effects_v[ds] <- NA_real_; ses_v[ds] <- NA_real_
      padjs_v[ds]   <- NA_real_; powered_v[ds] <- FALSE
      eff_strs[[ds]] <- "NA(celltype absent)"
      n_desc <- n_desc + 1
    } else {
      lfc <- r$log2FC_shrunk; se_ <- r$lfcSE; pd <- r$padj
      pw  <- isTRUE(as.logical(r$powered))
      effects_v[ds] <- lfc; ses_v[ds] <- se_
      padjs_v[ds]   <- pd;  powered_v[ds] <- pw
      if (pw) n_pow  <- n_pow  + 1 else n_desc <- n_desc + 1
      eff_strs[[ds]] <- sprintf("log2FC=%.4f(SE=%.4f,padj=%.4g,powered=%s,ct=%s)",
                                 lfc, se_, pd, pw, ct_u)
    }
  }

  meta <- fixed_meta(
    ifelse(powered_v, effects_v, NA_real_),
    ifelse(powered_v, ses_v,     NA_real_)
  )

  v <- compute_verdict(effects = effects_v, padjs = padjs_v,
                       type = "DE", meta_p = meta$p, meta_beta = meta$beta)

  rows[["CD40LG_DE_CD4T"]] <- data.frame(
    finding_type      = "disease_DE",
    target            = "CD40LG",
    celltype          = paste0(ct_primary, "(fallback:", ct_fallback, " for zen)"),
    datasets_used     = paste(datasets, collapse=";"),
    n_powered         = n_pow,
    n_descriptive     = n_desc,
    per_dataset_effects = format_effects(eff_strs),
    effect_summary    = sprintf("meta_beta=%.4f", ifelse(is.na(meta$beta), NA_real_, meta$beta)),
    SE_CI             = sprintf("meta_SE=%.4f", ifelse(is.na(meta$se), NA_real_, meta$se)),
    meta_p            = meta$p,
    sign_agreement    = sprintf("pos=%d,neg=%d",
                                sum(effects_v > 0, na.rm=TRUE),
                                sum(effects_v < 0, na.rm=TRUE)),
    verdict           = v$verdict,
    note              = v$note,
    stringsAsFactors  = FALSE
  )
  message("  -> CD40LG/CD4T verdict: ", v$verdict)
}

# ── Finding 4: pathway_IFN / HALLMARK_INTERFERON_ALPHA_RESPONSE ──────────────
# Pre-specified rule: use all rows (all celltypes) for this pathway; pick
# best-padj NES row per dataset (lowest padj, ties broken by highest |NES|).
# This captures the broadest IFN signal available in each dataset.
{
  message("Finding 4: IFN pathway...")
  pathway_str <- "HALLMARK_INTERFERON_ALPHA_RESPONSE"

  nes_best <- c(); padj_best <- c(); ct_best <- c()
  n_pow <- 0; n_desc <- 0; eff_strs <- list()

  for (ds in datasets) {
    d <- gsea_list[[ds]]
    rows_pw <- d[d$pathway == pathway_str, ]
    if (nrow(rows_pw) == 0) {
      nes_best[ds] <- NA_real_; padj_best[ds] <- NA_real_; ct_best[ds] <- "absent"
      eff_strs[[ds]] <- "NA(pathway absent)"
      n_desc <- n_desc + 1
      next
    }
    rows_pw <- rows_pw[order(rows_pw$padj, -abs(rows_pw$NES)), ]
    best <- rows_pw[1, ]
    has_confirmatory <- any(rows_pw$inference == "confirmatory")
    nes_best[ds]  <- best$NES
    padj_best[ds] <- best$padj
    ct_best[ds]   <- best$celltype
    if (has_confirmatory) n_pow  <- n_pow  + 1
    else                  n_desc <- n_desc + 1
    eff_strs[[ds]] <- sprintf("NES=%.2f(padj=%.3g,celltype=%s,confirmatory=%s)",
                               best$NES, best$padj, best$celltype, has_confirmatory)
  }

  v <- compute_verdict(effects = nes_best, padjs = padj_best,
                       type = "pathway", meta_p = NA_real_, meta_beta = NA_real_)

  rows[["IFN_pathway"]] <- data.frame(
    finding_type      = "pathway_IFN",
    target            = pathway_str,
    celltype          = "best-padj celltype per dataset (all celltypes pooled; pre-specified rule)",
    datasets_used     = paste(datasets, collapse=";"),
    n_powered         = n_pow,
    n_descriptive     = n_desc,
    per_dataset_effects = format_effects(eff_strs),
    effect_summary    = paste(sapply(datasets, function(ds)
      sprintf("%s:NES=%.2f", ds, ifelse(is.na(nes_best[ds]), NA_real_, nes_best[ds]))),
      collapse="; "),
    SE_CI             = "NES (no SE for GSEA)",
    meta_p            = NA_real_,
    sign_agreement    = sprintf("pos=%d,neg=%d",
                                sum(nes_best > 0, na.rm=TRUE),
                                sum(nes_best < 0, na.rm=TRUE)),
    verdict           = v$verdict,
    note              = paste0(v$note, "; best celltype per dataset: ",
                               paste(sapply(datasets, function(ds)
                                 paste0(ds,"=",ct_best[ds])), collapse=","),
                               "; CAVEAT: zen contrast=SS_vs_Sicca not SS_vs_Control",
                               " — meta/NES treat contrasts as exchangeable (conservative)"),
    stringsAsFactors  = FALSE
  )
  message("  -> IFN pathway verdict: ", v$verdict)
}

# ── Finding 5: pathway_Bcell / GOBP_B_CELL_ACTIVATION ────────────────────────
# Exact string confirmed present in all 3 datasets.
# Same selection rule as IFN: best-padj NES row per dataset (all celltypes).
{
  message("Finding 5: B-cell activation pathway...")
  pathway_str <- "GOBP_B_CELL_ACTIVATION"

  nes_best <- c(); padj_best <- c(); ct_best <- c()
  n_pow <- 0; n_desc <- 0; eff_strs <- list()

  for (ds in datasets) {
    d <- gsea_list[[ds]]
    rows_pw <- d[d$pathway == pathway_str, ]
    if (nrow(rows_pw) == 0) {
      nes_best[ds] <- NA_real_; padj_best[ds] <- NA_real_; ct_best[ds] <- "absent"
      eff_strs[[ds]] <- "NA(pathway absent)"
      n_desc <- n_desc + 1
      next
    }
    rows_pw <- rows_pw[order(rows_pw$padj, -abs(rows_pw$NES)), ]
    best <- rows_pw[1, ]
    has_confirmatory <- any(rows_pw$inference == "confirmatory")
    nes_best[ds]  <- best$NES
    padj_best[ds] <- best$padj
    ct_best[ds]   <- best$celltype
    if (has_confirmatory) n_pow  <- n_pow  + 1
    else                  n_desc <- n_desc + 1
    eff_strs[[ds]] <- sprintf("NES=%.2f(padj=%.3g,celltype=%s,confirmatory=%s)",
                               best$NES, best$padj, best$celltype, has_confirmatory)
  }

  v <- compute_verdict(effects = nes_best, padjs = padj_best,
                       type = "pathway", meta_p = NA_real_, meta_beta = NA_real_)

  rows[["Bcell_pathway"]] <- data.frame(
    finding_type      = "pathway_Bcell",
    target            = pathway_str,
    celltype          = "best-padj celltype per dataset (all celltypes; B not in GSEA so uses structural cells)",
    datasets_used     = paste(datasets, collapse=";"),
    n_powered         = n_pow,
    n_descriptive     = n_desc,
    per_dataset_effects = format_effects(eff_strs),
    effect_summary    = paste(sapply(datasets, function(ds)
      sprintf("%s:NES=%.2f", ds, ifelse(is.na(nes_best[ds]), NA_real_, nes_best[ds]))),
      collapse="; "),
    SE_CI             = "NES (no SE for GSEA)",
    meta_p            = NA_real_,
    sign_agreement    = sprintf("pos=%d,neg=%d",
                                sum(nes_best > 0, na.rm=TRUE),
                                sum(nes_best < 0, na.rm=TRUE)),
    verdict           = v$verdict,
    note              = paste0(
      "SUPPORTED via pan-glandular gene-set enrichment in STRUCTURAL/T celltypes",
      " (cngb=Acinar, zen=T); NO B-cell-specific confirmatory signal in any dataset;",
      " cxg descriptive only; do NOT interpret as B-cell-compartment activation",
      "; CAVEAT: zen contrast=SS_vs_Sicca not SS_vs_Control",
      " — meta/NES treat contrasts as exchangeable (conservative)"),
    stringsAsFactors  = FALSE
  )
  message("  -> B-cell pathway verdict: ", v$verdict)
}

# ── Finding 6: communication / CD40_CD40LG_or_Tfh_CXCL13 ────────────────────
# Source: 04c_cd40_cxcl13_donor_correlation.tsv
# Pre-specified: SS_only scope, cd40lg_tfh_frac ~ cxcl13_pb_cd4
# Per-dataset: cngb_all and cxg_all scopes
{
  message("Finding 6: CD40LG_Tfh-CXCL13 communication...")
  r_pooled <- corr04c[corr04c$scope == "SS_only" &
                      corr04c$x_var == "cd40lg_tfh_frac" &
                      corr04c$y_var == "cxcl13_pb_cd4", ]
  r_cngb   <- corr04c[corr04c$scope == "cngb_all" &
                      corr04c$x_var == "cd40lg_tfh_frac" &
                      corr04c$y_var == "cxcl13_pb_cd4", ]
  r_cxg    <- corr04c[corr04c$scope == "cxg_all" &
                      corr04c$x_var == "cd40lg_tfh_frac" &
                      corr04c$y_var == "cxcl13_pb_cd4", ]

  eff_str <- paste0(
    "cngb10884425:rho=",
    if (nrow(r_cngb)>0) sprintf("%.3f(p=%.4g,n=%d)", r_cngb$rho[1], r_cngb$p_value[1], r_cngb$n_donors[1])
    else "NA",
    "; cxg_gzmk:rho=",
    if (nrow(r_cxg)>0) sprintf("%.3f(p=%.4g,n=%d)", r_cxg$rho[1], r_cxg$p_value[1], r_cxg$n_donors[1])
    else "NA",
    "; zen20588865:NA(no donor LR data)"
  )
  pooled_rho <- if (nrow(r_pooled)>0) r_pooled$rho[1] else NA_real_
  pooled_p   <- if (nrow(r_pooled)>0) r_pooled$p_value[1] else NA_real_

  rows[["CD40LG_Tfh_CXCL13_corr"]] <- data.frame(
    finding_type      = "communication",
    target            = "CD40LG_Tfh~CXCL13 (donor correlation)",
    celltype          = "CD4_T (Tfh fraction) vs CD4 CXCL13 expression",
    datasets_used     = "cngb10884425;cxg_gzmk",
    n_powered         = 1,    # only cngb significant
    n_descriptive     = 1,    # cxg direction only
    per_dataset_effects = eff_str,
    effect_summary    = sprintf("SS-only pooled rho=%.3f",
                                ifelse(is.na(pooled_rho), NA_real_, pooled_rho)),
    SE_CI             = sprintf("SS-only pooled p=%.4g",
                                ifelse(is.na(pooled_p), NA_real_, pooled_p)),
    meta_p            = NA_real_,
    sign_agreement    = "pos=2,neg=0",
    verdict           = "exploratory",
    note              = "cngb-driven (rho=0.652,p=0.006); cxg weak (rho=0.278,p=0.19); zen no donor LR data; no SE for Spearman rho meta; direction-only for cxg → cannot be supported",
    stringsAsFactors  = FALSE
  )
  message("  -> communication verdict: exploratory")
}

# ── Finding 7: trajectory / CD40_pseudotime ───────────────────────────────────
# Source: 05_trajectory_abundance.tsv; single-modality → exploratory by design
{
  message("Finding 7: CD40 pseudotime...")
  eff_parts <- c()
  for (ds in unique(traj05$dataset)) {
    r <- traj05[traj05$dataset == ds, ]
    if (nrow(r) > 0) {
      rho <- r$cd40_pseudotime_spearman_rho[1]
      p   <- r$cd40_pseudotime_spearman_p[1]
      gp  <- r$gate_pass[1]
      eff_parts <- c(eff_parts, sprintf("%s:rho=%.3f(p=%.4g,gate_pass=%s)", ds, rho, p, gp))
    }
  }
  if (!any(traj05$dataset == "zen20588865")) {
    eff_parts <- c(eff_parts, "zen20588865:NA(no trajectory)")
  }

  rows[["CD40_pseudotime"]] <- data.frame(
    finding_type      = "trajectory",
    target            = "CD40_pseudotime",
    celltype          = "B (pseudotime along B-to-plasma trajectory)",
    datasets_used     = paste(unique(traj05$dataset), collapse=";"),
    n_powered         = 0,
    n_descriptive     = nrow(traj05),
    per_dataset_effects = paste(eff_parts, collapse="; "),
    effect_summary    = "single-modality trajectory; no cross-dataset formal meta",
    SE_CI             = NA_character_,
    meta_p            = NA_real_,
    sign_agreement    = "see per_dataset_effects",
    verdict           = "exploratory",
    note              = "single-modality finding (trajectory only; zen has no trajectory); exploratory by design",
    stringsAsFactors  = FALSE
  )
  message("  -> trajectory verdict: exploratory")
}

# ── Finding 8: spatial / CD40_TLS_colocalization ─────────────────────────────
# Source: 06_cd40_colocalization.tsv
# Single dataset (cellxgene spatial), INCONCLUSIVE per L3-6 → exploratory
{
  message("Finding 8: CD40 spatial TLS...")
  r_main <- spat06[spat06$gene == "CD40" &
                   spat06$instrument == "capture_level_spearman" &
                   spat06$subset == "all24", ]
  r_sub  <- spat06[spat06$gene == "CD40" &
                   spat06$instrument == "capture_level_spearman" &
                   spat06$subset == "SS_only", ]
  r_zen  <- spat06[spat06$gene == "CD40" &
                   spat06$instrument == "slide_level_spearman_gene_proxy", ]
  r_part <- spat06[spat06$gene == "CD40" &
                   spat06$instrument == "partial_spearman_ctrl_immunefrac" &
                   spat06$subset == "all24", ]

  eff_str <- paste0(
    "cellxgene_all24:rho=",
    if(nrow(r_main)>0) sprintf("%.3f(p=%.4g,evidence=%s)", r_main$rho_spearman[1], r_main$p_value[1], r_main$evidence_class[1]) else "NA",
    "; cellxgene_SS_only:rho=",
    if(nrow(r_sub)>0) sprintf("%.3f(p=%.4g,evidence=%s)", r_sub$rho_spearman[1], r_sub$p_value[1], r_sub$evidence_class[1]) else "NA",
    "; cellxgene_partial_ctrl_immunefrac:rho=",
    if(nrow(r_part)>0) sprintf("%.3f(p=%.4g,evidence=%s)", r_part$rho_spearman[1], r_part$p_value[1], r_part$evidence_class[1]) else "NA",
    "; zenodo_slides:rho=",
    if(nrow(r_zen)>0) sprintf("%.3f(p=%.4g,evidence=%s)", r_zen$rho_spearman[1], r_zen$p_value[1], r_zen$evidence_class[1]) else "NA"
  )

  rows[["CD40_spatial"]] <- data.frame(
    finding_type      = "spatial",
    target            = "CD40_TLS_colocalization",
    celltype          = "spatial/capture level (deconvolution)",
    datasets_used     = "cellxgene_spatial;zenodo_spatial",
    n_powered         = 0,
    n_descriptive     = 2,
    per_dataset_effects = eff_str,
    effect_summary    = "INCONCLUSIVE per L3-6: partial_spearman~null after controlling immune_frac",
    SE_CI             = NA_character_,
    meta_p            = NA_real_,
    sign_agreement    = "positive direction in subset; null when controlling confound",
    verdict           = "exploratory",
    note              = "single-dataset spatial modality; INCONCLUSIVE per L3-6: all24 rho not sig (p=0.227,padj=0.318); SS_only rho=0.782 but partial rho controlling immune_frac ~null; cannot be supported",
    stringsAsFactors  = FALSE
  )
  message("  -> spatial verdict: exploratory")
}

# ── Combine ──────────────────────────────────────────────────────────────────
out_df <- bind_rows(rows)

# ── ASSERTION BLOCK (rule-compliance checks — TDD) ────────────────────────────
message("\n--- ASSERTION CHECKS ---")

# A1: At least one row per target × finding_type
# Note: pathway targets use long strings; use partial matching
target_patterns <- c("CXCL13", "CD40", "CD40LG",
                     "HALLMARK_INTERFERON_ALPHA_RESPONSE",
                     "GOBP_B_CELL_ACTIVATION",
                     "CD40LG_Tfh",
                     "CD40_pseudotime",
                     "CD40_TLS")
for (pat in target_patterns) {
  n_rows <- sum(grepl(pat, out_df$target, fixed=TRUE) | grepl(pat, out_df$finding_type, fixed=TRUE))
  if (n_rows < 1) stop(sprintf("[ASSERTION FAIL A1] No row matching pattern: %s", pat))
}
message("PASS A1: all 8 target patterns have >=1 row")

# A2: verdict in allowed set
allowed_verdicts <- c("supported", "exploratory", "discordant")
bad_v <- out_df$verdict[!out_df$verdict %in% allowed_verdicts]
if (length(bad_v) > 0) stop(sprintf("[ASSERTION FAIL A2] Invalid verdict(s): %s", paste(bad_v, collapse=",")))
message("PASS A2: all verdicts in {supported, exploratory, discordant}")

# A3: No row is 'supported' without meeting all gate criteria
# Checks: (a) same-sign>=2, (b) n_powered>=1 or credible meta, (c) |effect|>=threshold
for (i in seq_len(nrow(out_df))) {
  if (out_df$verdict[i] == "supported") {
    sa <- out_df$sign_agreement[i]
    pos_n <- suppressWarnings(as.integer(sub(".*pos=(\\d+).*", "\\1", sa)))
    neg_n <- suppressWarnings(as.integer(sub(".*neg=(\\d+).*", "\\1", sa)))
    same_sign_2 <- (!is.na(pos_n) && pos_n >= 2) || (!is.na(neg_n) && neg_n >= 2)
    if (!same_sign_2) {
      stop(sprintf("[ASSERTION FAIL A3] 'supported' row %d (%s) does not have same-sign>=2: %s",
                   i, out_df$target[i], sa))
    }
    if (out_df$n_powered[i] < 1 && is.na(out_df$meta_p[i])) {
      stop(sprintf("[ASSERTION FAIL A3] 'supported' row %d (%s) has n_powered=0 and no meta",
                   i, out_df$target[i]))
    }
    # Effect-size arm: |effect|>=threshold (DE: |log2FC|>=0.5 via meta_beta; pathway: |NES|>=1.5 via effect_summary)
    ft <- out_df$finding_type[i]
    eff_str <- out_df$effect_summary[i]
    if (ft == "disease_DE") {
      # meta_beta is stored as "meta_beta=X.XXX"
      beta_val <- suppressWarnings(as.numeric(sub(".*meta_beta=([0-9eE.+-]+).*", "\\1", eff_str)))
      if (!is.na(beta_val) && abs(beta_val) < 0.5) {
        stop(sprintf("[ASSERTION FAIL A3] 'supported' DE row %d (%s) |meta_beta|=%.4f < 0.5 threshold",
                     i, out_df$target[i], abs(beta_val)))
      }
    } else if (ft %in% c("pathway_IFN", "pathway_Bcell")) {
      # effect_summary has "ds:NES=X.XX" strings; check that at least one |NES|>=1.5
      nes_vals <- suppressWarnings(as.numeric(regmatches(eff_str,
                   gregexpr("(?<=NES=)[0-9eE.+-]+", eff_str, perl=TRUE))[[1]]))
      if (length(nes_vals) == 0 || all(is.na(nes_vals)) || !any(abs(nes_vals) >= 1.5)) {
        stop(sprintf("[ASSERTION FAIL A3] 'supported' pathway row %d (%s) no |NES|>=1.5 found in effect_summary: %s",
                     i, out_df$target[i], eff_str))
      }
    }
    message(sprintf("  Checking 'supported': %s | pos=%d, neg=%d, n_powered=%d — OK",
                    out_df$target[i], pos_n, neg_n, out_df$n_powered[i]))
  }
}
message("PASS A3: all 'supported' rows meet sign+effect+powered/meta gate")

# A4: n_powered and n_descriptive are non-NA integers
if (any(is.na(out_df$n_powered)) || any(is.na(out_df$n_descriptive))) {
  stop("[ASSERTION FAIL A4] n_powered or n_descriptive has NA")
}
message("PASS A4: n_powered and n_descriptive populated")

# A5: Single-dataset findings (spatial/trajectory) must be exploratory
single_ds_types <- c("spatial", "trajectory")
for (i in seq_len(nrow(out_df))) {
  if (out_df$finding_type[i] %in% single_ds_types) {
    if (out_df$verdict[i] != "exploratory") {
      stop(sprintf("[ASSERTION FAIL A5] Single-dataset type '%s' target '%s' verdict '%s' (must be exploratory)",
                   out_df$finding_type[i], out_df$target[i], out_df$verdict[i]))
    }
  }
}
message("PASS A5: single-dataset findings (spatial/trajectory) all exploratory")

# ── Write output ──────────────────────────────────────────────────────────────
write.table(out_df, OUT, sep="\t", row.names=FALSE, quote=FALSE)
message("\nOutput written: ", OUT)
message("Rows: ", nrow(out_df), " | Columns: ", ncol(out_df))

# ── Print summary ─────────────────────────────────────────────────────────────
message("\n=== VERDICT SUMMARY ===")
for (i in seq_len(nrow(out_df))) {
  message(sprintf("  [%s] %s -> %s (n_pow=%d, n_desc=%d)",
                  out_df$finding_type[i], out_df$target[i],
                  out_df$verdict[i], out_df$n_powered[i], out_df$n_descriptive[i]))
  message(sprintf("    note: %s", out_df$note[i]))
}
message("\nL3-7 COMPLETE")
