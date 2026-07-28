#!/usr/bin/env Rscript
# 02_pseudobulk_de.R
# ------------------------------------------------------------------
# Donor-level pseudobulk DESeq2 for SS comprehensive syndrome project.
# Reads TSV pseudobulk matrices produced by 02a_make_pseudobulk.py.
#
# Contrasts:
#   cngb10884425 : SS vs Control  (11 SS / 5 Control donors)
#   cxg_gzmk     : SS vs Control  (11 SS / 14 Control donors)
#   zen20588865  : SS vs Sicca    (19 SS / 8 Sicca donors)
#
# Gates: ≥3 donors/group AND ≥20 cells/donor/celltype.
# Celltypes failing gate -> skipped, logged, powered=FALSE in output.
# Reports: shrunk log2FC + lfcSE (apeglm for ~disease; ashr for ~cov+disease).
# Fix 2026-07-01: conditional shrinkage — apeglm collapses (s≈0.002) when
# covariates present; use ashr for those designs. Wald pval/padj unchanged.
# ------------------------------------------------------------------

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(ggplot2)
  library(dplyr)
  library(readr)
})

# Ensure ashr is available (needed for covariate designs)
if (!requireNamespace("ashr", quietly = TRUE)) {
  install.packages("ashr", repos = "https://cloud.r-project.org")
}

# ── Paths ────────────────────────────────────────────────────────────────────
PBDIR  <- "/mnt/data3t/ss综合征/cellmech/results/layer3/pseudobulk"
TABDIR <- "/mnt/data3t/ss综合征/cellmech/results/layer3/tables"
FIGDIR <- "/mnt/data3t/ss综合征/cellmech/results/layer3/figures"
dir.create(TABDIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

# ── Dataset configs ───────────────────────────────────────────────────────────
DATASETS <- list(
  cngb10884425 = list(
    contrast   = "SS_vs_Control",
    case_label = "SS",
    ctrl_label = "Control",
    # tissue_source is all 'gland', no covariate needed
    # only 16 donors (5 ctrl) — keep design simple to preserve df
    covariates = character(0)
  ),
  cxg_gzmk = list(
    contrast   = "SS_vs_Control",
    case_label = "SS",
    ctrl_label = "Control",
    # 25 donors; batch is donor-nested (each donor ≈ 1 batch), collinear with donor
    # sex is available and not confounded with disease in this dataset
    # include sex if ≥ both levels present; otherwise drop
    covariates = c("sex")
  ),
  zen20588865 = list(
    contrast   = "SS_vs_Sicca",
    case_label = "SS",
    ctrl_label = "Sicca",
    # 27 donors; sex available
    covariates = c("sex")
  )
)

# ── Gate constants ────────────────────────────────────────────────────────────
MIN_DONORS_PER_GROUP <- 3
MIN_CELLS_PER_DONOR  <- 20

# ── Helper: run DESeq2 for one celltype ──────────────────────────────────────
run_deseq2_celltype <- function(counts_mat, meta, design_formula, contrast_vec,
                                coeff_name, ct_name, dataset_name) {
  # counts_mat: genes x donors (DESeq2 convention)
  # meta: donors x covariates (rownames = donor ids, in same order as counts_mat cols)
  tryCatch({
    dds <- DESeqDataSetFromMatrix(
      countData = counts_mat,
      colData   = meta,
      design    = design_formula
    )
    # Pre-filter: keep genes with ≥10 counts across all samples
    keep <- rowSums(counts(dds)) >= 10
    dds  <- dds[keep, ]
    if (nrow(dds) < 50) {
      warning(sprintf("[%s|%s] Only %d genes after prefilter", dataset_name, ct_name, nrow(dds)))
    }

    dds <- DESeq(dds, quiet = TRUE)

    # Results with shrinkage
    res_raw <- results(dds, contrast = contrast_vec, alpha = 0.05)
    # apeglm requires the coefficient name (works with contrast= via name=)
    # We'll use coeff_name derived from model matrix
    res_shrunk <- lfcShrink(dds, coef = coeff_name, type = "apeglm", quiet = TRUE)

    # Build output: merge shrunk LFC with pval/padj from raw results
    df <- as.data.frame(res_shrunk)
    df$pval      <- res_raw$pvalue
    df$padj      <- res_raw$padj
    df$base_mean <- res_raw$baseMean
    df$gene      <- rownames(df)
    df <- df[, c("gene", "log2FoldChange", "lfcSE", "pval", "padj", "base_mean")]
    colnames(df)[2:3] <- c("log2FC_shrunk", "lfcSE")

    return(df)
  }, error = function(e) {
    message(sprintf("  ERROR in DESeq2 for [%s|%s]: %s", dataset_name, ct_name, e$message))
    return(NULL)
  })
}

# ── Helper: determine apeglm coefficient name ─────────────────────────────────
get_coeff_name <- function(dds, case_label) {
  # Disease coefficient for apeglm: 'disease_SS_vs_Control' etc.
  cn <- resultsNames(dds)
  # Find the one containing the case label
  hit <- grep(case_label, cn, value = TRUE)
  if (length(hit) == 1) return(hit)
  # fallback: find 'disease' coefficient
  hit2 <- grep("^disease", cn, value = TRUE)
  if (length(hit2) == 1) return(hit2)
  stop(sprintf("Cannot determine apeglm coeff from: %s", paste(cn, collapse=", ")))
}

# ── Main loop ─────────────────────────────────────────────────────────────────
all_results <- list()

for (ds_name in names(DATASETS)) {
  cfg <- DATASETS[[ds_name]]
  cat(sprintf("\n%s\n=== Dataset: %s | Contrast: %s ===\n%s\n",
              strrep("=", 60), ds_name, cfg$contrast, strrep("=", 60)))

  ds_dir <- file.path(PBDIR, ds_name)

  # Read donor metadata
  meta_path <- file.path(ds_dir, "donor_meta.tsv")
  if (!file.exists(meta_path)) {
    stop(sprintf("donor_meta.tsv not found: %s", meta_path))
  }
  donor_meta <- read_tsv(meta_path, col_types = cols(.default = "c"), show_col_types = FALSE)
  colnames(donor_meta)[1] <- "donor_id"
  donor_meta <- as.data.frame(donor_meta)
  rownames(donor_meta) <- donor_meta$donor_id

  # Filter to relevant disease groups
  donor_meta <- donor_meta[donor_meta$disease %in% c(cfg$case_label, cfg$ctrl_label), ]
  donor_meta$disease <- factor(donor_meta$disease, levels = c(cfg$ctrl_label, cfg$case_label))
  # relevel so ctrl is reference
  cat(sprintf("  Donors in contrast: %d (case=%s: %d, ctrl=%s: %d)\n",
              nrow(donor_meta),
              cfg$case_label, sum(donor_meta$disease == cfg$case_label),
              cfg$ctrl_label, sum(donor_meta$disease == cfg$ctrl_label)))

  # Read cell counts
  cc_path <- file.path(ds_dir, "cell_counts.tsv")
  cell_counts <- read_tsv(cc_path, show_col_types = FALSE)
  colnames(cell_counts)[1] <- "donor_id"
  cell_counts <- as.data.frame(cell_counts)
  rownames(cell_counts) <- cell_counts$donor_id
  cell_counts$donor_id <- NULL

  # Identify available celltypes
  ct_dirs <- list.dirs(ds_dir, recursive = FALSE, full.names = FALSE)
  ct_dirs <- ct_dirs[file.exists(file.path(ds_dir, ct_dirs, "counts.tsv"))]
  cat(sprintf("  Celltypes found: %s\n", paste(ct_dirs, collapse=", ")))

  # Determine covariates available in donor_meta
  covariates_use <- character(0)
  for (cov in cfg$covariates) {
    if (cov %in% colnames(donor_meta)) {
      lvls <- unique(donor_meta[[cov]])
      lvls <- lvls[!is.na(lvls)]
      if (length(lvls) >= 2) {
        covariates_use <- c(covariates_use, cov)
        cat(sprintf("  Covariate '%s' included (levels: %s)\n", cov, paste(lvls, collapse=",")))
      } else {
        cat(sprintf("  Covariate '%s' skipped (only 1 level: %s)\n", cov, paste(lvls, collapse=",")))
      }
    } else {
      cat(sprintf("  Covariate '%s' not in donor_meta — skipped\n", cov))
    }
  }

  ds_results_list <- list()

  for (ct_safe in ct_dirs) {
    # Map safe name back to original (underscore → may be space or /)
    ct_name <- gsub("_", " ", ct_safe)  # approximate; we use ct_safe for file ops
    # Actually use the directory as identifier
    cat(sprintf("\n  --- Celltype: %s ---\n", ct_safe))

    # Load counts
    pb_path <- file.path(ds_dir, ct_safe, "counts.tsv")
    pb <- read_tsv(pb_path, show_col_types = FALSE)
    colnames(pb)[1] <- "donor_id"
    pb <- as.data.frame(pb)
    rownames(pb) <- pb$donor_id
    pb$donor_id <- NULL

    # Filter donors to those in contrast groups
    valid_donors <- intersect(rownames(pb), rownames(donor_meta))
    pb   <- pb[valid_donors, , drop = FALSE]
    meta <- donor_meta[valid_donors, , drop = FALSE]

    n_case <- sum(meta$disease == cfg$case_label)
    n_ctrl <- sum(meta$disease == cfg$ctrl_label)
    cat(sprintf("    Donors: case=%d, ctrl=%d\n", n_case, n_ctrl))

    # Gate 1: ≥3 donors per group
    gate1_pass <- (n_case >= MIN_DONORS_PER_GROUP) & (n_ctrl >= MIN_DONORS_PER_GROUP)
    if (!gate1_pass) {
      cat(sprintf("    GATE FAIL (donor count): case=%d ctrl=%d — SKIP\n", n_case, n_ctrl))
      # Still emit rows with powered=FALSE (no p-value)
      # We'll add placeholder row with powered=FALSE at output stage
      ds_results_list[[ct_safe]] <- data.frame(
        gene          = NA_character_,
        celltype      = ct_safe,
        contrast      = cfg$contrast,
        log2FC_shrunk = NA_real_,
        lfcSE         = NA_real_,
        pval          = NA_real_,
        padj          = NA_real_,
        base_mean     = NA_real_,
        n_donors_case = n_case,
        n_donors_ctrl = n_ctrl,
        powered       = FALSE,
        skip_reason   = sprintf("donors_case=%d donors_ctrl=%d below gate (%d)",
                                n_case, n_ctrl, MIN_DONORS_PER_GROUP),
        stringsAsFactors = FALSE
      )
      next
    }

    # Gate 2: ≥20 cells per donor per celltype
    # Get cell counts for this celltype
    ct_col <- ct_safe  # column name in cell_counts
    if (ct_col %in% colnames(cell_counts)) {
      cells_per_donor <- cell_counts[valid_donors, ct_col, drop = TRUE]
      names(cells_per_donor) <- valid_donors

      # Donors failing ≥20 cells threshold
      fail_donors <- names(cells_per_donor)[cells_per_donor < MIN_CELLS_PER_DONOR]
      if (length(fail_donors) > 0) {
        cat(sprintf("    Donors failing ≥20 cells gate: %s\n",
                    paste(sprintf("%s(%d)", fail_donors,
                                  cells_per_donor[fail_donors]), collapse=", ")))
        # Remove failing donors
        keep_donors <- setdiff(valid_donors, fail_donors)
        pb   <- pb[keep_donors, , drop = FALSE]
        meta <- meta[keep_donors, , drop = FALSE]
        n_case <- sum(meta$disease == cfg$case_label)
        n_ctrl <- sum(meta$disease == cfg$ctrl_label)
        cat(sprintf("    After cell-gate: case=%d, ctrl=%d\n", n_case, n_ctrl))
      }
    } else {
      cat(sprintf("    WARNING: celltype '%s' not in cell_counts — skipping cell gate\n", ct_col))
    }

    # Re-check gate after cell filtering
    gate_pass <- (n_case >= MIN_DONORS_PER_GROUP) & (n_ctrl >= MIN_DONORS_PER_GROUP)
    if (!gate_pass) {
      cat(sprintf("    GATE FAIL (after cell-gate): case=%d ctrl=%d — SKIP\n", n_case, n_ctrl))
      ds_results_list[[ct_safe]] <- data.frame(
        gene          = NA_character_,
        celltype      = ct_safe,
        contrast      = cfg$contrast,
        log2FC_shrunk = NA_real_,
        lfcSE         = NA_real_,
        pval          = NA_real_,
        padj          = NA_real_,
        base_mean     = NA_real_,
        n_donors_case = n_case,
        n_donors_ctrl = n_ctrl,
        powered       = FALSE,
        skip_reason   = sprintf("after_cell_gate: donors_case=%d donors_ctrl=%d below gate",
                                n_case, n_ctrl),
        stringsAsFactors = FALSE
      )
      next
    }

    # Build design
    # Check if covariates vary across remaining donors (avoid rank-deficient matrices)
    active_covs <- character(0)
    for (cov in covariates_use) {
      if (cov %in% colnames(meta)) {
        lvls <- unique(na.omit(meta[[cov]]))
        if (length(lvls) >= 2) {
          active_covs <- c(active_covs, cov)
        }
      }
    }

    # Cap covariates: need at least 2 df remaining after covariates + disease
    # df available = n_donors - 1; disease takes 1; each covariate takes (levels-1)
    df_avail <- nrow(meta) - 1
    df_for_disease <- 1
    df_remaining <- df_avail - df_for_disease
    covs_to_use <- character(0)
    for (cov in active_covs) {
      cov_df <- length(unique(na.omit(meta[[cov]]))) - 1
      if (df_remaining >= cov_df + 2) {  # keep ≥2 residual df
        covs_to_use <- c(covs_to_use, cov)
        df_remaining <- df_remaining - cov_df
      } else {
        cat(sprintf("    Covariate '%s' dropped (insufficient df: %d left)\n", cov, df_remaining))
      }
    }

    if (length(covs_to_use) > 0) {
      design_str <- paste("~", paste(c(covs_to_use, "disease"), collapse = " + "))
    } else {
      design_str <- "~ disease"
    }
    design_formula <- as.formula(design_str)
    cat(sprintf("    Design: %s\n", design_str))

    # Convert covariates to factors
    for (cov in covs_to_use) {
      meta[[cov]] <- as.factor(meta[[cov]])
    }

    # Transpose: DESeq2 needs genes × donors
    counts_mat <- t(as.matrix(pb))
    mode(counts_mat) <- "integer"

    # Verify no negative values
    if (any(counts_mat < 0)) {
      cat("    ERROR: negative counts — skipping\n")
      next
    }

    cat(sprintf("    Running DESeq2 (%d donors, %d genes pre-filter)...\n",
                ncol(counts_mat), nrow(counts_mat)))

    # Determine contrast vector and coeff name
    # contrast = c("disease", case_label, ctrl_label) → case/ctrl
    contrast_vec <- c("disease", cfg$case_label, cfg$ctrl_label)

    # Run DESeq2 (to get coeff name, need to fit first)
    de_res <- tryCatch({
      dds <- DESeqDataSetFromMatrix(
        countData = counts_mat,
        colData   = meta,
        design    = design_formula
      )
      keep <- rowSums(counts(dds)) >= 10
      dds  <- dds[keep, ]
      dds  <- DESeq(dds, quiet = TRUE)

      coeff_name <- get_coeff_name(dds, cfg$case_label)

      # Fix: choose shrinkage type based on design covariates
      # apeglm Cauchy prior collapses (s≈0.002) when covariates are present,
      # over-shrinking ~90% of significant genes to log2FC≈0.
      # Use ashr for covariate designs; apeglm only for simple ~disease designs.
      shrink_type <- if (length(covs_to_use) > 0) "ashr" else "apeglm"
      cat(sprintf("    shrink_type: %s (coeff: %s)\n", shrink_type, coeff_name))

      res_raw    <- results(dds, contrast = contrast_vec, alpha = 0.05)
      res_shrunk <- lfcShrink(dds, coef = coeff_name, type = shrink_type, quiet = TRUE)

      df_out <- as.data.frame(res_shrunk)
      df_out$pval        <- res_raw$pvalue
      df_out$padj        <- res_raw$padj
      df_out$base_mean   <- res_raw$baseMean
      df_out$gene        <- rownames(df_out)
      df_out$shrink_type <- shrink_type
      df_out <- df_out[, c("gene", "log2FoldChange", "lfcSE", "pval", "padj",
                            "base_mean", "shrink_type")]
      colnames(df_out)[2:3] <- c("log2FC_shrunk", "lfcSE")

      # Flag: prior-dominated estimate (nearly-zero LFC despite non-trivial stats)
      df_out$lfcSE_source <- ifelse(abs(df_out$log2FC_shrunk) < 0.001,
                                    "prior_dominated", "data")

      # Flag: low-baseMean genes where padj can appear significant spuriously
      df_out$prefilter_warn <- df_out$base_mean < 10

      df_out
    }, error = function(e) {
      message(sprintf("    ERROR DESeq2 [%s|%s]: %s", ds_name, ct_safe, e$message))
      NULL
    })

    if (is.null(de_res)) next

    de_res$celltype      <- ct_safe
    de_res$contrast      <- cfg$contrast
    de_res$n_donors_case <- n_case
    de_res$n_donors_ctrl <- n_ctrl
    de_res$powered       <- TRUE
    de_res$skip_reason   <- NA_character_

    n_sig <- sum(!is.na(de_res$padj) & de_res$padj < 0.05)
    cat(sprintf("    Done: %d genes tested, %d significant (padj<0.05)\n",
                nrow(de_res), n_sig))

    # Check ACTB (housekeeping negative control)
    if ("ACTB" %in% de_res$gene) {
      actb_row <- de_res[de_res$gene == "ACTB", ]
      cat(sprintf("    ACTB: log2FC=%.3f padj=%s\n",
                  actb_row$log2FC_shrunk,
                  ifelse(is.na(actb_row$padj), "NA",
                         sprintf("%.4f", actb_row$padj))))
    }

    ds_results_list[[ct_safe]] <- de_res
  }

  # Combine all celltypes for this dataset
  if (length(ds_results_list) > 0) {
    ds_result <- bind_rows(ds_results_list)
    all_results[[ds_name]] <- ds_result

    # Write DE table
    out_path <- file.path(TABDIR, sprintf("02_pseudobulk_de_%s.tsv", ds_name))
    write_tsv(ds_result, out_path)
    cat(sprintf("\n  Wrote DE table: %s (%d rows)\n", out_path, nrow(ds_result)))

    # Print skipped celltypes summary
    skipped <- ds_result[!is.na(ds_result$skip_reason) & !is.na(ds_result$gene) == FALSE, ]
    # Actually filter for powered=FALSE rows
    unpowered <- ds_result[ds_result$powered == FALSE & !is.na(ds_result$powered), ]
    if (nrow(unpowered) > 0) {
      cat("  Unpowered / skipped celltypes:\n")
      skip_summ <- unique(unpowered[, c("celltype", "n_donors_case", "n_donors_ctrl", "skip_reason")])
      for (i in seq_len(nrow(skip_summ))) {
        cat(sprintf("    %s: case=%d ctrl=%d — %s\n",
                    skip_summ$celltype[i], skip_summ$n_donors_case[i],
                    skip_summ$n_donors_ctrl[i], skip_summ$skip_reason[i]))
      }
    }
  }
}

cat("\n\n=== All DE analyses complete ===\n")

# ── Summary of powered contrasts ─────────────────────────────────────────────
cat("\n--- Powered contrasts summary ---\n")
for (ds_name in names(all_results)) {
  df <- all_results[[ds_name]]
  powered_cts <- unique(df$celltype[df$powered == TRUE])
  cat(sprintf("[%s] powered celltypes: %s\n", ds_name, paste(powered_cts, collapse=", ")))
}

# ── Target gene report ────────────────────────────────────────────────────────
TARGET_GENES <- c("CD40", "CXCL13", "BAFF", "IFIT1", "IFIT3", "MX1", "ISG15",
                  "ACTB", "GAPDH", "B2M")

cat("\n--- Target gene results ---\n")
for (ds_name in names(all_results)) {
  df <- all_results[[ds_name]]
  df_pow <- df[df$powered == TRUE & !is.na(df$powered), ]
  cat(sprintf("\n[%s]:\n", ds_name))
  for (g in TARGET_GENES) {
    hits <- df_pow[!is.na(df_pow$gene) & df_pow$gene == g, ]
    if (nrow(hits) == 0) {
      cat(sprintf("  %s: not found in powered results\n", g))
    } else {
      for (i in seq_len(nrow(hits))) {
        cat(sprintf("  %s | %s: log2FC=%.3f padj=%s\n",
                    g, hits$celltype[i], hits$log2FC_shrunk[i],
                    ifelse(is.na(hits$padj[i]), "NA", sprintf("%.4g", hits$padj[i]))))
      }
    }
  }
}

# ── ACTB negative control check ───────────────────────────────────────────────
cat("\n--- ACTB negative control (powered contrasts) ---\n")
actb_sig_found <- FALSE
for (ds_name in names(all_results)) {
  df <- all_results[[ds_name]]
  df_pow <- df[df$powered == TRUE & !is.na(df$powered), ]
  actb_rows <- df_pow[!is.na(df_pow$gene) & df_pow$gene == "ACTB", ]
  if (nrow(actb_rows) > 0) {
    for (i in seq_len(nrow(actb_rows))) {
      padj_val <- actb_rows$padj[i]
      sig <- !is.na(padj_val) && padj_val < 0.05
      if (sig) actb_sig_found <- TRUE
      cat(sprintf("  [%s | %s] ACTB: log2FC=%.3f, padj=%s %s\n",
                  ds_name, actb_rows$celltype[i],
                  actb_rows$log2FC_shrunk[i],
                  ifelse(is.na(padj_val), "NA", sprintf("%.4g", padj_val)),
                  ifelse(sig, "*** SIGNIFICANT — CHECK! ***", "(not significant)")))
    }
  }
}
if (!actb_sig_found) {
  cat("  PASS: ACTB not significantly DE in any powered contrast\n")
}

# ── Volcano plots ─────────────────────────────────────────────────────────────
for (ds_name in names(all_results)) {
  df <- all_results[[ds_name]]
  df_pow <- df[df$powered == TRUE & !is.na(df$powered), ]
  if (nrow(df_pow) == 0) next

  df_pow <- df_pow[!is.na(df_pow$pval) & !is.na(df_pow$log2FC_shrunk), ]
  df_pow$neg_log10_padj <- -log10(pmax(df_pow$padj, 1e-300))
  df_pow$sig_class <- ifelse(!is.na(df_pow$padj) & df_pow$padj < 0.05 &
                               abs(df_pow$log2FC_shrunk) > 0.5,
                             "Significant", "Not significant")

  # Label target genes
  label_genes <- intersect(TARGET_GENES, df_pow$gene[!is.na(df_pow$padj) & df_pow$padj < 0.2])
  df_pow$label <- ifelse(df_pow$gene %in% label_genes, df_pow$gene, "")

  contrast_title <- unique(df_pow$contrast)[1]
  p <- ggplot(df_pow, aes(x = log2FC_shrunk, y = neg_log10_padj,
                           color = sig_class)) +
    geom_point(size = 0.5, alpha = 0.4) +
    scale_color_manual(values = c("Significant" = "#d62728",
                                   "Not significant" = "#aec7e8")) +
    facet_wrap(~celltype, scales = "free_y") +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", alpha = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", alpha = 0.4) +
    labs(
      title   = sprintf("%s | %s", ds_name, contrast_title),
      x       = "shrunk log2FC (apeglm or ashr depending on design)",
      y       = "-log10(padj)",
      caption = paste("Powered celltypes only; gates: ≥3 donors/group, ≥20 cells/donor")
    ) +
    theme_bw(base_size = 9) +
    theme(legend.position = "bottom", strip.text = element_text(size = 7))

  # Add gene labels if ggrepel available
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(
      data = df_pow[df_pow$label != "", ],
      aes(label = label), size = 2.5, max.overlaps = 20
    )
  }

  vol_path <- file.path(FIGDIR, sprintf("02_volcano_%s.pdf", ds_name))
  ggsave(vol_path, p, width = 14, height = 10)
  cat(sprintf("Volcano saved: %s\n", vol_path))
}

cat("\n=== 02_pseudobulk_de.R DONE ===\n")
