#!/usr/bin/env Rscript
# L3-3: Pathway enrichment + IFN cell-state scoring
# Outputs:
#   cellmech/results/layer3/tables/03_gsea_<dataset>.tsv
#   cellmech/results/layer3/tables/03_progeny_<dataset>.tsv
#   cellmech/results/layer3/tables/03_ifn_score.tsv
#   cellmech/results/layer3/figures/03_pathway_heatmap.pdf
#
# Ranking: sign(log2FC_shrunk) * -log10(pval), powered rows only
# FDR families: GSEA, PROGENy, IFN are each independent families
# IFN contrasts: donor-level Wilcoxon on per-donor mean module scores

suppressMessages({
  library(fgsea)
  library(msigdbr)
  library(progeny)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

BASE   <- "/mnt/data3t/ss综合征/cellmech"
TABLES <- file.path(BASE, "results/layer3/tables")
FIGS   <- file.path(BASE, "results/layer3/figures")
OBJS   <- file.path(BASE, "results/layer3/objects")
PB_DIR <- file.path(BASE, "results/layer3/pseudobulk")

dir.create(FIGS,   showWarnings = FALSE, recursive = TRUE)
dir.create(TABLES, showWarnings = FALSE, recursive = TRUE)

DATASETS <- c("zen20588865", "cngb10884425", "cxg_gzmk")
set.seed(42)

# ─────────────────────────────────────────────
# 0.  Type-I IFN curated ISG list (HALLMARK + canonical ISG56 set)
# ─────────────────────────────────────────────
ISG_LIST <- c(
  # IFIT family
  "IFIT1","IFIT2","IFIT3","IFIT1B",
  # MX family
  "MX1","MX2",
  # OAS family
  "OAS1","OAS2","OAS3","OASL",
  # IFI family
  "IFI6","IFI16","IFI27","IFI35","IFI44","IFI44L",
  # STAT signaling
  "STAT1","STAT2","IRF7","IRF9",
  # ISG15 / ubiquitin pathway
  "ISG15","ISG20",
  # RSAD2 / viperin
  "RSAD2",
  # BST2 / tetherin
  "BST2",
  # IFITM family
  "IFITM1","IFITM2","IFITM3",
  # HERC5/6
  "HERC5","HERC6",
  # CXCL10, CXCL9
  "CXCL10","CXCL9",
  # DDX58 (RIG-I)
  "DDX58",
  # TRIM family
  "TRIM22","TRIM25",
  # SAMD9/9L
  "SAMD9","SAMD9L",
  # XAF1
  "XAF1",
  # PARP9/14
  "PARP9","PARP14",
  # USP18
  "USP18",
  # ADAR
  "ADAR",
  # SP100
  "SP100",
  # EIF2AK2 (PKR)
  "EIF2AK2",
  # LGALS3BP
  "LGALS3BP"
)
ISG_LIST <- unique(ISG_LIST)
cat(sprintf("[ISG list] %d curated ISGs\n", length(ISG_LIST)))

# ─────────────────────────────────────────────
# 1.  Build gene sets: Hallmark + GO-BP
# ─────────────────────────────────────────────
cat("Building MSigDB gene sets (Hallmark + GO-BP) ...\n")
h_sets   <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  split(.$gs_name) %>%
  lapply(function(x) unique(x$gene_symbol))
gobp_sets <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP") %>%
  split(.$gs_name) %>%
  lapply(function(x) unique(x$gene_symbol))

gene_sets <- c(h_sets, gobp_sets)
cat(sprintf("  Total gene sets: %d (Hallmark: %d, GO-BP: %d)\n",
            length(gene_sets), length(h_sets), length(gobp_sets)))

# ─────────────────────────────────────────────
# 2.  GSEA per dataset
# ─────────────────────────────────────────────
run_gsea_dataset <- function(dataset) {
  de_file <- file.path(TABLES, paste0("02_pseudobulk_de_", dataset, ".tsv"))
  cat(sprintf("\n[GSEA] %s\n", dataset))
  de <- read.delim(de_file, stringsAsFactors = FALSE)

  # Keep powered rows only; exclude rows with NA pval
  de <- de[de$powered == TRUE & !is.na(de$pval) & !is.na(de$log2FC_shrunk), ]
  cat(sprintf("  Powered rows: %d\n", nrow(de)))

  contrasts <- unique(de$contrast)
  celltypes <- unique(de$celltype)

  results <- list()
  for (ct in celltypes) {
    for (ctr in contrasts) {
      sub <- de[de$celltype == ct & de$contrast == ctr, ]
      if (nrow(sub) < 10) next

      # Ranking: sign(log2FC_shrunk) * -log10(pval)
      # Guard against pval == 0 (floor at machine epsilon)
      pval_safe <- pmax(sub$pval, .Machine$double.eps)
      stat <- sign(sub$log2FC_shrunk) * (-log10(pval_safe))
      names(stat) <- sub$gene

      # Remove NaN / Inf (shouldn't happen after guard above, but be safe)
      stat <- stat[is.finite(stat)]
      if (length(stat) < 10) next
      stat <- sort(stat, decreasing = TRUE)

      tryCatch({
        res <- fgsea(
          pathways   = gene_sets,
          stats      = stat,
          minSize    = 10,
          maxSize    = 500,
          eps        = 1e-10,
          nPermSimple = 1000
        )
        res$celltype  <- ct
        res$contrast  <- ctr
        res$dataset   <- dataset
        res$n_donors_case <- sub$n_donors_case[1]
        res$n_donors_ctrl <- sub$n_donors_ctrl[1]
        results[[paste(ct, ctr, sep = ":")]] <- res
      }, error = function(e) {
        cat(sprintf("  WARN fgsea failed for %s / %s: %s\n", ct, ctr, conditionMessage(e)))
      })
    }
  }

  if (length(results) == 0) {
    cat("  No GSEA results produced!\n")
    return(NULL)
  }

  all_res <- bind_rows(lapply(results, function(r) {
    as.data.frame(r)[, c("pathway","pval","padj","ES","NES","size",
                          "celltype","contrast","dataset",
                          "n_donors_case","n_donors_ctrl")]
  }))

  # FDR correction across all rows in this dataset (one family)
  all_res$padj_family <- p.adjust(all_res$pval, method = "BH")

  # Inference label
  all_res$inference <- ifelse(
    !is.na(all_res$padj_family) & all_res$padj_family < 0.05,
    "confirmatory", "descriptive"
  )

  # Ensure HALLMARK_INTERFERON_ALPHA_RESPONSE is present (completeness)
  ifn_rows <- all_res[grepl("HALLMARK_INTERFERON_ALPHA_RESPONSE", all_res$pathway), ]
  cat(sprintf("  HALLMARK_INTERFERON_ALPHA_RESPONSE rows: %d\n", nrow(ifn_rows)))
  if (nrow(ifn_rows) > 0) {
    cat(sprintf("  IFN-alpha NES range: %.2f to %.2f\n",
                min(ifn_rows$NES, na.rm = TRUE),
                max(ifn_rows$NES, na.rm = TRUE)))
  }

  # TLS / GC programs
  tls_terms <- c("HALLMARK_COMPLEMENT","GOBP_B_CELL_ACTIVATION",
                 "GOBP_GERMINAL_CENTER_B_CELL_DIFFERENTIATION",
                 "GOBP_LYMPHOCYTE_CHEMOTAXIS",
                 "HALLMARK_IL6_JAK_STAT3_SIGNALING",
                 "GOBP_T_HELPER_17_TYPE_IMMUNE_RESPONSE",
                 "GOBP_FOLLICULAR_HELPER_T_CELL_DIFFERENTIATION")
  tls_rows <- all_res[all_res$pathway %in% tls_terms, ]
  if (nrow(tls_rows) > 0) {
    cat("  TLS/GC relevant pathways found:\n")
    print(tls_rows[, c("pathway","celltype","NES","padj_family","inference")], row.names = FALSE)
  }

  out_file <- file.path(TABLES, paste0("03_gsea_", dataset, ".tsv"))
  write.table(all_res, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("  Wrote %s (%d rows)\n", basename(out_file), nrow(all_res)))
  return(all_res)
}

gsea_results <- list()
for (ds in DATASETS) {
  gsea_results[[ds]] <- run_gsea_dataset(ds)
}

# ─────────────────────────────────────────────
# 3.  PROGENy per dataset (donor × celltype pseudobulk)
# ─────────────────────────────────────────────
run_progeny_dataset <- function(dataset) {
  pb_path <- file.path(PB_DIR, dataset)
  donor_meta <- read.delim(file.path(pb_path, "donor_meta.tsv"), stringsAsFactors = FALSE)
  cell_counts <- read.delim(file.path(pb_path, "cell_counts.tsv"), stringsAsFactors = FALSE,
                             row.names = 1)
  cat(sprintf("\n[PROGENy] %s | donors: %d\n", dataset, nrow(donor_meta)))

  ct_dirs <- list.dirs(pb_path, full.names = FALSE, recursive = FALSE)
  ct_dirs <- ct_dirs[ct_dirs != ""]  # exclude empty

  progeny_all <- list()
  for (ct in ct_dirs) {
    counts_file <- file.path(pb_path, ct, "counts.tsv")
    if (!file.exists(counts_file)) next
    mat <- read.delim(counts_file, row.names = 1, check.names = FALSE)

    # mat: donors × genes -> need genes × donors for progeny
    if (nrow(mat) < 2 || ncol(mat) < 50) {
      cat(sprintf("  Skipping %s (too few donors or genes)\n", ct))
      next
    }

    # Filter to donors in donor_meta
    donors_ok <- rownames(mat) %in% donor_meta$donor_id
    mat <- mat[donors_ok, , drop = FALSE]
    if (nrow(mat) < 2) next

    # Log-normalize (PROGENy expects normalized expression, genes in rows)
    # Pseudobulk counts: CPM normalize + log1p per column (gene)
    libsizes <- rowSums(mat)
    mat_cpm  <- sweep(mat, 1, libsizes / 1e6, "/")
    mat_log  <- log1p(mat_cpm)

    # genes × samples for progeny
    expr_mat <- t(as.matrix(mat_log))

    tryCatch({
      scores <- progeny(
        expr       = expr_mat,
        scale      = TRUE,
        organism   = "Human",
        top        = 100,
        perm       = 1,
        verbose    = FALSE,
        z_scores   = FALSE
      )
      # scores: samples × pathways
      df <- as.data.frame(scores)
      df$donor_id <- rownames(scores)
      df$celltype <- ct
      df$dataset  <- dataset
      df <- merge(df, donor_meta[, c("donor_id","disease")], by = "donor_id", all.x = TRUE)
      progeny_all[[ct]] <- df
    }, error = function(e) {
      cat(sprintf("  WARN PROGENy failed for %s / %s: %s\n", dataset, ct, conditionMessage(e)))
    })
  }

  if (length(progeny_all) == 0) {
    cat("  No PROGENy results!\n")
    return(NULL)
  }

  all_prog <- bind_rows(progeny_all)

  # Pivot to long
  pathway_cols <- setdiff(names(all_prog),
                          c("donor_id","celltype","dataset","disease"))
  prog_long <- all_prog %>%
    pivot_longer(cols = all_of(pathway_cols),
                 names_to = "pathway", values_to = "activity")

  # Compute per-(celltype, pathway, contrast) summary: Wilcoxon if >= 3/group
  disease_groups <- unique(donor_meta$disease)

  if (length(disease_groups) == 2) {
    grp1 <- disease_groups[1]
    grp2 <- disease_groups[2]
    contrast_label <- paste0(gsub(" ", "_", grp1), "_vs_", gsub(" ", "_", grp2))
    # Determine which is 'case'
    if ("SS" %in% disease_groups) {
      case_grp <- "SS"
      ctrl_grp <- setdiff(disease_groups, "SS")
    } else {
      case_grp <- grp1; ctrl_grp <- grp2
    }

    prog_stats <- prog_long %>%
      group_by(celltype, pathway) %>%
      summarise(
        contrast      = paste0(case_grp, "_vs_", ctrl_grp),
        n_donors_case = sum(disease == case_grp),
        n_donors_ctrl = sum(disease == ctrl_grp),
        mean_case     = mean(activity[disease == case_grp], na.rm = TRUE),
        mean_ctrl     = mean(activity[disease == ctrl_grp], na.rm = TRUE),
        pval          = if (sum(disease == case_grp) >= 3 & sum(disease == ctrl_grp) >= 3)
                          tryCatch(wilcox.test(
                            activity[disease == case_grp],
                            activity[disease == ctrl_grp])$p.value, error = function(e) NA)
                        else NA,
        inference     = if (sum(disease == case_grp) >= 3 & sum(disease == ctrl_grp) >= 3)
                          "confirmatory" else "descriptive",
        .groups = "drop"
      )
    prog_stats$padj      <- p.adjust(prog_stats$pval, method = "BH")
    prog_stats$dataset   <- dataset
  } else {
    # zen has only SS vs Sicca already handled; fall through
    prog_stats <- prog_long %>%
      group_by(celltype, pathway) %>%
      summarise(
        contrast      = paste(unique(disease), collapse = "_vs_"),
        n_donors_case = n(),
        n_donors_ctrl = NA_integer_,
        mean_case     = mean(activity[disease == "SS"], na.rm = TRUE),
        mean_ctrl     = mean(activity[!disease %in% "SS"], na.rm = TRUE),
        pval          = NA_real_,
        padj          = NA_real_,
        inference     = "descriptive",
        dataset       = dataset,
        .groups = "drop"
      )
  }

  out_file <- file.path(TABLES, paste0("03_progeny_", dataset, ".tsv"))
  write.table(prog_stats, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("  Wrote %s (%d rows)\n", basename(out_file), nrow(prog_stats)))
  return(list(long = prog_long, stats = prog_stats))
}

progeny_results <- list()
for (ds in DATASETS) {
  progeny_results[[ds]] <- run_progeny_dataset(ds)
}

# ─────────────────────────────────────────────
# 4.  Type-I IFN module score: read precomputed donor means → Wilcoxon
#     (per-cell scoring done by 03a_ifn_module_score.py)
# ─────────────────────────────────────────────
cat("\n[IFN] Reading precomputed IFN donor means ...\n")
ifn_donor_file <- file.path(TABLES, "03_ifn_donor_means.tsv")
if (!file.exists(ifn_donor_file)) {
  stop(paste("IFN donor means file not found:", ifn_donor_file,
             "\nRun: python3 cellmech/scripts/layer3/03a_ifn_module_score.py"))
}
ifn_combined <- read.delim(ifn_donor_file, stringsAsFactors = FALSE)
cat(sprintf("[IFN] Total donor-celltype rows: %d\n", nrow(ifn_combined)))

# Test SS vs Control (and SS vs Sicca for zen)
run_ifn_wilcox <- function(df_sub, case_grp, ctrl_grp, contrast_label, dataset_name) {
  celltypes <- unique(df_sub$celltype)
  results   <- list()
  for (ct in celltypes) {
    sub <- df_sub[df_sub$celltype == ct, ]
    case_vals <- sub$IFN_score_mean[sub$disease == case_grp]
    ctrl_vals <- sub$IFN_score_mean[sub$disease == ctrl_grp]
    n_case <- length(case_vals)
    n_ctrl <- length(ctrl_vals)

    if (n_case >= 3 & n_ctrl >= 3) {
      wt <- tryCatch(wilcox.test(case_vals, ctrl_vals, exact = FALSE),
                     error = function(e) list(p.value = NA))
      pval <- wt$p.value
      inf  <- "confirmatory"
    } else {
      pval <- NA
      inf  <- "descriptive"
    }
    results[[ct]] <- data.frame(
      dataset        = dataset_name,
      contrast       = contrast_label,
      celltype       = ct,
      n_donors_case  = n_case,
      n_donors_ctrl  = n_ctrl,
      mean_IFN_case  = mean(case_vals, na.rm = TRUE),
      mean_IFN_ctrl  = mean(ctrl_vals, na.rm = TRUE),
      pval           = pval,
      inference      = inf,
      stringsAsFactors = FALSE
    )
  }
  bind_rows(results)
}

ifn_tests <- list()

# -- SS vs Control (cngb, cxg)
for (ds in c("cngb10884425", "cxg_gzmk")) {
  df <- ifn_combined[ifn_combined$dataset == ds, ]
  if (nrow(df) == 0) next
  df_sub <- df[df$disease %in% c("SS", "Control"), ]
  ifn_tests[[paste0(ds, "_SSvsControl")]] <- run_ifn_wilcox(
    df_sub, "SS", "Control", "SS_vs_Control", ds)
}

# -- SS vs Sicca (zen)
{
  df <- ifn_combined[ifn_combined$dataset == "zen20588865", ]
  df_sub <- df[df$disease %in% c("SS", "Sicca"), ]
  ifn_tests[["zen_SSvsSicca"]] <- run_ifn_wilcox(
    df_sub, "SS", "Sicca", "SS_vs_Sicca", "zen20588865")

  # -- SSA+ vs CENT+ (zen only, donor-level on disease_original)
  # SSA+ = pSS(SSA) + pSS(SSA/CENT); CENT+ = pSS(CENT) + pSS(SSA/CENT)
  # Brief specifies SSA+ vs CENT+: pSS(SSA) vs pSS(CENT) excluding mixed
  df_ssa  <- df[df$disease_original == "pSS(SSA)",  ]
  df_cent <- df[df$disease_original == "pSS(CENT)", ]
  df_scomb <- rbind(
    transform(df_ssa,  ssa_cent = "SSA"),
    transform(df_cent, ssa_cent = "CENT")
  )

  celltypes <- unique(df_scomb$celltype)
  ssa_cent_tests <- list()
  for (ct in celltypes) {
    sub <- df_scomb[df_scomb$celltype == ct, ]
    ssa_vals  <- sub$IFN_score_mean[sub$ssa_cent == "SSA"]
    cent_vals <- sub$IFN_score_mean[sub$ssa_cent == "CENT"]
    n_ssa  <- length(ssa_vals)
    n_cent <- length(cent_vals)
    if (n_ssa >= 3 & n_cent >= 3) {
      wt   <- tryCatch(wilcox.test(ssa_vals, cent_vals, exact = FALSE),
                       error = function(e) list(p.value = NA))
      pval <- wt$p.value
      inf  <- "confirmatory"
    } else {
      pval <- NA
      inf  <- "descriptive"
    }
    ssa_cent_tests[[ct]] <- data.frame(
      dataset       = "zen20588865",
      contrast      = "SSApos_vs_CENTpos",
      celltype      = ct,
      n_donors_case = n_ssa,   # SSA+
      n_donors_ctrl = n_cent,  # CENT+
      mean_IFN_case = mean(ssa_vals,  na.rm = TRUE),
      mean_IFN_ctrl = mean(cent_vals, na.rm = TRUE),
      pval          = pval,
      inference     = inf,
      stringsAsFactors = FALSE
    )
  }
  ifn_tests[["zen_SSAposvsCENTpos"]] <- bind_rows(ssa_cent_tests)
}

# Combine IFN tests; FDR within each contrast family separately
ifn_all <- bind_rows(ifn_tests)
# Per-contrast BH correction
ifn_all <- ifn_all %>%
  group_by(contrast) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  ungroup()

# Verification: assert n_donors not cell counts
stopifnot("n_donors_case must be <= 50 (donor-level, not cell-count)" =
            max(ifn_all$n_donors_case, na.rm = TRUE) <= 50)
cat(sprintf("[IFN] Verification PASSED: max n_donors_case = %d (donor-level)\n",
            max(ifn_all$n_donors_case, na.rm = TRUE)))

out_file <- file.path(TABLES, "03_ifn_score.tsv")
write.table(ifn_all, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("[IFN] Wrote %s (%d rows)\n", basename(out_file), nrow(ifn_all)))
cat("[IFN] Summary:\n")
print(ifn_all[, c("dataset","contrast","celltype","n_donors_case","n_donors_ctrl",
                   "mean_IFN_case","mean_IFN_ctrl","pval","padj","inference")])

# ─────────────────────────────────────────────
# 5.  Heatmap: top Hallmark pathways across celltypes × datasets
# ─────────────────────────────────────────────
cat("\n[Plot] Generating pathway heatmap ...\n")

# Pull NES for Hallmark pathways, top 30 by mean |NES| across all comparisons
hallmark_rows <- list()
for (ds in DATASETS) {
  gr <- gsea_results[[ds]]
  if (is.null(gr)) next
  hr <- gr[grepl("^HALLMARK_", gr$pathway), ]
  hallmark_rows[[ds]] <- hr
}
hallmark_all <- bind_rows(hallmark_rows)

if (nrow(hallmark_all) > 0) {
  # Select top 30 Hallmark pathways by max absolute NES across all rows
  top_paths <- hallmark_all %>%
    group_by(pathway) %>%
    summarise(max_abs_NES = max(abs(NES), na.rm = TRUE)) %>%
    arrange(desc(max_abs_NES)) %>%
    slice_head(n = 30) %>%
    pull(pathway)

  plot_df <- hallmark_all %>%
    filter(pathway %in% top_paths) %>%
    mutate(
      label       = paste0(dataset, "\n", celltype),
      path_short  = gsub("^HALLMARK_", "", pathway)
    )

  # Ensure IFN pathways are included
  ifn_paths <- hallmark_all$pathway[grepl("INTERFERON", hallmark_all$pathway)]
  if (length(ifn_paths) > 0 && !all(ifn_paths %in% top_paths)) {
    extra <- setdiff(unique(ifn_paths), top_paths)
    plot_df2 <- hallmark_all %>%
      filter(pathway %in% c(top_paths, extra)) %>%
      mutate(
        label      = paste0(dataset, "\n", celltype),
        path_short = gsub("^HALLMARK_", "", pathway)
      )
  } else {
    plot_df2 <- plot_df
  }

  p <- ggplot(plot_df2, aes(x = label, y = path_short, fill = NES)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick",
                         midpoint = 0, limits = c(-3, 3), oob = scales::squish,
                         name = "NES") +
    theme_minimal(base_size = 8) +
    theme(
      axis.text.x = element_text(angle = 60, hjust = 1, size = 6),
      axis.text.y = element_text(size = 6),
      panel.grid  = element_blank()
    ) +
    labs(title = "Hallmark pathway NES (GSEA, powered celltypes)",
         x = "Dataset × Celltype", y = "Hallmark pathway")

  pdf(file.path(FIGS, "03_pathway_heatmap.pdf"), width = 16, height = 10)
  print(p)
  dev.off()
  cat("[Plot] Wrote 03_pathway_heatmap.pdf\n")
} else {
  cat("[Plot] No Hallmark rows to plot\n")
}

# ─────────────────────────────────────────────
# 6.  Verification summary
# ─────────────────────────────────────────────
cat("\n======= VERIFICATION =======\n")

for (ds in DATASETS) {
  f <- file.path(TABLES, paste0("03_gsea_", ds, ".tsv"))
  cat(sprintf("GSEA %s: %s | rows: %s\n", ds,
              if (file.exists(f)) "EXISTS" else "MISSING",
              if (file.exists(f)) nrow(read.delim(f)) else "NA"))
  fp <- file.path(TABLES, paste0("03_progeny_", ds, ".tsv"))
  cat(sprintf("PROGENy %s: %s | rows: %s\n", ds,
              if (file.exists(fp)) "EXISTS" else "MISSING",
              if (file.exists(fp)) nrow(read.delim(fp)) else "NA"))
}

f_ifn <- file.path(TABLES, "03_ifn_score.tsv")
cat(sprintf("IFN score: %s | rows: %s\n",
            if (file.exists(f_ifn)) "EXISTS" else "MISSING",
            if (file.exists(f_ifn)) nrow(read.delim(f_ifn)) else "NA"))

# Check HALLMARK_INTERFERON_ALPHA_RESPONSE completeness
for (ds in DATASETS) {
  f <- file.path(TABLES, paste0("03_gsea_", ds, ".tsv"))
  if (!file.exists(f)) next
  g <- read.delim(f)
  n_ifn <- sum(grepl("HALLMARK_INTERFERON_ALPHA_RESPONSE", g$pathway))
  cat(sprintf("HALLMARK_INTERFERON_ALPHA_RESPONSE in %s: %d rows\n", ds, n_ifn))
}

# Check n_donors in IFN output
ifn_check <- read.delim(f_ifn)
stopifnot("n_donors_case column must exist" = "n_donors_case" %in% names(ifn_check))
stopifnot("n_donors_ctrl column must exist" = "n_donors_ctrl" %in% names(ifn_check))
cat(sprintf("IFN n_donors_case range: %d - %d (donor-level confirmed)\n",
            min(ifn_check$n_donors_case, na.rm = TRUE),
            max(ifn_check$n_donors_case, na.rm = TRUE)))

# GSEA present for immune celltypes
immune_cts <- c("B","CD4_T","CD8_T","T","Plasma","Myeloid","NK")
for (ds in DATASETS) {
  f <- file.path(TABLES, paste0("03_gsea_", ds, ".tsv"))
  if (!file.exists(f)) next
  g <- read.delim(f)
  im_present <- intersect(immune_cts, unique(g$celltype))
  cat(sprintf("GSEA immune celltypes in %s: %s\n", ds, paste(im_present, collapse = ", ")))
}

cat("\n======= DONE =======\n")
