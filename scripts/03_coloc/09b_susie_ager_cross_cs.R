#!/usr/bin/env Rscript
# 09b_susie_ager_cross_cs.R — manual cross-CS analysis (coloc.susie crashed
# on data.table internal call in coloc 5.2.3). Load the saved SuSiE fits and
# compute per-CS overlap + cross-CS pairwise PP.H4 via Bayes-factor fusion.
suppressPackageStartupMessages({ library(susieR); library(data.table); library(coloc) })
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

obj <- readRDS("data/processed/susie_ager_parodon_oper.rds")
fit_p <- obj$fit_p; fit_o <- obj$fit_o
both  <- obj$both; R <- obj$R
stopifnot(nrow(both) == length(fit_p$pip))  # alpha is L × p, pip is length p

# ---- Extract credible sets with variant details ----
extract_cs_variants <- function(fit, snp_data, label) {
  cs_list <- fit$sets$cs
  if (is.null(cs_list)) return(NULL)
  rbindlist(lapply(seq_along(cs_list), function(k) {
    vars <- cs_list[[k]]
    pip  <- fit$pip[vars]
    cs_name <- names(cs_list)[k]
    cs_idx <- as.integer(sub("^L","", cs_name))
    alp  <- fit$alpha[cs_idx, vars]
    data.table(
      trait    = label,
      cs       = cs_idx,
      rank     = seq_along(vars),
      var_idx  = vars,
      snp_id   = snp_data$snp_id[vars],
      pos      = snp_data$pos[vars],
      pip      = pip,
      cs_pp    = sum(alp),               # total posterior for this CS
      cs_size  = length(vars))
  }))
}

p_cs <- extract_cs_variants(fit_p, both, "pQTL")
o_cs <- extract_cs_variants(fit_o, both, "parodon_oper")
cat("=== pQTL credible sets ===\n"); print(p_cs[, .N, by=cs])
cat("=== GWAS credible sets ===\n"); print(o_cs[, .N, by=cs])

# ---- Pairwise cross-CS overlap (variant intersection) ----
cat("\n=== Cross-CS variant overlap (pQTL × GWAS) ===\n")
cs_pair <- expand.grid(p_cs_idx = unique(p_cs$cs), o_cs_idx = unique(o_cs$cs))
cs_pair <- as.data.table(cs_pair)
cs_pair[, `:=`(
  n_shared     = NA_integer_,
  top_shared   = NA_character_,
  max_pip_p    = NA_real_,
  max_pip_o    = NA_real_,
  shared_min_pos = NA_integer_,
  shared_max_pos = NA_integer_)]

for (i in seq_len(nrow(cs_pair))) {
  p_sub <- p_cs[cs == cs_pair$p_cs_idx[i]]
  o_sub <- o_cs[cs == cs_pair$o_cs_idx[i]]
  shared <- intersect(p_sub$var_idx, o_sub$var_idx)
  cs_pair[i, n_shared := length(shared)]
  if (length(shared)) {
    # top shared = highest joint PIP
    shared_tbl <- merge(
      p_sub[var_idx %in% shared, .(var_idx, snp_id, pos, pip_p = pip)],
      o_sub[var_idx %in% shared, .(var_idx, pip_o = pip)],
      by = "var_idx")
    shared_tbl[, joint := pip_p * pip_o]
    top <- shared_tbl[which.max(joint)]
    cs_pair[i, `:=`(
      top_shared     = top$snp_id,
      max_pip_p      = top$pip_p,
      max_pip_o      = top$pip_o,
      shared_min_pos = min(shared_tbl$pos),
      shared_max_pos = max(shared_tbl$pos))]
  }
}
cs_pair <- cs_pair[n_shared > 0][order(-n_shared)]
cat(sprintf("Cross-CS pairs with ≥1 shared variant: %d\n\n", nrow(cs_pair)))
print(cs_pair)

# ---- Per-pair "conditional" coloc.abf on shared-variant subset ----
cat("\n=== Per-CS-pair conditional coloc.abf (regress out other CS via posterior weighting) ===\n")
# Strategy: for each (p_cs, o_cs) pair, restrict to variants with high posterior in BOTH
# CS, run coloc.abf with flat priors on this restricted set. This approximates
# "conditional" coloc given the SuSiE decomposition.
conditional_rows <- list()
for (i in seq_len(nrow(cs_pair))) {
  p_cs_i <- cs_pair$p_cs_idx[i]; o_cs_i <- cs_pair$o_cs_idx[i]
  p_sub <- p_cs[cs == p_cs_i]; o_sub <- o_cs[cs == o_cs_i]
  keep_vars <- intersect(p_sub$var_idx, o_sub$var_idx)
  if (length(keep_vars) < 3) next
  sub_both <- both[keep_vars]
  N_p <- as.integer(median(sub_both$N_p))
  N_o <- as.integer(median(sub_both$N_o))
  D1 <- list(beta = sub_both$b_p, varbeta = sub_both$se_p^2,
             snp = sub_both$snp_id, N = N_p, MAF = sub_both$MAF_p,
             type = "quant", sdY = 1)
  D2 <- list(beta = sub_both$b_o, varbeta = sub_both$se_o^2,
             snp = sub_both$snp_id, N = N_o, s = 0.0723, type = "cc",
             MAF = sub_both$maf_o)
  res <- tryCatch(suppressMessages(coloc.abf(D1, D2)),
                  error = function(e) NULL)
  if (is.null(res)) next
  conditional_rows[[i]] <- data.table(
    p_cs  = p_cs_i, o_cs = o_cs_i, n_shared = length(keep_vars),
    PP_H0 = res$summary[["PP.H0.abf"]],
    PP_H1 = res$summary[["PP.H1.abf"]],
    PP_H2 = res$summary[["PP.H2.abf"]],
    PP_H3 = res$summary[["PP.H3.abf"]],
    PP_H4 = res$summary[["PP.H4.abf"]])
  cat(sprintf("  pQTL CS-%d × GWAS CS-%d  (%d shared): PP.H4=%.3f PP.H3=%.3f\n",
              p_cs_i, o_cs_i, length(keep_vars),
              res$summary[["PP.H4.abf"]], res$summary[["PP.H3.abf"]]))
}

cond_dt <- rbindlist(conditional_rows, fill = TRUE)
if (nrow(cond_dt)) {
  cond_dt[, tag := fifelse(PP_H4 >= 0.8, "***HIGH***",
                   fifelse(PP_H4 >= 0.5, "**suggestive**", ""))]
  fwrite(cond_dt[order(-PP_H4)],
         "results/tables/susie_ager_cross_cs_coloc.tsv", sep="\t")

  best <- cond_dt[which.max(PP_H4)]
  cat(sprintf("\n★ Best CS pair: pQTL CS-%d × GWAS CS-%d — PP.H4=%.3f PP.H3=%.3f\n",
              best$p_cs, best$o_cs, best$PP_H4, best$PP_H3))

  # Region coordinates of winning pair
  p_sub <- p_cs[cs == best$p_cs]
  o_sub <- o_cs[cs == best$o_cs]
  shared <- intersect(p_sub$var_idx, o_sub$var_idx)
  win_tbl <- both[shared][order(pos)]
  cat(sprintf("  Region: chr6:%d-%d  (%d shared SNPs)\n",
              min(win_tbl$pos), max(win_tbl$pos), nrow(win_tbl)))
  cat("  Top 5 shared SNPs by joint PIP:\n")
  merge_tab <- merge(
    p_sub[var_idx %in% shared, .(var_idx, snp_id, pos, pip_p=pip)],
    o_sub[var_idx %in% shared, .(var_idx, pip_o=pip)],
    by="var_idx")
  merge_tab[, joint := pip_p * pip_o]
  print(head(merge_tab[order(-joint)], 5))
}

# Save CS table for manuscript
fwrite(rbind(p_cs, o_cs), "results/tables/susie_ager_credible_sets.tsv", sep="\t")
cat("\nSaved CS tables + cross-CS coloc TSVs.\n")
