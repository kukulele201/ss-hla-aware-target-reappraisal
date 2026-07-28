#!/usr/bin/env Rscript
# 10f_mr_anchored_concordance.R — MR-anchored CCC concordance.
# For each L-R edge (sender→receiver), sign(CCC perio − normal) vs
# sign(Stage A pQTL MR β on strongest endpoint).
# Both positive → both support risk-increasing effect → concordant Tier-1 anchor.

suppressPackageStartupMessages({ library(data.table) })
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

TAB <- "results/tables"

# ---------- 1. pick strongest MR endpoint per ligand from 3-endpoint table ----------
mr3 <- fread(file.path(TAB, "mr_pqtl_3endpoint_concordance.tsv"))
for (g in c("FGF2","CXCL8")) {
  row <- mr3[gene == g]
  if (nrow(row))  {
    cat(sprintf("\n--- %s MR across 3 endpoints ---\n", g))
    print(row[, .(gene, n_iv_pri, b_pri, p_pri, OR_pri,
                       n_iv_sen, b_sen, p_sen, OR_sen,
                       n_iv_hard, b_hard, p_hard, OR_hard, dir_3way, tier)])
  }
}

pick_strongest <- function(row) {
  opts <- list(
    list(ep="primary",       b=row$b_pri,  p=row$p_pri,  or=row$OR_pri,  n=row$n_iv_pri),
    list(ep="sensitivity",   b=row$b_sen,  p=row$p_sen,  or=row$OR_sen,  n=row$n_iv_sen),
    list(ep="hard_endpoint", b=row$b_hard, p=row$p_hard, or=row$OR_hard, n=row$n_iv_hard))
  opts <- Filter(function(o) !is.na(o$b) && !is.na(o$p), opts)
  if (!length(opts)) return(NULL)
  opts[[which.min(sapply(opts, function(o) o$p))]]
}

lig <- c("FGF2","CXCL8")
ligand_mr <- rbindlist(lapply(lig, function(g) {
  row <- mr3[gene == g]
  if (!nrow(row)) return(data.table(
    ligand=g, mr_endpoint=NA_character_, mr_beta=NA_real_,
    mr_or=NA_real_, mr_pval=NA_real_, mr_n_iv=NA_integer_, mr_beta_sign=NA_integer_))
  st <- pick_strongest(row)
  data.table(ligand = g, mr_endpoint = st$ep,
             mr_beta = st$b, mr_or = st$or, mr_pval = st$p,
             mr_n_iv = st$n,
             mr_beta_sign = sign(st$b))
}))
cat("\n=== Strongest MR per ligand ===\n"); print(ligand_mr)
fwrite(ligand_mr, file.path(TAB, "ligand_mr_reference.tsv"), sep = "\t")

# ---------- 2. join with CellChat trim=0.1 per-edge delta ----------
ccc <- fread(file.path(TAB, "cellchat_byrd_trim01_fgf2_cxcl8.tsv"))
setnames(ccc, "delta_perio_minus_normal", "ccc_delta")
ccc[, ligand := sub("_.*", "", interaction_name)]
ccc[, ccc_delta_sign := sign(ccc_delta)]
ccc <- merge(ccc, ligand_mr, by = "ligand", all.x = TRUE)
ccc[, concordant := !is.na(mr_beta_sign) &
                    ccc_delta_sign != 0 &
                    ccc_delta_sign == mr_beta_sign]
ccc[, concordance := fcase(
  is.na(mr_beta_sign), "no_MR_reference",
  ccc_delta_sign == 0, "CCC_delta_zero",
  concordant,          "concordant",
  default              = "discordant")]
fwrite(ccc, file.path(TAB, "cellchat_byrd_mr_anchored_concordance.tsv"), sep = "\t")

# ---------- 3. summary ----------
summ <- ccc[, .(
  n_edges         = .N,
  n_concordant    = sum(concordance == "concordant", na.rm = TRUE),
  n_discordant    = sum(concordance == "discordant", na.rm = TRUE),
  n_zero          = sum(concordance == "CCC_delta_zero", na.rm = TRUE),
  frac_concordant = round(mean(concordance == "concordant", na.rm = TRUE), 3),
  total_perio_prob = signif(sum(periodontitis, na.rm = TRUE), 3),
  total_normal_prob = signif(sum(normal, na.rm = TRUE), 3),
  perio_over_normal_ratio = round(
    sum(periodontitis, na.rm = TRUE) / pmax(sum(normal, na.rm = TRUE), 1e-12), 2)
), by = ligand]
cat("\n=== MR-anchored concordance summary ===\n")
print(summ)
fwrite(summ, file.path(TAB, "cellchat_byrd_mr_concordance_summary.tsv"), sep = "\t")

# Top concordant edges per ligand
for (g in lig) {
  cat(sprintf("\n=== %s: top 10 concordant (perio up, MR risk-increasing) ===\n", g))
  print(ccc[ligand == g & concordance == "concordant" & ccc_delta > 0][
    order(-ccc_delta)][1:10,
    .(source, target, interaction_name,
      normal=signif(normal,3), periodontitis=signif(periodontitis,3),
      ccc_delta=signif(ccc_delta,3),
      mr_endpoint, mr_or = round(mr_or, 3), mr_pval = signif(mr_pval,3))])
}

# Also build a compact "Tier-1 anchor" table for the manuscript
anchor <- ccc[concordance == "concordant" & ccc_delta > 0]
top_per <- anchor[, .SD[which.max(ccc_delta)], by = ligand,
                  .SDcols = c("source","target","interaction_name",
                              "normal","periodontitis","ccc_delta",
                              "mr_endpoint","mr_or","mr_pval")]
cat("\n=== Manuscript Tier-1 MR+CCC anchor (strongest concordant edge per ligand) ===\n")
print(top_per)
fwrite(top_per, file.path(TAB, "cellchat_byrd_mr_concordance_top_anchor.tsv"), sep = "\t")

cat("\nDone.\n")
