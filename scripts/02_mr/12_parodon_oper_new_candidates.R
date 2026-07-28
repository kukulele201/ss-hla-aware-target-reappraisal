#!/usr/bin/env Rscript
# 12_parodon_oper_new_candidates.R
# Compare Stage A pQTL MR (UKB-PPP × 4 FinnGen endpoints) to surface candidates
# that the 5,993-case primary was underpowered to detect but the 47,985-case
# parodon_oper did.
#
# Output:
#   results/tables/mr_pqtl_4endpoint_concordance.tsv
#   results/tables/mr_pqtl_new_in_parodon_oper.tsv

suppressPackageStartupMessages({ library(data.table) })
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

pri  <- fread("results/tables/mr_pqtl_ukbppp_primary.tsv")
sen  <- fread("results/tables/mr_pqtl_ukbppp_sensitivity.tsv")
hard <- fread("results/tables/mr_pqtl_ukbppp_hard_endpoint.tsv")
par  <- fread("results/tables/mr_pqtl_ukbppp_parodon_oper.tsv")

# Each is: gene, n_iv, method, b, se, pval, OR, OR_lo, OR_hi, top_rsid, top_bp_hg38, outcome_role
# Join on gene using IVW method rows (fall back to Wald if only 1 IV)
prep <- function(d, tag) {
  d <- d[method %in% c("IVW","Inverse variance weighted","Wald","Wald ratio")]
  d <- d[, .SD[1], by = gene]      # one row per gene
  setnames(d,
    c("n_iv","b","se","pval","OR"),
    paste0(c("n_iv_","b_","se_","p_","OR_"), tag))
  d[, .SD, .SDcols = c("gene",
                       paste0(c("n_iv_","b_","se_","p_","OR_"), tag))]
}
d_pri  <- prep(pri,  "pri")
d_sen  <- prep(sen,  "sen")
d_hard <- prep(hard, "hard")
d_par  <- prep(par,  "par")

merged <- Reduce(function(a,b) merge(a, b, by = "gene", all = TRUE),
                 list(d_pri, d_sen, d_hard, d_par))

# Direction sign
for (e in c("pri","sen","hard","par"))
  merged[, (paste0("dir_",e)) := sign(get(paste0("b_", e)))]

# 4-way direction agreement (same sign where p < nominal threshold)
merged[, n_nominal_sig := (p_pri  < 0.05 & !is.na(p_pri )) +
                         (p_sen  < 0.05 & !is.na(p_sen )) +
                         (p_hard < 0.05 & !is.na(p_hard)) +
                         (p_par  < 0.05 & !is.na(p_par ))]
merged[, all_same_dir_when_sig := {
  dirs <- c(ifelse(!is.na(p_pri)  & p_pri  < 0.05, dir_pri,  NA),
            ifelse(!is.na(p_sen)  & p_sen  < 0.05, dir_sen,  NA),
            ifelse(!is.na(p_hard) & p_hard < 0.05, dir_hard, NA),
            ifelse(!is.na(p_par)  & p_par  < 0.05, dir_par,  NA))
  dirs <- dirs[!is.na(dirs)]
  if (!length(dirs)) NA else length(unique(dirs)) == 1L
}, by = gene]

# Min p across all 4 endpoints
merged[, min_p := pmin(p_pri, p_sen, p_hard, p_par, na.rm = TRUE)]
merged[, min_p_endpoint := fifelse(p_pri  == min_p, "primary",
                           fifelse(p_sen  == min_p, "sensitivity",
                           fifelse(p_hard == min_p, "hard_endpoint",
                           fifelse(p_par  == min_p, "parodon_oper", NA_character_))))]

fwrite(merged[order(min_p)],
       "results/tables/mr_pqtl_4endpoint_concordance.tsv", sep = "\t")

# -------- Tier-3+ gate: nominal in parodon_oper AND ≥1 other, same direction --------
tier3 <- merged[
  !is.na(p_par) & p_par < 0.05 &
  all_same_dir_when_sig == TRUE &
  n_nominal_sig >= 2]
setorder(tier3, p_par)
fwrite(tier3, "results/tables/mr_pqtl_tier3_4endpoint.tsv", sep = "\t")

cat(sprintf("\n=== 4-endpoint Tier-3 (nominal in parodon_oper + ≥1 other, same dir) ===\n"))
cat(sprintf("Total: %d genes\n", nrow(tier3)))
print(tier3[1:min(25, .N),
            .(gene,
              n_iv_par,
              p_par  = signif(p_par,  2),  OR_par  = round(OR_par,  3),
              p_hard = signif(p_hard, 2),  OR_hard = round(OR_hard, 3),
              p_pri  = signif(p_pri,  2),  OR_pri  = round(OR_pri,  3),
              p_sen  = signif(p_sen,  2),  OR_sen  = round(OR_sen,  3),
              n_nominal_sig, all_same_dir_when_sig)])

# ------- NEW candidates — not in the previous 15 Tier-3-suggestive list -------
PREV_TIER3 <- c("DNMBP","SPRY2","FGF21","TIMD4","CD200","IL12B","VCAN","IL4R",
                "APOE","TANK","CHL1","PTGDS","SLURP1","SUSD1","TWF2",
                "FGF2","CXCL8","C3","FGR","DSG3")   # incl. Tier-1/2 already tested
new_cand <- tier3[!gene %in% PREV_TIER3]
cat(sprintf("\n=== NEW Tier-3+ candidates surfaced by parodon_oper (not in prior Tier-3/Tier-2/Tier-1) ===\n"))
cat(sprintf("Total NEW: %d\n", nrow(new_cand)))
print(new_cand[1:min(20, .N),
               .(gene, n_iv_par,
                 p_par  = signif(p_par,  2),  OR_par  = round(OR_par,  3),
                 p_hard = signif(p_hard, 2),  p_pri = signif(p_pri,2),
                 p_sen  = signif(p_sen,  2),
                 n_nominal_sig)])
fwrite(new_cand, "results/tables/mr_pqtl_new_in_parodon_oper.tsv", sep = "\t")

# ------- Cross with druggable list (OT tier-1 ~1508 genes) -------
drug_file <- "data/druggable_genes/opentargets_tier1.tsv"
if (!file.exists(drug_file)) {
  alt <- Sys.glob("data/druggable_genes/*tier1*.tsv")
  if (length(alt)) drug_file <- alt[1]
}
if (file.exists(drug_file)) {
  drug <- fread(drug_file)
  drug_col <- intersect(c("approvedSymbol","symbol","gene_symbol","gene"),
                        names(drug))[1]
  if (!is.na(drug_col)) {
    drug_genes <- unique(drug[[drug_col]])
    druggable_new <- new_cand[gene %in% drug_genes]
    cat(sprintf("\n=== NEW + druggable (OT tier-1) — %d ===\n",
                nrow(druggable_new)))
    print(druggable_new[, .(gene, n_iv_par, p_par=signif(p_par,2),
                            OR_par=round(OR_par,3),
                            n_nominal_sig)])
    fwrite(druggable_new,
           "results/tables/mr_pqtl_new_druggable.tsv", sep = "\t")
  } else {
    cat("no symbol column in druggable TSV\n")
  }
} else {
  cat(sprintf("[WARN] druggable gene file not found under data/druggable_genes/; skipping druggable cross.\n"))
}

# ------- Check previously-tested Tier-2 candidates: what does parodon_oper add? -------
cat("\n=== Revisiting previously-tested Tier-2 (SUSD1, DNMBP, DSG3, FGF21, TANK, FGR, TIMD4) in parodon_oper ===\n")
prev <- merged[gene %in% c("FGF2","CXCL8","SUSD1","DNMBP","DSG3","FGF21",
                           "TANK","FGR","TIMD4","C3","IL12B","IL4R")]
print(prev[, .(gene, n_iv_par,
               p_pri=signif(p_pri,2),  OR_pri=round(OR_pri,3),
               p_sen=signif(p_sen,2),  OR_sen=round(OR_sen,3),
               p_hard=signif(p_hard,2), OR_hard=round(OR_hard,3),
               p_par=signif(p_par,2),  OR_par=round(OR_par,3),
               n_nominal_sig, all_same_dir_when_sig)])

cat("\nDone.\n")
