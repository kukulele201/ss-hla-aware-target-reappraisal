#!/usr/bin/env Rscript
# 10_three_endpoint_concordance.R  (perio NEW)
# Stage K Col 8 enabler — combine pQTL MR results from 3 FinnGen endpoints
# (primary K11_PERIODON_CHRON, sensitivity K11_GINGIVITIS_PERIODONTAL,
#  hard endpoint K11_MISS_TEETH_ACCID_EXTR_PAROD) into a single Tier-1
# robustness table.
#
# Tier rules (preliminary, before adding A.5 / A' / coloc layers):
#   Tier-1: primary p < Bonf  AND  sensitivity p < 0.05 same direction
#   Tier-2: primary p < Bonf  AND  sensitivity discordant or unclear
#   Tier-3: primary p < 0.05 AND  sensitivity p < 0.05 same direction (suggestive)
#
# Hard endpoint is bonus evidence (low power 4.6k cases): if same direction in
# all 3, flag as "triple-concordant".
#
# Output: results/tables/mr_pqtl_3endpoint_concordance.tsv

suppressPackageStartupMessages({
  library(data.table)
})

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)

roles <- c("primary","sensitivity","hard_endpoint")
paths <- file.path("results/tables", sprintf("mr_pqtl_ukbppp_%s.tsv", roles))
names(paths) <- roles
have <- file.exists(paths)
if (!all(have)) stop("Missing pQTL MR output(s): ",
                     paste(roles[!have], collapse=", "))

dt_list <- lapply(paths, function(p) {
  d <- fread(p)
  setnames(d,
           c("b","se","pval","OR","OR_lo","OR_hi","n_iv","method","top_rsid","top_bp_hg38","outcome_role","outcome_label"),
           c("b","se","pval","OR","OR_lo","OR_hi","n_iv","method","top_rsid","top_bp_hg38","outcome_role","outcome_label"))
  d
})

# Wide-pivot per gene
wide <- dt_list[[1]][, .(gene, n_iv_pri = n_iv, b_pri = b, p_pri = pval, OR_pri = OR)]
wide <- merge(wide,
              dt_list[[2]][, .(gene, n_iv_sen = n_iv, b_sen = b, p_sen = pval, OR_sen = OR)],
              by = "gene", all = TRUE)
wide <- merge(wide,
              dt_list[[3]][, .(gene, n_iv_hard = n_iv, b_hard = b, p_hard = pval, OR_hard = OR)],
              by = "gene", all = TRUE)

# Bonferroni on each endpoint
bonf_pri  <- 0.05 / nrow(dt_list$primary)
bonf_sen  <- 0.05 / nrow(dt_list$sensitivity)
bonf_hard <- 0.05 / nrow(dt_list$hard_endpoint)

wide[, bonf_pri  := p_pri  < bonf_pri]
wide[, bonf_sen  := p_sen  < bonf_sen]
wide[, bonf_hard := p_hard < bonf_hard]

# Direction concordance
wide[, dir_pri_sen  := !is.na(b_pri)  & !is.na(b_sen)  & sign(b_pri)  == sign(b_sen)]
wide[, dir_pri_hard := !is.na(b_pri)  & !is.na(b_hard) & sign(b_pri)  == sign(b_hard)]
wide[, dir_3way     := dir_pri_sen & dir_pri_hard]

# Tier classification
wide[, tier := fifelse(
  bonf_pri & !is.na(p_sen) & p_sen < 0.05 & dir_pri_sen, "Tier-1",
  fifelse(bonf_pri, "Tier-2",
    fifelse(!is.na(p_pri) & p_pri < 0.05 & !is.na(p_sen) & p_sen < 0.05 & dir_pri_sen,
            "Tier-3-suggestive", "—")))]

# Sort: Tier-1 first by p_pri, then Tier-2, etc.
wide[, tier_rank := match(tier, c("Tier-1","Tier-2","Tier-3-suggestive","—"))]
setorder(wide, tier_rank, p_pri)
wide[, tier_rank := NULL]

# Save full + Tier-1/2/3 subsets
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
fwrite(wide, "results/tables/mr_pqtl_3endpoint_concordance.tsv", sep = "\t")

cat("=== 3-endpoint concordance summary ===\n")
cat(sprintf("  Bonferroni thresholds: pri=%.2e  sen=%.2e  hard=%.2e\n",
            bonf_pri, bonf_sen, bonf_hard))
cat(sprintf("  Genes with primary Bonf:        %d\n", sum(wide$bonf_pri, na.rm = TRUE)))
cat(sprintf("  Genes with sensitivity Bonf:    %d\n", sum(wide$bonf_sen, na.rm = TRUE)))
cat(sprintf("  Genes with hard-endpoint Bonf:  %d\n", sum(wide$bonf_hard, na.rm = TRUE)))
cat(sprintf("  Tier-1:              %d\n", sum(wide$tier == "Tier-1", na.rm = TRUE)))
cat(sprintf("  Tier-2:              %d\n", sum(wide$tier == "Tier-2", na.rm = TRUE)))
cat(sprintf("  Tier-3-suggestive:   %d\n", sum(wide$tier == "Tier-3-suggestive", na.rm = TRUE)))
cat(sprintf("  Triple-concordant (any 3-way same-direction): %d\n",
            sum(wide$dir_3way, na.rm = TRUE)))

cat("\n=== Top Tier-1/2/3 candidates ===\n")
print(head(wide[tier != "—"], 25)[, .(gene, tier,
  p_pri = signif(p_pri,3), OR_pri = signif(OR_pri,3),
  p_sen = signif(p_sen,3), OR_sen = signif(OR_sen,3),
  p_hard = signif(p_hard,3), OR_hard = signif(OR_hard,3),
  dir_3way)])

cat("\nSaved: results/tables/mr_pqtl_3endpoint_concordance.tsv\n")
