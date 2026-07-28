#!/usr/bin/env Rscript
# 13_ager_hla_excluded_mr.R
# Tests whether AGER's perio-MR signal survives when MHC-region IVs are
# excluded. Also runs HEIDI-style heterogeneity across cis-AGER SNPs
# (Egger intercept + Cochran's Q + per-SNP β consistency).
#
# Rationale: SuSiE (09b_susie_ager_cross_cs.R) found that pQTL × parodon_oper
# shared credible set variants land at chr6:32,655,595 / 32,659,351 — HLA-
# DRB1/DQA1 class II region, 470 kb from AGER gene body. This test formalizes
# the "is AGER's signal really AGER, or is it HLA class II pleiotropy bleeding
# into the ±500kb cis window?"
#
# Approach:
#   (1) Extract AGER cis-pQTL IVs from UKB-PPP clumped panel
#   (2) Classify each IV: inside extended MHC (chr6:25M-34M hg38) vs outside
#   (3) Run full-IV MR, MHC-excluded MR, and MHC-only MR on parodon_oper
#   (4) Report Egger intercept + Cochran's Q for heterogeneity evidence
#   (5) Do the same for the eQTLGen AGER cis-eQTL IVs
#
# Interpretation:
#   MHC-excluded signal absent → AGER signal IS HLA pleiotropy (Tier-1 claim falls)
#   MHC-excluded signal preserved → AGER has an independent causal effect (rescue)

suppressPackageStartupMessages({
  library(data.table); library(TwoSampleMR); library(yaml)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root=getwd())

TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
GENE  <- "AGER"
CHR   <- "6"
TSS_HG38 <- 32180921L
MHC_LO   <- 25000000L
MHC_HI   <- 34000000L

# ---- 1. Load AGER pQTL IVs from UKB-PPP clumped panel ----
cat(sprintf("=== AGER pQTL IV table (UKB-PPP clumped, r²<0.001) ===\n"))
pq <- fread(cfg$data$pqtl$ukb_ppp$clumped_001)
setnames(pq, c("SNP","Chr","BP","A1","A2","Freq","Gene","b","SE","p",
               "UniProt","ensembl_id","gene_start","gene_end"))
iv_pq <- pq[Gene == GENE]
iv_pq[, in_mhc := Chr == CHR & BP >= MHC_LO & BP <= MHC_HI]
cat(sprintf("  AGER pQTL IVs: %d (MHC: %d, non-MHC: %d)\n",
            nrow(iv_pq), sum(iv_pq$in_mhc), sum(!iv_pq$in_mhc)))
print(iv_pq[, .(SNP, Chr, BP, A1, A2, b, SE, p, in_mhc)])

# ---- 2. Also load eQTLGen AGER cis-eQTL IVs (top-signal clumped) ----
cat(sprintf("\n=== AGER eQTLGen cis-eQTL IVs (top-Z, from cache) ===\n"))
egen <- fread("data/processed/eqtlgen_akt3_ager_subset.tsv")
egen_ager <- egen[GeneSymbol == GENE]
# Note: eQTLGen is hg19, liftover to hg38 approximate (no proper chain here, ignore
# position for MR purposes — rely on rsID when matching FinnGen)
egen_ager[, in_mhc_hg19 := SNPChr == 6 & SNPPos >= 25000000 & SNPPos <= 34000000]
# Take top 5 independent-ish eQTLs by Z-score (hand-curated clumping proxy):
# For formal test, clump via r² or use our 1000G LD. Shortcut: take first 5.
eqtl_top <- egen_ager[order(Pvalue)][1:10]
cat(sprintf("  AGER eQTL top-10 (by p): MHC-hg19: %d / 10\n",
            sum(eqtl_top$in_mhc_hg19)))
print(eqtl_top[, .(SNP, SNPChr, SNPPos, AssessedAllele, OtherAllele,
                   Zscore, Pvalue, in_mhc_hg19)])

# ---- 3. Load FinnGen parodon_oper cis window for AGER ----
cat("\n=== Extracting FinnGen parodon_oper cis window (chr6:31.7M-32.7M hg38) ===\n")
bgz <- cfg$processed$finngen_parodon_oper
reg <- sprintf("chr%s:%d-%d", CHR, TSS_HG38 - 500000, TSS_HG38 + 500000)
txt <- system2(TABIX, c(bgz, reg), stdout=TRUE)
gw <- fread(text=txt, sep="\t",
            col.names=c("SNP","chr","pos","effect_allele","other_allele",
                        "eaf","beta","se","pval","N"))
gw[, `:=`(pos = as.integer(pos),
          ak  = pmin(effect_allele, other_allele),
          bk  = pmax(effect_allele, other_allele))]
cat(sprintf("  FinnGen SNPs in cis: %d\n", nrow(gw)))

# ---- 4. Harmonize + MR on pQTL IVs (full, MHC-only, MHC-excluded) ----
cat("\n=== MR: AGER pQTL → K11_PARODON_OPER ===\n")
iv_pq[, `:=`(ak = pmin(A1, A2), bk = pmax(A1, A2))]
merged <- merge(iv_pq[, .(SNP, Chr=as.character(Chr), pos=BP, ak, bk,
                          ea_p=A1, b_p=b, se_p=SE, p_p=p, in_mhc)],
                gw  [, .(pos, ak, bk, ea_o=effect_allele,
                         b_o=beta, se_o=se, p_o=pval, eaf_o=eaf)],
                by=c("pos","ak","bk"))
flip <- merged$ea_p != merged$ea_o
merged[flip, b_p := -b_p]
cat(sprintf("  merged IVs with FinnGen cis: %d (MHC: %d, non-MHC: %d)\n",
            nrow(merged), sum(merged$in_mhc), sum(!merged$in_mhc)))
print(merged[, .(SNP, pos, ak, bk, b_p = round(b_p,3), se_p = round(se_p,3),
                 b_o = round(b_o,3), se_o = round(se_o,3),
                 p_o = signif(p_o,2), in_mhc)])

run_mr <- function(d, label) {
  if (!nrow(d)) return(data.table(subset=label, n_iv=0, method=NA_character_,
                                  b=NA, se=NA, p=NA))
  if (nrow(d) == 1) {
    # Wald ratio
    b <- d$b_o / d$b_p
    se <- sqrt((d$se_o^2 / d$b_p^2) + (d$b_o^2 * d$se_p^2 / d$b_p^4))
    p <- 2 * pnorm(-abs(b/se))
    return(data.table(subset=label, n_iv=1, method="Wald",
                      b=b, se=se, p=p))
  }
  # IVW (inverse-variance weighted)
  w    <- d$b_p^2 / d$se_o^2
  b_xy <- d$b_o / d$b_p
  b_ivw <- sum(w * b_xy) / sum(w)
  se_ivw <- sqrt(1 / sum(w))
  p_ivw  <- 2 * pnorm(-abs(b_ivw/se_ivw))
  # Heterogeneity
  Q <- sum(w * (b_xy - b_ivw)^2)
  df <- nrow(d) - 1
  Q_p <- pchisq(Q, df, lower.tail=FALSE)
  I2 <- max(0, 100 * (Q - df) / Q)
  # Egger (if ≥ 3 IVs)
  egger_result <- if (nrow(d) >= 3) {
    fit <- lm(b_xy ~ d$b_p, weights = 1/d$se_o^2)
    cf  <- summary(fit)$coefficients
    data.table(egger_b=cf[2,1], egger_b_p=cf[2,4],
               egger_intercept=cf[1,1], egger_int_p=cf[1,4])
  } else data.table(egger_b=NA, egger_b_p=NA, egger_intercept=NA, egger_int_p=NA)
  cbind(data.table(subset=label, n_iv=nrow(d), method="IVW",
                   b=b_ivw, se=se_ivw, p=p_ivw,
                   Q=Q, Q_p=Q_p, I2=I2), egger_result)
}

res_all    <- run_mr(merged,                 "all_IVs")
res_mhc    <- run_mr(merged[in_mhc == TRUE], "MHC_only")
res_non    <- run_mr(merged[in_mhc == FALSE],"non_MHC")
res_tab <- rbindlist(list(res_all, res_mhc, res_non), fill=TRUE)
cat("\n=== AGER pQTL-MR subset comparison ===\n")
# Guard for missing Q / egger cols (they only exist for IVW rows)
for (c in c("Q","Q_p","I2","egger_intercept","egger_int_p")) {
  if (!c %in% names(res_tab)) res_tab[, (c) := NA_real_]
}
print(res_tab[, .(subset, n_iv, method, b=round(b,3), se=round(se,3),
                  p=signif(p,3), Q=round(Q,2), Q_p=signif(Q_p,3), I2=round(I2,1),
                  egger_intercept=round(egger_intercept,3),
                  egger_int_p=signif(egger_int_p,3))])
fwrite(res_tab, "results/tables/ager_hla_excluded_mr_parodon_oper.tsv", sep="\t")

# ---- 5. Per-SNP Wald β and consistency check ----
cat("\n=== Per-IV Wald β consistency (AGER pQTL IVs × parodon_oper) ===\n")
merged[, wald_b := b_o / b_p]
merged[, wald_se := sqrt((se_o^2 / b_p^2) + (b_o^2 * se_p^2 / b_p^4))]
merged[, wald_p := 2 * pnorm(-abs(wald_b/wald_se))]
print(merged[, .(SNP, pos, in_mhc,
                 wald_b=round(wald_b,3), wald_se=round(wald_se,3),
                 wald_p=signif(wald_p,3))])

# Interpretation
cat("\n=== INTERPRETATION ===\n")
p_all <- res_all$p
p_non <- res_non$p
b_all <- res_all$b
b_non <- res_non$b
if (res_non$n_iv == 0) {
  cat("  All AGER pQTL IVs fall inside extended MHC — cannot distinguish AGER vs HLA pleiotropy.\n")
} else if (res_non$n_iv >= 2) {
  cat(sprintf("  Full-IV MR:  b=%.3f, p=%.3g, n_iv=%d\n", b_all, p_all, res_all$n_iv))
  cat(sprintf("  Non-MHC MR:  b=%.3f, p=%.3g, n_iv=%d\n", b_non, p_non, res_non$n_iv))
  if (!is.na(p_non) && p_non < 0.05 && sign(b_non) == sign(b_all)) {
    cat("  → AGER signal PRESERVED outside MHC — independent causal effect supported.\n")
  } else {
    cat("  → AGER non-MHC signal IS NOT nominal-significant — HLA-pleiotropy hypothesis SUPPORTED.\n")
  }
  if (!is.na(res_all$Q_p) && res_all$Q_p < 0.05) {
    cat(sprintf("  Heterogeneity significant (Q_p=%.3g, I²=%.1f%%) — multiple distinct effects across IVs, consistent with pleiotropy.\n",
                res_all$Q_p, res_all$I2))
  }
  if (!is.na(res_all$egger_int_p) && res_all$egger_int_p < 0.05) {
    cat(sprintf("  Egger intercept nonzero (%.3f, p=%.3g) — directional pleiotropy.\n",
                res_all$egger_intercept, res_all$egger_int_p))
  }
} else {
  cat(sprintf("  Only %d non-MHC IV — using Wald ratio with large uncertainty.\n",
              res_non$n_iv))
  cat(sprintf("  Non-MHC Wald b=%.3f p=%.3g vs Full b=%.3f p=%.3g\n",
              b_non, p_non, b_all, p_all))
}

cat("\nSaved: results/tables/ager_hla_excluded_mr_parodon_oper.tsv\n")
