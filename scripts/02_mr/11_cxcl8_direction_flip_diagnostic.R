#!/usr/bin/env Rscript
# 11_cxcl8_direction_flip_diagnostic.R
# Diagnose why CXCL8 cis-pQTL MR flips direction:
#   hard_endpoint K11_MISS_TEETH_ACCID_EXTR_PAROD: OR=1.40 (risk-up)
#   parodon_oper  K11_PARODON_OPER:                OR=0.86 (protective)
# Per-IV beta across all 4 endpoints + Cochran's Q (Egger needs >=3 IVs; CXCL8 has 2).

suppressPackageStartupMessages({ library(data.table); library(yaml) })

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

ENDPOINTS <- list(
  primary       = cfg$processed$finngen_primary,
  sensitivity   = cfg$processed$finngen_sensitivity,
  hard_endpoint = cfg$processed$finngen_hard_endpoint,
  parodon_oper  = cfg$processed$finngen_parodon_oper)
ENDPOINTS <- ENDPOINTS[sapply(ENDPOINTS, file.exists)]

# Load CXCL8 IVs from clumped UKB-PPP set (use first occurrence per SNP)
pq <- fread(cfg$data$pqtl$ukb_ppp$clumped_001)
setnames(pq, c("SNP","Chr","BP","A1","A2","Freq","Gene","b","SE","p",
               "UniProt","ensembl_id","gene_start","gene_end"))
ivs <- unique(pq[Gene == "CXCL8"], by = "SNP")
ivs[, Chr := as.character(Chr)]
cat(sprintf("CXCL8 IVs: %d\n", nrow(ivs)))
print(ivs[, .(SNP, BP, A1, A2, Freq, b, SE, p)])

query_fg <- function(bgz, chr, pos) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), pos, pos)
  txt <- tryCatch(system2(TABIX, c(bgz, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt, sep = "\t",
        col.names = c("SNP","chr","pos","effect_allele","other_allele",
                      "eaf","beta","se","pval","N"))
}

per_iv <- list()
for (er in names(ENDPOINTS)) {
  for (i in seq_len(nrow(ivs))) {
    iv <- ivs[i]
    fg <- query_fg(ENDPOINTS[[er]], iv$Chr, iv$BP)
    if (is.null(fg) || !nrow(fg)) {
      per_iv[[length(per_iv)+1]] <- data.table(
        endpoint = er, SNP = iv$SNP, found = FALSE)
      next
    }
    # match exact alleles (with possible flip)
    fg <- fg[(toupper(effect_allele)==toupper(iv$A1) & toupper(other_allele)==toupper(iv$A2)) |
             (toupper(effect_allele)==toupper(iv$A2) & toupper(other_allele)==toupper(iv$A1))]
    if (!nrow(fg)) {
      per_iv[[length(per_iv)+1]] <- data.table(
        endpoint = er, SNP = iv$SNP, found = FALSE)
      next
    }
    fg <- fg[1]
    flip <- toupper(fg$effect_allele) != toupper(iv$A1)
    fg_b <- if (flip) -fg$beta else fg$beta
    fg_eaf <- if (flip) 1 - fg$eaf else fg$eaf
    # Wald per IV (outcome on exposure)
    wald_b  <- fg_b / iv$b
    wald_se <- sqrt(fg$se^2 / iv$b^2 + (fg_b^2 * iv$SE^2) / iv$b^4)
    per_iv[[length(per_iv)+1]] <- data.table(
      endpoint = er, SNP = iv$SNP, found = TRUE,
      ea = iv$A1, oa = iv$A2,
      eaf_pqtl = iv$Freq, eaf_fg = round(fg_eaf, 4),
      b_pqtl = iv$b, se_pqtl = iv$SE,
      b_fg = round(fg_b, 5), se_fg = round(fg$se, 5), p_fg = fg$pval,
      wald_b = round(wald_b, 4), wald_se = round(wald_se, 4),
      wald_or = round(exp(wald_b), 3),
      wald_or_lo = round(exp(wald_b - 1.96*wald_se), 3),
      wald_or_hi = round(exp(wald_b + 1.96*wald_se), 3),
      wald_p = signif(2*pnorm(-abs(wald_b/wald_se)), 3))
  }
}
diag <- rbindlist(per_iv, fill = TRUE)

cat("\n=== Per-IV across endpoints ===\n")
print(diag[found == TRUE])

# IVW + Cochran's Q per endpoint
cat("\n=== Per-endpoint IVW + Cochran's Q (df = n_iv - 1) ===\n")
ivw_rows <- list()
for (er in names(ENDPOINTS)) {
  d <- diag[endpoint == er & found == TRUE]
  if (nrow(d) < 2) next
  w <- 1 / d$wald_se^2
  bhat <- sum(d$wald_b * w) / sum(w)
  se_bhat <- sqrt(1 / sum(w))
  Q <- sum(w * (d$wald_b - bhat)^2)
  Q_df <- nrow(d) - 1
  Q_p <- pchisq(Q, df = Q_df, lower.tail = FALSE)
  ivw_rows[[er]] <- data.table(
    endpoint = er, n_iv = nrow(d),
    ivw_b = round(bhat, 4), ivw_se = round(se_bhat, 4),
    ivw_or = round(exp(bhat), 3),
    ivw_or_lo = round(exp(bhat - 1.96*se_bhat), 3),
    ivw_or_hi = round(exp(bhat + 1.96*se_bhat), 3),
    ivw_p = signif(2*pnorm(-abs(bhat/se_bhat)), 3),
    Q = round(Q, 3), Q_df = Q_df, Q_p = signif(Q_p, 3),
    I2 = round(pmax(0, (Q - Q_df)/Q) * 100, 1))
}
ivw_dt <- rbindlist(ivw_rows)
print(ivw_dt)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
fwrite(diag, "results/tables/cxcl8_direction_flip_per_iv.tsv", sep = "\t")
fwrite(ivw_dt, "results/tables/cxcl8_direction_flip_ivw_q.tsv", sep = "\t")

cat("\n=== Interpretation hooks ===\n")
cat("- If both IVs concordant within each endpoint but flip across endpoints =>\n")
cat("  real endpoint heterogeneity (different phenotype mechanism).\n")
cat("- If one IV dominates and flips while the other is null => LD/pleiotropy at that locus.\n")
cat("- If Q_p<0.05 in any endpoint => intra-endpoint IV heterogeneity (suspect pleiotropy).\n")
cat("\nSaved: results/tables/cxcl8_direction_flip_{per_iv,ivw_q}.tsv\n")
