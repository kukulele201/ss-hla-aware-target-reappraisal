#!/usr/bin/env Rscript
# 06_pqtl_coloc_susd1.R    (perio Stage B closure — SUSD1 only)
#
# Direct cis-pQTL × FinnGen perio coloc.abf using FULL UKB-PPP discovery sumstats
# (Sun 2023 Nature; cardiometabolic panel; n=33,043 EUR).
#
# Input:  data/pqtl/ukb_ppp_full/SUSD1_*/discovery_chr9_*.gz
#         schema (space-sep, hg38 native): CHROM GENPOS ID ALLELE0 ALLELE1
#         A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA
#         (BETA is per ALLELE1; LOG10P = -log10 p)
#
# Output: results/tables/pqtl_coloc_susd1.tsv
#
# Why SUSD1 first: it's the only candidate with pQTL MR (Stage A) +
# eQTLGen blood coloc (PP.H4=0.598) + GTEx Esophagus_Mucosa coloc (PP.H4=0.606)
# all converging — a successful pQTL coloc closes the loop and graduates SUSD1
# from Tier-2 to Tier-1.

suppressPackageStartupMessages({
  library(data.table); library(coloc); library(yaml)
})

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

PQTL_FILE <- list.files("data/pqtl/ukb_ppp_full",
                        pattern = "^discovery_chr9_SUSD1.*gz$",
                        recursive = TRUE, full.names = TRUE)[1]
stopifnot(file.exists(PQTL_FILE))
cat(sprintf("UKB-PPP SUSD1 chr9 sumstats: %s\n", PQTL_FILE))

# SUSD1 cis window: ±500 kb around TSS chr9:112,247,268 (hg38)
SUSD1_TSS <- 112247268L
WIN <- 500000L

ENDPOINTS <- list(
  primary = list(
    bgz   = cfg$processed$finngen_primary,
    Ncase = cfg$data$gwas$finngen_r12$primary$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$primary$n_controls
  ),
  sensitivity = list(
    bgz   = cfg$processed$finngen_sensitivity,
    Ncase = cfg$data$gwas$finngen_r12$sensitivity$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$sensitivity$n_controls
  ),
  hard_endpoint = list(
    bgz   = cfg$processed$finngen_hard_endpoint,
    Ncase = cfg$data$gwas$finngen_r12$hard_endpoint$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$hard_endpoint$n_controls
  )
)
for (r in names(ENDPOINTS)) {
  ENDPOINTS[[r]]$Nout <- ENDPOINTS[[r]]$Ncase + ENDPOINTS[[r]]$Nctrl
  ENDPOINTS[[r]]$Sout <- ENDPOINTS[[r]]$Ncase / ENDPOINTS[[r]]$Nout
}

# --- Load pQTL cis region (space-separated) ---
cat(sprintf("Loading SUSD1 cis pQTL ±%d kb around chr9:%d...\n",
            WIN/1000, SUSD1_TSS))
pq <- fread(cmd = sprintf("zcat %s", PQTL_FILE), sep = " ",
            showProgress = FALSE)
cat(sprintf("  total chr9 rows: %d\n", nrow(pq)))
pq <- pq[GENPOS >= (SUSD1_TSS - WIN) & GENPOS <= (SUSD1_TSS + WIN)]
cat(sprintf("  cis rows (±%d kb): %d\n", WIN/1000, nrow(pq)))
pq[, MAF := pmin(A1FREQ, 1 - A1FREQ)]
pq <- pq[INFO >= 0.7 & MAF > 0.005]   # standard pQTL QC
cat(sprintf("  after INFO>=0.7 & MAF>0.005: %d\n", nrow(pq)))
pq[, ak := pmin(ALLELE0, ALLELE1)]
pq[, bk := pmax(ALLELE0, ALLELE1)]
pq[, varbeta_p := SE^2]
pq[, p_pval   := 10^(-LOG10P)]
# Deduplicate by chr:pos:alleles (UKB-PPP can have multi-version imputation rows)
pq <- pq[order(-LOG10P)][!duplicated(paste(GENPOS, ak, bk, sep="_"))]
cat(sprintf("  after dedup by chr:pos:alleles: %d\n", nrow(pq)))
N_pqtl <- as.integer(median(pq$N, na.rm = TRUE))
cat(sprintf("  N (median): %d\n", N_pqtl))
cat(sprintf("  Top SNP: chr9:%d  BETA=%.3f  LOG10P=%.1f\n",
            pq[which.max(LOG10P), GENPOS],
            pq[which.max(LOG10P), BETA],
            pq[which.max(LOG10P), LOG10P]))

# --- FinnGen tabix helper ---
query_fg <- function(bgz, chr, plo, phi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), plo, phi)
  txt <- tryCatch(system2(TABIX, c(bgz, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt, sep = "\t",
        col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

# --- Per-endpoint coloc ---
results <- list()
for (er in names(ENDPOINTS)) {
  ep <- ENDPOINTS[[er]]
  cat(sprintf("\n=== Endpoint: %s ===\n", er))
  out <- query_fg(ep$bgz, "9", SUSD1_TSS - WIN, SUSD1_TSS + WIN)
  if (is.null(out) || !nrow(out)) { cat("  no FinnGen rows\n"); next }
  cat(sprintf("  FinnGen rows: %d\n", nrow(out)))
  out[, pos := as.integer(pos)]
  out[, ak := pmin(effect_allele, other_allele)]
  out[, bk := pmax(effect_allele, other_allele)]
  both <- merge(
    pq[, .(pos = GENPOS, ak, bk, ea_p = ALLELE1, b_p = BETA,
           varbeta_p, MAF_p = MAF, p_p = p_pval)],
    out [, .(SNP, pos, ak, bk, ea_o = effect_allele, b_o = beta, se_o = se,
             eaf_o = eaf, p_o = pval)],
    by = c("pos","ak","bk"))
  if (!nrow(both)) { cat("  no merge\n"); next }
  flip <- both$ea_p != both$ea_o
  both[(flip), b_p := -b_p]
  # dedup by SNP rsid (multi-position rsid can otherwise create coloc dupes)
  before <- nrow(both)
  both <- unique(both, by = "SNP")
  cat(sprintf("  shared SNPs: %d  (dedup by SNP: %d → %d)\n",
              nrow(both), before, nrow(both)))
  cat(sprintf("  top FinnGen p in region: %.2g\n", min(both$p_o, na.rm = TRUE)))

  D1 <- list(beta = both$b_p, varbeta = both$varbeta_p, snp = both$SNP,
             N = N_pqtl, MAF = both$MAF_p, type = "quant", sdY = 1)
  D2 <- list(beta = both$b_o, varbeta = both$se_o^2, snp = both$SNP,
             N = ep$Nout, s = ep$Sout, type = "cc",
             MAF = pmin(both$eaf_o, 1 - both$eaf_o))
  res <- tryCatch(suppressMessages(coloc.abf(D1, D2)),
                  error = function(e) {cat("  coloc err:",conditionMessage(e),"\n"); NULL})
  if (is.null(res)) next
  tag <- ""
  if (res$summary[["PP.H4.abf"]] >= 0.8)      tag <- "  *** HIGH-CONFIDENCE pQTL coloc ***"
  else if (res$summary[["PP.H4.abf"]] >= 0.5) tag <- "  ** suggestive **"
  cat(sprintf("  PP.H0=%.3f H1=%.3f H2=%.3f H3=%.3f  PP.H4=%.3f%s\n",
              res$summary[["PP.H0.abf"]], res$summary[["PP.H1.abf"]],
              res$summary[["PP.H2.abf"]], res$summary[["PP.H3.abf"]],
              res$summary[["PP.H4.abf"]], tag))
  results[[length(results)+1]] <- data.table(
    gene = "SUSD1", source = "UKB-PPP_full_chr9", role = er,
    n_snp = nrow(both),
    PP_H0 = res$summary[["PP.H0.abf"]],
    PP_H1 = res$summary[["PP.H1.abf"]],
    PP_H2 = res$summary[["PP.H2.abf"]],
    PP_H3 = res$summary[["PP.H3.abf"]],
    PP_H4 = res$summary[["PP.H4.abf"]])
}

if (length(results)) {
  res_dt <- rbindlist(results, fill = TRUE)
  fwrite(res_dt, "results/tables/pqtl_coloc_susd1.tsv", sep = "\t")
  cat("\n=== SUSD1 pQTL coloc summary (3 perio endpoints) ===\n")
  print(res_dt[, .(role, n_snp, PP_H4 = round(PP_H4,3), PP_H3 = round(PP_H3,3))])
  cat("\nSaved: results/tables/pqtl_coloc_susd1.tsv\n")
}
