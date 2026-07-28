#!/usr/bin/env Rscript
# 12_harmonize_parodon_oper_meta_fixN.R
# Fix the broken N field in the 3-way meta (FG+UKB+MVP) for K11_PARODON_OPER.
# Original (11_harmonize_parodon_oper_endpoints.R) loaded `all_meta_N` column,
# which is cohort count (1-5), NOT per-SNP effective sample size. Median N=2
# made coloc results garbage.
#
# Fix: compute per-SNP effective N from meta sebeta + MAF + study case-fraction
# using the binary-trait variance approximation:
#   var(beta) ≈ 1 / [2 × N_eff × MAF × (1-MAF) × s × (1-s)]
# → N_eff = 1 / [2 × varbeta × MAF × (1-MAF) × s × (1-s)]
#
# Study-level s (case fraction) for K11_PARODON_OPER 3-way meta:
#   cases  = 47,985 (FG) + 1,418 (UKBB) + 34,852 (MVP_EUR) + 17,901 (MVP_AFR)
#          + 6,318 (MVP_HIS) = 108,474
#   controls ≈ 450k (FG) + 400k (UKBB) + 365k (MVP_EUR)
#            + 108k (MVP_AFR) + 69k (MVP_HIS) ≈ 1,392,000  (APPROXIMATE)
#   total     ≈ 1,500,474
#   s         ≈ 0.0723
# We use these as study-level constants; per-SNP N_eff is then derived.
# (This is the standard approximation used by e.g. coloc-susie for binary meta.)
#
# Input : data/gwas/meta_mvp_ukbb/K11_PARODON_OPER_meta_out.tsv.gz
# Output: data/processed/meta3way_K11_PARODON_OPER_harmonized_fixN.tsv.bgz[.tbi]

suppressPackageStartupMessages({ library(data.table); library(R.utils) })
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

IN  <- "data/gwas/meta_mvp_ukbb/K11_PARODON_OPER_meta_out.tsv.gz"
OUT <- "data/processed/meta3way_K11_PARODON_OPER_harmonized_fixN.tsv"
TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
BGZIP <- "/home/xu2/miniconda3/envs/star_env/bin/bgzip"
stopifnot(file.exists(IN), file.exists(TABIX), file.exists(BGZIP))

# Study-level priors (3-way meta K11_PARODON_OPER)
N_CASES    <- 108474L
N_CTRLS    <- 1392000L
N_TOTAL    <- N_CASES + N_CTRLS
S_FRACTION <- N_CASES / N_TOTAL                   # ≈ 0.0723

cat(sprintf("Study totals: cases=%d, ctrls=%d, total=%d, s=%.4f\n",
            N_CASES, N_CTRLS, N_TOTAL, S_FRACTION))

# Stream the huge (42M rows × 65 cols) meta file in chunks, keep only the columns
# we need, compute N_eff on the fly, write out harmonized rows.
KEEP_COLS <- c("#CHR","POS","REF","ALT","SNP","rsid",
               "all_inv_var_meta_beta","all_inv_var_meta_sebeta",
               "all_inv_var_meta_p","all_meta_N",
               "fg_af_alt","MVP_EUR_af_alt","ukbb_af_alt")

cat(sprintf("\nReading meta: %s\n", IN))
d <- fread(IN, select = KEEP_COLS, na.strings = c("NA",""),
           showProgress = FALSE)
cat(sprintf("  total rows: %d\n", nrow(d)))
setnames(d,
  c("#CHR","POS","REF","ALT","SNP","rsid",
    "all_inv_var_meta_beta","all_inv_var_meta_sebeta","all_inv_var_meta_p",
    "all_meta_N","fg_af_alt","MVP_EUR_af_alt","ukbb_af_alt"),
  c("chr","pos","other_allele","effect_allele","snpid","rsid",
    "beta","se","pval","n_cohorts_contributing",
    "fg_af","eur_af","ukbb_af"))

# Drop rows without meta-level stats
d <- d[!is.na(beta) & !is.na(se) & !is.na(pval) & se > 0]
cat(sprintf("  after dropping NA meta stats: %d\n", nrow(d)))

# Build best-available MAF: prefer FG (majority-weight), then MVP_EUR, then UKBB
d[, eaf := fifelse(!is.na(fg_af), fg_af,
           fifelse(!is.na(eur_af), eur_af,
           fifelse(!is.na(ukbb_af), ukbb_af, NA_real_)))]
d[, maf := pmin(eaf, 1 - eaf)]

# Drop rows with missing MAF or MAF < 0.001 (too rare for coloc)
d <- d[!is.na(maf) & maf >= 0.001]
cat(sprintf("  after MAF ≥ 0.001 filter: %d\n", nrow(d)))

# Compute N_eff per SNP from variance formula
# var(beta) = se^2; solve for N_eff:
d[, varbeta := se^2]
d[, N := as.integer(round(
  1 / (2 * varbeta * maf * (1 - maf) * S_FRACTION * (1 - S_FRACTION))))]

cat(sprintf("\n=== Derived N_eff summary ===\n"))
print(summary(d$N))
cat(sprintf("  N_eff median: %d  (expected ~N_total=%d for full-cohort SNPs)\n",
            as.integer(median(d$N, na.rm=TRUE)), N_TOTAL))
cat(sprintf("  N_eff p10/p90: %s\n",
            paste(quantile(d$N, c(0.1, 0.9), na.rm=TRUE),
                  collapse=" / ")))

# Clamp N_eff to [1000, N_TOTAL*1.1] to avoid crazy tail values
d[, N := pmin(pmax(N, 1000L), as.integer(N_TOTAL * 1.1))]
cat(sprintf("  after clamp: median=%d\n", as.integer(median(d$N))))

# Keep harmonized schema to match other endpoints:
# SNP chr pos effect_allele other_allele eaf beta se pval N
d[, chr := as.character(chr)]
d <- d[, .(snpid, chr, pos, effect_allele, other_allele, eaf, beta, se, pval, N)]
setnames(d, "snpid", "SNP")
setkey(d, chr, pos)
cat(sprintf("  final rows: %d\n", nrow(d)))

# Write as sorted TSV
cat(sprintf("\nWriting: %s\n", OUT))
fwrite(d, OUT, sep="\t", col.names = TRUE, quote = FALSE, na = "NA")

# bgzip + tabix
cat("bgzip + tabix...\n")
system2(BGZIP, c("-f", OUT))
system2(TABIX, c("-p","vcf","-s","2","-b","3","-e","3","-S","1",
                 paste0(OUT, ".gz")))
# rename .gz -> .bgz for consistency with other endpoints
file.rename(paste0(OUT, ".gz"),       paste0(OUT, ".bgz"))
file.rename(paste0(OUT, ".gz.tbi"),   paste0(OUT, ".bgz.tbi"))

cat(sprintf("\nDone. Output: %s.bgz\n", OUT))
cat(sprintf("  Neff(median) = %d; s = %.4f; cases = %d; total = %d\n",
            as.integer(median(d$N)), S_FRACTION, N_CASES, N_TOTAL))
