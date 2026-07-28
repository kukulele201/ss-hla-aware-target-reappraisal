#!/usr/bin/env Rscript
# 11_harmonize_parodon_oper_endpoints.R
# Harmonize the two NEW K11_PARODON_OPER endpoints:
#   (1) Native FG K11_PARODON_OPER (47,985 cases) — same schema as existing K11_*
#   (2) FG+UKB+MVP 3-way meta-analysis — different schema (all_inv_var_meta_*)
# Both → internal MR format: SNP chr pos effect_allele other_allele eaf beta se pval N
# Then bgzip + tabix.

suppressPackageStartupMessages({
  library(data.table); library(yaml)
})
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

bgzip <- "/home/xu2/miniconda3/envs/star_env/bin/bgzip"
tabix <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
dir.create(dirname(cfg$processed$finngen_parodon_oper), showWarnings = FALSE, recursive = TRUE)

bgzip_index <- function(out_tsv, out_bgz) {
  system2(bgzip, c("-f", "-l", "9", out_tsv))
  file.rename(paste0(out_tsv, ".gz"), out_bgz)
  system2(tabix, c("-s", "2", "-b", "3", "-e", "3", "-S", "1", "-f", out_bgz))
  cat(sprintf("  indexed: %s + %s.tbi\n", out_bgz, out_bgz))
}

# ============== (1) Native FG K11_PARODON_OPER ==============
cfg_in <- cfg$data$gwas$finngen_r12$parodon_oper
out_bgz <- cfg$processed$finngen_parodon_oper
cat(sprintf("\n=== [parodon_oper] %s ===\n", cfg_in$label))
cat(sprintf("Input: %s   Output: %s\n", cfg_in$path, out_bgz))

if (!file.exists(cfg_in$path)) {
  cat("  SKIP: native FG file not yet downloaded\n")
} else {
  x <- fread(cfg_in$path, sep = "\t", showProgress = FALSE)
  cat(sprintf("  rows: %d   cols: %s\n", nrow(x), paste(names(x), collapse = ", ")))
  setnames(x,
           old = c("#chrom","pos","ref","alt","rsids","pval","beta","sebeta","af_alt"),
           new = c("chr","pos","other_allele","effect_allele","rsids","pval","beta","se","eaf"))
  x[, SNP := ifelse(rsids == "" | is.na(rsids),
                    sprintf("chr%s:%d:%s:%s", chr, pos, other_allele, effect_allele),
                    rsids)]
  x[, SNP := sub(",.*$", "", SNP)]
  n_eff <- as.integer(round(4 / (1/as.numeric(cfg_in$n_cases) + 1/as.numeric(cfg_in$n_controls))))
  x[, N := n_eff]
  x[, chr := ifelse(startsWith(as.character(chr), "chr"),
                    as.character(chr), paste0("chr", chr))]
  keep <- c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N")
  x <- x[, ..keep]
  setorder(x, chr, pos)
  out_tsv <- sub("\\.bgz$", "", out_bgz)
  fwrite(x, out_tsv, sep = "\t", quote = FALSE)
  cat(sprintf("  Neff=%d  rows=%d\n", n_eff, nrow(x)))
  bgzip_index(out_tsv, out_bgz)
}

# ============== (2) 3-way meta K11_PARODON_OPER ==============
cfg_in <- cfg$data$gwas$finngen_r12$parodon_oper_meta
out_bgz <- cfg$processed$meta_parodon_oper
cat(sprintf("\n=== [parodon_oper_meta] %s ===\n", cfg_in$label))
cat(sprintf("Input: %s   Output: %s\n", cfg_in$path, out_bgz))

if (!file.exists(cfg_in$path)) {
  cat("  SKIP: 3-way meta file not yet downloaded\n")
} else {
  x <- fread(cfg_in$path, sep = "\t", showProgress = FALSE,
             select = c("#CHR","POS","REF","ALT","SNP","rsid",
                        "all_inv_var_meta_beta","all_inv_var_meta_sebeta",
                        "all_inv_var_meta_p","all_meta_N",
                        "fg_af_alt","MVP_EUR_af_alt","ukbb_af_alt"))
  cat(sprintf("  rows: %d   cols loaded: %s\n",
              nrow(x), paste(names(x), collapse = ", ")))
  # rename
  setnames(x,
           old = c("#CHR","POS","REF","ALT","all_inv_var_meta_beta","all_inv_var_meta_sebeta",
                   "all_inv_var_meta_p","all_meta_N","rsid"),
           new = c("chr","pos","other_allele","effect_allele","beta","se","pval","N","rsid_col"))
  # SNP id: use rsid if available else chr:pos:ref:alt
  x[, SNP := ifelse(rsid_col == "" | is.na(rsid_col),
                    sprintf("chr%s:%d:%s:%s", chr, pos, other_allele, effect_allele),
                    rsid_col)]
  # eaf: prefer fg_af_alt (largest cohort EUR), fallback to MVP_EUR_af_alt then ukbb_af_alt
  x[, eaf := fg_af_alt]
  x[is.na(eaf), eaf := MVP_EUR_af_alt]
  x[is.na(eaf), eaf := ukbb_af_alt]
  x[, chr := ifelse(startsWith(as.character(chr), "chr"),
                    as.character(chr), paste0("chr", chr))]
  # filter rows with missing essential columns
  before <- nrow(x)
  x <- x[!is.na(beta) & !is.na(se) & !is.na(pval) & se > 0]
  cat(sprintf("  after dropping NA beta/se/pval: %d (removed %d)\n", nrow(x), before - nrow(x)))
  keep <- c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N")
  x <- x[, ..keep]
  setorder(x, chr, pos)
  out_tsv <- sub("\\.bgz$", "", out_bgz)
  fwrite(x, out_tsv, sep = "\t", quote = FALSE)
  cat(sprintf("  median N: %s   total cases (manifest): %s   rows=%d\n",
              format(median(x$N, na.rm = TRUE), big.mark=","),
              format(cfg_in$n_cases, big.mark=","), nrow(x)))
  bgzip_index(out_tsv, out_bgz)
}

cat("\nDone.\n")
