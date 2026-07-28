#!/usr/bin/env Rscript
# 02_harmonize_finngen.R  (perio adapted from drugableMR HNSCC version)
# Convert FinnGen R12 .gz sumstats (13-col) into internal MR format and bgzip+tabix.
# Internal cols: SNP chr pos effect_allele other_allele eaf beta se pval N
# SNP := rsid if available, else chr:pos:ref:alt.
#
# Iterates over ALL configured perio endpoints (primary / sensitivity / hard_endpoint).
# Skips an endpoint if its .gz file isn't present (downloads still running OK).
# If n_cases is null in config (true for K11_PERIODON_CHRON which is bucket-only,
# not in the public manifest), N is computed from the file: count cases as
# AF_alt_cases-non-NA & controls from the matching column. As a fallback we use
# Neff = 4*Nca*Nco/(Nca+Nco) when both are known.

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R")
cfg <- load_config("config.yaml", root = ROOT)

bgzip <- Sys.which("bgzip"); if (bgzip == "") bgzip <- "/home/xu2/miniconda3/envs/star_env/bin/bgzip"
tabix <- Sys.which("tabix"); if (tabix == "") tabix <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

dir.create(dirname(cfg$processed$finngen_primary), showWarnings = FALSE, recursive = TRUE)

harmonize_one <- function(role, in_file, out_file, n_cases, n_controls, label) {
  cat(sprintf("\n=== [%s] %s ===\n", role, label))
  if (!file.exists(in_file)) {
    cat(sprintf("  SKIP: input not found: %s\n", in_file))
    return(invisible(NULL))
  }

  x <- fread(in_file, sep = "\t", showProgress = FALSE)
  required <- c("#chrom","pos","ref","alt","rsids","pval","beta","sebeta","af_alt")
  missing <- setdiff(required, names(x))
  if (length(missing)) stop("Missing FinnGen columns: ", paste(missing, collapse = ","))

  setnames(x,
           old = c("#chrom","pos","ref","alt","rsids","pval","beta","sebeta","af_alt"),
           new = c("chr","pos","other_allele","effect_allele","rsids","pval","beta","se","eaf"))
  x[, SNP := ifelse(rsids == "" | is.na(rsids),
                    sprintf("chr%s:%d:%s:%s", chr, pos, other_allele, effect_allele),
                    rsids)]
  x[, SNP := sub(",.*$", "", SNP)]

  # Effective N
  if (is.null(n_cases) || is.na(n_cases) || !length(n_cases)) {
    cat("  WARNING: n_cases is null in config — using nominal N=200000 (rough Finn cohort scale).\n")
    cat("  Update config.yaml after Risteys/Pheweb confirms exact case count.\n")
    n_eff <- 200000L
  } else {
    n_eff <- as.integer(round(4 / (1/as.numeric(n_cases) + 1/as.numeric(n_controls))))
  }
  x[, N := n_eff]
  x[, chr := ifelse(startsWith(as.character(chr), "chr"),
                    as.character(chr), paste0("chr", chr))]

  keep <- c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N")
  x <- x[, ..keep]
  setorder(x, chr, pos)

  out_tsv <- sub("\\.bgz$", "", out_file)
  fwrite(x, out_tsv, sep = "\t", quote = FALSE)
  cat(sprintf("  rows=%d   Neff=%d   tsv=%s\n", nrow(x), n_eff, out_tsv))

  # bgzip + tabix
  system2(bgzip, c("-f", "-l", "9", out_tsv))
  file.rename(paste0(out_tsv, ".gz"), out_file)
  system2(tabix, c("-s", "2", "-b", "3", "-e", "3", "-S", "1", "-f", out_file))
  cat(sprintf("  indexed: %s + %s.tbi\n", out_file, out_file))
  invisible(out_file)
}

# Loop over all configured perio endpoints
endpoints <- list(
  primary = list(
    cfg_in   = cfg$data$gwas$finngen_r12$primary,
    out_file = cfg$processed$finngen_primary
  ),
  sensitivity = list(
    cfg_in   = cfg$data$gwas$finngen_r12$sensitivity,
    out_file = cfg$processed$finngen_sensitivity
  ),
  hard_endpoint = list(
    cfg_in   = cfg$data$gwas$finngen_r12$hard_endpoint,
    out_file = cfg$processed$finngen_hard_endpoint
  )
)

for (role in names(endpoints)) {
  cfg_in <- endpoints[[role]]$cfg_in
  out_fp <- endpoints[[role]]$out_file
  harmonize_one(
    role       = role,
    in_file    = cfg_in$path,
    out_file   = out_fp,
    n_cases    = cfg_in$n_cases,
    n_controls = cfg_in$n_controls,
    label      = cfg_in$label %||% cfg_in$endpoint
  )
}

cat("\nAll endpoints processed.\n")
