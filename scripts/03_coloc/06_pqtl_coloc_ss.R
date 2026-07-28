#!/usr/bin/env Rscript
# 06_pqtl_coloc_ss.R  — Stage 2.2a: cis-pQTL × Sjögren syndrome coloc
#
# Adapted from 06_pqtl_coloc.R (perio version) for the SS project.
# Uses FULL UKB-PPP discovery cis-region sumstats (dense, never significant-only).
# Single SS endpoint: cfg$processed$finngen_primary (FinnGen R12 M13_SJOGREN).
# Outcome N/s read from results/audit/ss_outcome_meta.tsv (never hardcoded).
#
# Env vars (required):
#   GENE_SYM        e.g. CD40
#   GENE_CHR        e.g. 20
#   GENE_TSS_HG38   e.g. 46118316
#   PQTL_DIR        path to UKB-PPP full discovery dir for this protein
#   WIN_BP          cis window half-width in bp (default: cfg$params$cis_window_kb*1000 = 1e6)
#   SS_ROOT         project root (default: /mnt/data3t/ss综合征)
#
# UKB-PPP discovery file schema (space-sep, hg38 native):
#   CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA
#   BETA per ALLELE1 (alt); LOG10P = -log10 p

suppressPackageStartupMessages({
  library(data.table); library(coloc); library(yaml)
})

# ---- Project root & config ----
SS_ROOT <- Sys.getenv("SS_ROOT", "/mnt/data3t/ss综合征")
setwd(SS_ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = SS_ROOT)
source("scripts/utils/harmonize_pair.R")

# ---- Env vars ----
GENE_SYM      <- Sys.getenv("GENE_SYM")
GENE_CHR      <- Sys.getenv("GENE_CHR")
GENE_TSS_HG38 <- as.integer(Sys.getenv("GENE_TSS_HG38", "0"))
PQTL_DIR      <- Sys.getenv("PQTL_DIR")
WIN           <- as.integer(Sys.getenv("WIN_BP", as.character(cfg$params$cis_window_kb * 1000L)))

if (!nzchar(GENE_SYM)) stop("set GENE_SYM env var")
if (!nzchar(GENE_CHR)) stop("set GENE_CHR env var")
stopifnot(GENE_TSS_HG38 > 0)
stopifnot(dir.exists(PQTL_DIR))

cat(sprintf("=== %s pQTL coloc SS  (chr%s:%d ±%d kb) ===\n",
            GENE_SYM, GENE_CHR, GENE_TSS_HG38, WIN/1000L))

# ---- Outcome N/s from audit file (never hardcoded) ----
META_FILE <- "results/audit/ss_outcome_meta.tsv"
stopifnot(file.exists(META_FILE))
meta <- fread(META_FILE)
Ncase <- meta$n_cases[1]
Nout  <- meta$n_total[1]
Sout  <- meta$s[1]
cat(sprintf("Outcome: Ncase=%d  Ntotal=%d  s=%.6f\n", Ncase, Nout, Sout))

# ---- MR betas for direction check ----
MR_FILE <- "results/mr/ss_pqtl_mr.tsv"
stopifnot(file.exists(MR_FILE))
mr <- fread(MR_FILE)
# CRITICAL: avoid NSE trap — use local variable, NOT mr[gene==GENE_SYM, ...]
# (comparing column to itself gives all-TRUE). Use string variable g.
g <- GENE_SYM
mr_b <- mr[Gene == g, b]
if (length(mr_b) == 0) {
  warning(sprintf("Gene %s not found in MR table (Gene column). Trying 'gene' column.", g))
  if ("gene" %in% names(mr)) {
    mr_b <- mr[gene == g, b]
  }
}
if (length(mr_b) == 0) stop(sprintf("MR beta not found for gene: %s", g))
mr_b <- mr_b[1]
mr_dir_val <- sign(mr_b)
cat(sprintf("MR beta for %s: %.4f  (dir=%+d)\n", GENE_SYM, mr_b, mr_dir_val))

# ---- Load UKB-PPP discovery file ----
PQTL_FILE <- list.files(PQTL_DIR,
                         pattern = sprintf("^discovery_chr%s_.*gz$", GENE_CHR),
                         full.names = TRUE)[1]
stopifnot(file.exists(PQTL_FILE))
cat(sprintf("UKB-PPP file: %s\n", PQTL_FILE))

pq <- fread(cmd = sprintf("zcat '%s'", PQTL_FILE), sep = " ", showProgress = FALSE)
cat(sprintf("  total chr%s rows: %d\n", GENE_CHR, nrow(pq)))

pq <- pq[GENPOS >= (GENE_TSS_HG38 - WIN) & GENPOS <= (GENE_TSS_HG38 + WIN)]
cat(sprintf("  cis rows (±%d kb): %d\n", WIN/1000L, nrow(pq)))

pq[, MAF := pmin(A1FREQ, 1 - A1FREQ)]
pq <- pq[INFO >= 0.7 & MAF > 0.005]
cat(sprintf("  after INFO>=0.7 & MAF>0.005: %d\n", nrow(pq)))

# Dedup by position+allele-pair
pq[, ak := pmin(ALLELE0, ALLELE1)]
pq[, bk := pmax(ALLELE0, ALLELE1)]
pq <- pq[order(-LOG10P)][!duplicated(paste(GENPOS, ak, bk, sep = "_"))]
N_pqtl <- as.integer(median(pq$N, na.rm = TRUE))
cat(sprintf("  after dedup: %d rows  median N=%d\n", nrow(pq), N_pqtl))
cat(sprintf("  Top pQTL SNP: chr%s:%d  BETA=%.3f  LOG10P=%.1f\n",
            GENE_CHR,
            pq[which.max(LOG10P), GENPOS],
            pq[which.max(LOG10P), BETA],
            pq[which.max(LOG10P), LOG10P]))

# ---- tabix helper ----
TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
BGZ   <- cfg$processed$finngen_primary

query_fg <- function(bgz, chr, plo, phi) {
  # Outcome bgz is chr-prefixed; query must be chr-prefixed
  reg <- sprintf("chr%s:%d-%d", sub("^chr", "", as.character(chr)), plo, phi)
  txt <- tryCatch(system2(TABIX, c(bgz, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt, sep = "\t",
        col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

cat(sprintf("\n=== Endpoint: SS (M13_SJOGREN) ===\n"))
out <- query_fg(BGZ, GENE_CHR, GENE_TSS_HG38 - WIN, GENE_TSS_HG38 + WIN)
stopifnot(!is.null(out) && nrow(out) > 0)   # hard error if chr-prefix mismatch causes empty query
cat(sprintf("  FinnGen rows: %d\n", nrow(out)))

# ---- Harmonize using shared utility ----
# Build exposure data.table in harmonize_pair() format
exp_dt <- pq[, .(chr = GENE_CHR,
                  pos = GENPOS,
                  effect_allele = ALLELE1,
                  other_allele  = ALLELE0,
                  beta = BETA,
                  se   = SE,
                  eaf  = A1FREQ,
                  varbeta_p = SE^2,
                  MAF_p = MAF,
                  LOG10P = LOG10P)]

out_dt <- out[, .(chr = sub("^chr","",as.character(chr)),
                   pos = as.integer(pos),
                   effect_allele = effect_allele,
                   other_allele  = other_allele,
                   beta = beta,
                   se   = se,
                   eaf  = eaf,
                   pval = pval,
                   SNP  = SNP)]

merged <- harmonize_pair(exp_dt, out_dt,
                          maf_lo = cfg$params$palindrome_maf_lo,
                          maf_hi = cfg$params$palindrome_maf_hi)
cat(sprintf("  After harmonize_pair: %d shared SNPs\n", nrow(merged)))
cat(sprintf("  harm_action breakdown: %s\n",
            paste(names(table(merged$harm_action)),
                  table(merged$harm_action), sep = "=", collapse = "; ")))

# Rename pval (no suffix on pval since it's only in outcome; harmonize_pair keeps it as-is)
# If pval_o column doesn't exist, map pval -> pval_o for consistent downstream use
if (!"pval_o" %in% names(merged) && "pval" %in% names(merged)) {
  setnames(merged, "pval", "pval_o")
}

# Dedup by key (multiallelic sites can create duplicates after merge)
n_before_dedup <- nrow(merged)
merged <- merged[order(pval_o)][!duplicated(key)]   # keep most significant SS SNP per position
if (nrow(merged) < n_before_dedup) {
  cat(sprintf("  Dedup by key: removed %d duplicates -> %d SNPs\n",
              n_before_dedup - nrow(merged), nrow(merged)))
}

# Outcome
result_row <- NULL
if (nrow(merged) < 50) {
  cat(sprintf("  WARNING: only %d shared SNPs — recording coloc_status=too_few_snps\n", nrow(merged)))
  result_row <- data.table(
    gene = GENE_SYM,
    source = sprintf("UKB-PPP_full_chr%s", GENE_CHR),
    role   = "primary",
    n_snp  = nrow(merged),
    PP_H0  = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_,
    PP_H3  = NA_real_, PP_H4 = NA_real_,
    pass   = FALSE,
    lead_ratio_dir  = NA_integer_,
    mr_dir          = mr_dir_val,
    dir_consistent  = NA,
    dense_coloc_input = TRUE,
    coloc_status    = "too_few_snps"
  )
} else {
  cat(sprintf("  top SS p in region: %.2g\n", min(merged$pval_o, na.rm = TRUE)))

  D1 <- list(
    beta    = merged$beta_e,
    varbeta = merged$se_e^2,
    snp     = merged$key,
    N       = N_pqtl,
    MAF     = pmin(merged$eaf_e, 1 - merged$eaf_e),
    type    = "quant",
    sdY     = 1
  )
  D2 <- list(
    beta    = merged$beta_o,
    varbeta = merged$se_o^2,
    snp     = merged$key,
    N       = Nout,
    s       = Sout,
    type    = "cc",
    MAF     = pmin(merged$eaf_o, 1 - merged$eaf_o)
  )

  res <- tryCatch(suppressMessages(coloc.abf(D1, D2)),
                  error = function(e) {
                    cat("  coloc error:", conditionMessage(e), "\n"); NULL
                  })

  if (is.null(res)) {
    result_row <- data.table(
      gene = GENE_SYM,
      source = sprintf("UKB-PPP_full_chr%s", GENE_CHR),
      role   = "primary",
      n_snp  = nrow(merged),
      PP_H0  = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_,
      PP_H3  = NA_real_, PP_H4 = NA_real_,
      pass   = FALSE,
      lead_ratio_dir  = NA_integer_,
      mr_dir          = mr_dir_val,
      dir_consistent  = NA,
      dense_coloc_input = TRUE,
      coloc_status    = "coloc_error"
    )
  } else {
    h4 <- res$summary[["PP.H4.abf"]]
    h3 <- res$summary[["PP.H3.abf"]]
    pass_flag <- (h4 >= cfg$params$coloc_pp_h4_thr) &
                 (h3 == 0 | (h4 / h3 >= cfg$params$coloc_pp_h4_ratio))

    tag <- ""
    if (h4 >= 0.8)      tag <- "  *** HIGH-CONFIDENCE coloc ***"
    else if (h4 >= 0.5) tag <- "  ** suggestive **"
    cat(sprintf("  PP.H0=%.4f H1=%.4f H2=%.4f H3=%.4f  PP.H4=%.4f%s\n",
                res$summary[["PP.H0.abf"]], res$summary[["PP.H1.abf"]],
                res$summary[["PP.H2.abf"]], h3, h4, tag))

    # Direction check: at the coloc lead SNP, sign(beta_out_aligned / beta_exp_aligned)
    # Both betas are already aligned by harmonize_pair (beta_o was flipped where needed)
    res_snps <- as.data.table(res$results)
    lead_key <- res_snps[which.max(SNP.PP.H4), snp]
    lead_row  <- merged[key == lead_key]
    if (nrow(lead_row) == 1) {
      lead_ratio_dir_val <- sign(lead_row$beta_o / lead_row$beta_e)
    } else {
      warning("lead SNP not found in merged table — using overall sign of top SS/pQTL betas")
      top_pqtl <- merged[which.max(abs(beta_e))]
      lead_ratio_dir_val <- sign(top_pqtl$beta_o / top_pqtl$beta_e)
    }
    dir_consistent_val <- (lead_ratio_dir_val == mr_dir_val)
    cat(sprintf("  lead_ratio_dir=%+d  mr_dir=%+d  dir_consistent=%s\n",
                lead_ratio_dir_val, mr_dir_val, dir_consistent_val))

    result_row <- data.table(
      gene   = GENE_SYM,
      source = sprintf("UKB-PPP_full_chr%s", GENE_CHR),
      role   = "primary",
      n_snp  = nrow(merged),
      PP_H0  = res$summary[["PP.H0.abf"]],
      PP_H1  = res$summary[["PP.H1.abf"]],
      PP_H2  = res$summary[["PP.H2.abf"]],
      PP_H3  = h3,
      PP_H4  = h4,
      pass   = pass_flag,
      lead_ratio_dir  = lead_ratio_dir_val,
      mr_dir          = mr_dir_val,
      dir_consistent  = dir_consistent_val,
      dense_coloc_input = TRUE,
      coloc_status    = "ok"
    )
  }
}

# ---- Per-gene table ----
out_tsv_gene <- sprintf("results/tables/pqtl_coloc_%s.tsv", tolower(GENE_SYM))
fwrite(result_row, out_tsv_gene, sep = "\t")
cat(sprintf("\nSaved per-gene: %s\n", out_tsv_gene))

# ---- Append to combined SS coloc table ----
COMBINED_TSV <- "results/coloc/ss_pqtl_coloc.tsv"
if (!file.exists(COMBINED_TSV)) {
  fwrite(result_row, COMBINED_TSV, sep = "\t")
} else {
  existing <- fread(COMBINED_TSV)
  # Remove any previous rows for this gene+role to allow re-runs
  existing <- existing[!(gene == GENE_SYM & role == "primary")]
  combined <- rbindlist(list(existing, result_row), fill = TRUE)
  fwrite(combined, COMBINED_TSV, sep = "\t")
}
cat(sprintf("Appended to combined: %s\n", COMBINED_TSV))
cat(sprintf("\n=== %s DONE ===\n", GENE_SYM))
