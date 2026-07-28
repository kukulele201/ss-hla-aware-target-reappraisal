#!/usr/bin/env Rscript
# 02_coloc_eqtlgen_ss.R
# Coloc: eQTLGen full cis-region (dense) × FinnGen Sjögren's syndrome
# Adapted from 02_coloc_eqtlgen_full.R (perio project)
#
# D1 = per-hub full-cis cache (data/processed/eqtlgen_full_cis_hg38/<gene>_cis_hg38.tsv.gz)
#      dense_coloc_input=TRUE (all tested SNPs, not significant-only)
# D2 = SS bgz (chr-prefixed tabix; type="cc"; s from ss_outcome_meta.tsv)
# Harmonize via harmonize_pair()
# Pass: PP_H4 >= 0.8 AND PP_H4/PP_H3 >= 5
# dir_consistent = sign(beta_out_aligned/beta_exp_aligned at lead SNP) == sign(MR beta)
#
# Output: results/coloc/ss_ifn_hubs_coloc.tsv

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(yaml)
})

ROOT <- Sys.getenv("SS_ROOT", "/mnt/data3t/ss综合征")
setwd(ROOT)
source("scripts/utils/config_loader.R")
source("scripts/utils/harmonize_pair.R")
cfg <- load_config("config.yaml", root = ROOT)

TABIX    <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
SS_BGZ   <- cfg$processed$finngen_primary
CACHE_DIR <- cfg$data$eqtl$eqtlgen$full_region_cache
MR_FILE  <- file.path(ROOT, "results/eqtl_mr/ss_ifn_hubs.tsv")
OUT_FILE <- file.path(ROOT, "results/coloc/ss_ifn_hubs_coloc.tsv")

stopifnot(file.exists(SS_BGZ))
stopifnot(file.exists(MR_FILE))
dir.create(dirname(OUT_FILE), showWarnings = FALSE, recursive = TRUE)

# Read outcome meta (s = n_cases / n_total)
meta_file <- file.path(ROOT, "results/audit/ss_outcome_meta.tsv")
stopifnot(file.exists(meta_file))
meta <- fread(meta_file)
Nout <- meta$n_total[1]
Sout <- meta$s[1]
cat(sprintf("SS outcome: N=%d  s=%.6f\n", Nout, Sout))

HUB_GENES <- cfg$targets$ifn_hub_genes
PP_H4_THR   <- cfg$params$coloc_pp_h4_thr      # 0.8
PP_H4_RATIO <- cfg$params$coloc_pp_h4_ratio    # 5
MAF_LO      <- cfg$params$palindrome_maf_lo     # 0.42
MAF_HI      <- cfg$params$palindrome_maf_hi     # 0.58
MIN_SNP     <- 50L

# Read MR results for direction check
mr_res <- fread(MR_FILE)
cat(sprintf("MR results loaded: %d rows\n", nrow(mr_res)))

# ---------- SS tabix helper ----------
query_ss <- function(chr, pos_lo, pos_hi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr", "", chr), pos_lo, pos_hi)
  txt <- tryCatch(system2(TABIX, c(SS_BGZ, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt,
        col.names = c("SNP","chr","pos","effect_allele","other_allele",
                      "eaf","beta","se","pval","N"),
        showProgress = FALSE)
}

# ---------- Main loop ----------
all_rows <- list()

for (gene in HUB_GENES) {
  cat(sprintf("\n=== %s ===\n", gene))

  cache_file <- file.path(CACHE_DIR, paste0(gene, "_cis_hg38.tsv.gz"))
  if (!file.exists(cache_file)) {
    cat(sprintf("  Cache file missing: %s — skip\n", cache_file))
    all_rows[[gene]] <- data.table(
      gene = gene, n_snp = 0L,
      PP_H0 = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_,
      PP_H3 = NA_real_, PP_H4 = NA_real_,
      pass = FALSE, dir_consistent = NA,
      dense_coloc_input = TRUE,
      skip_reason = "cache_missing"
    )
    next
  }

  # Load D1 (full-cis dense cache, hg38)
  d1 <- tryCatch(fread(cache_file, showProgress = FALSE),
                 error = function(e) NULL)
  if (is.null(d1) || !nrow(d1)) {
    cat(sprintf("  Empty cache for %s — skip\n", gene))
    all_rows[[gene]] <- data.table(
      gene = gene, n_snp = 0L,
      PP_H0 = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_,
      PP_H3 = NA_real_, PP_H4 = NA_real_,
      pass = FALSE, dir_consistent = NA,
      dense_coloc_input = TRUE,
      skip_reason = "empty_cache"
    )
    next
  }
  cat(sprintf("  D1 (eQTLGen dense cis hg38): %d SNPs\n", nrow(d1)))

  # D1 must have beta_e, se_e (varbeta_e), MAF, chr, pos
  stopifnot(all(c("beta_e","se_e","MAF","chr","pos","effect_allele","other_allele","eaf") %in% names(d1)))

  # Query D2: SS outcome in the cis window
  chr_q  <- d1$chr[1]
  pos_lo <- min(d1$pos)
  pos_hi <- max(d1$pos)
  cat(sprintf("  Querying SS: %s:%d-%d\n", chr_q, pos_lo, pos_hi))
  d2 <- query_ss(chr_q, pos_lo, pos_hi)
  if (is.null(d2) || !nrow(d2)) {
    cat(sprintf("  No SS outcome data in region — skip\n"))
    all_rows[[gene]] <- data.table(
      gene = gene, n_snp = NA_integer_,
      PP_H0 = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_,
      PP_H3 = NA_real_, PP_H4 = NA_real_,
      pass = FALSE, dir_consistent = NA,
      dense_coloc_input = TRUE,
      skip_reason = "no_ss_data"
    )
    next
  }
  stopifnot(nrow(d2) > 0)
  cat(sprintf("  D2 (SS outcome): %d SNPs\n", nrow(d2)))

  # ---------- Harmonize via harmonize_pair ----------
  exp_tbl <- d1[, .(
    chr = sub("^chr", "", chr), pos = as.integer(pos),
    effect_allele = toupper(effect_allele),
    other_allele  = toupper(other_allele),
    beta = beta_e, se = se_e,
    eaf  = eaf
  )]
  out_tbl <- d2[, .(
    chr = sub("^chr", "", chr), pos = as.integer(pos),
    effect_allele = toupper(effect_allele),
    other_allele  = toupper(other_allele),
    beta = beta, se = se, eaf = eaf, pval = pval
  )]

  harm <- tryCatch(
    harmonize_pair(exp_tbl, out_tbl, maf_lo = MAF_LO, maf_hi = MAF_HI),
    error = function(e) NULL
  )
  if (is.null(harm) || !nrow(harm)) {
    cat(sprintf("  Harmonization failed or no shared SNPs\n"))
    all_rows[[gene]] <- data.table(
      gene = gene, n_snp = 0L,
      PP_H0 = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_,
      PP_H3 = NA_real_, PP_H4 = NA_real_,
      pass = FALSE, dir_consistent = NA,
      dense_coloc_input = TRUE,
      skip_reason = "no_harmonized_snps"
    )
    next
  }
  cat(sprintf("  Harmonized SNPs: %d (actions: %s)\n",
              nrow(harm),
              paste(names(table(harm$harm_action)),
                    table(harm$harm_action), sep = "=", collapse = ", ")))

  if (nrow(harm) < MIN_SNP) {
    cat(sprintf("  Too few shared SNPs (%d < %d) — skip coloc\n", nrow(harm), MIN_SNP))
    all_rows[[gene]] <- data.table(
      gene = gene, n_snp = nrow(harm),
      PP_H0 = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_,
      PP_H3 = NA_real_, PP_H4 = NA_real_,
      pass = FALSE, dir_consistent = NA,
      dense_coloc_input = TRUE,
      skip_reason = sprintf("too_few_snps_%d", nrow(harm))
    )
    next
  }

  # Remove any remaining NAs in key coloc columns
  harm <- harm[!is.na(beta_e) & !is.na(se_e) & se_e > 0 &
               !is.na(beta_o) & !is.na(se_o) & se_o > 0 &
               !is.na(eaf_e)]
  harm[, MAF_e := pmin(eaf_e, 1 - eaf_e)]
  harm <- harm[MAF_e > 0 & MAF_e < 1]
  if (!nrow(harm)) {
    cat(sprintf("  No valid rows after NA/MAF filter\n"))
    all_rows[[gene]] <- data.table(
      gene = gene, n_snp = 0L,
      PP_H0 = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_,
      PP_H3 = NA_real_, PP_H4 = NA_real_,
      pass = FALSE, dir_consistent = NA,
      dense_coloc_input = TRUE,
      skip_reason = "no_valid_rows"
    )
    next
  }

  # Deduplicate by position (keep first)
  harm <- harm[!duplicated(paste(chr_e, pos_e))]

  # Build coloc datasets
  # D1: eQTLGen (quantitative trait)
  D1 <- list(
    beta    = harm$beta_e,
    varbeta = harm$se_e^2,
    snp     = harm$key,
    N       = cfg$data$eqtl$eqtlgen$N,   # 31684
    MAF     = harm$MAF_e,
    type    = "quant",
    sdY     = 1
  )
  # D2: SS outcome (case-control)
  harm[, MAF_o := pmin(eaf_o, 1 - eaf_o)]
  D2 <- list(
    beta    = harm$beta_o,
    varbeta = harm$se_o^2,
    snp     = harm$key,
    N       = Nout,
    s       = Sout,
    type    = "cc",
    MAF     = harm$MAF_o
  )

  coloc_res <- tryCatch(
    suppressMessages(coloc.abf(D1, D2)),
    error = function(e) {
      cat(sprintf("  coloc.abf error: %s\n", conditionMessage(e)))
      NULL
    }
  )
  if (is.null(coloc_res)) {
    all_rows[[gene]] <- data.table(
      gene = gene, n_snp = nrow(harm),
      PP_H0 = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_,
      PP_H3 = NA_real_, PP_H4 = NA_real_,
      pass = FALSE, dir_consistent = NA,
      dense_coloc_input = TRUE,
      skip_reason = "coloc_error"
    )
    next
  }

  PP_H4 <- coloc_res$summary[["PP.H4.abf"]]
  PP_H3 <- coloc_res$summary[["PP.H3.abf"]]
  PP_H0 <- coloc_res$summary[["PP.H0.abf"]]
  PP_H1 <- coloc_res$summary[["PP.H1.abf"]]
  PP_H2 <- coloc_res$summary[["PP.H2.abf"]]

  pass <- !is.na(PP_H4) && !is.na(PP_H3) && PP_H4 >= PP_H4_THR &&
          (PP_H3 == 0 || PP_H4 / PP_H3 >= PP_H4_RATIO)

  # Direction check: sign(beta_out / beta_exp) at lead SNP vs sign(MR beta)
  mr_beta_gene <- mr_res[gene == get("gene"), b][1]  # use the loop variable, not the column-vs-column NSE

  # lead SNP = max PP.SNP.H4 in the results table
  snp_tbl <- as.data.table(coloc_res$results)
  if (nrow(snp_tbl) > 0 && "SNP.PP.H4" %in% names(snp_tbl)) {
    lead_idx <- which.max(snp_tbl$SNP.PP.H4)
    lead_snp <- snp_tbl$snp[lead_idx]
    harm_lead <- harm[key == lead_snp]
    if (nrow(harm_lead) == 1L && !is.na(mr_beta_gene)) {
      ratio_sign <- sign(harm_lead$beta_o / harm_lead$beta_e)
      dir_consistent <- (ratio_sign == sign(mr_beta_gene))
    } else {
      dir_consistent <- NA
    }
  } else {
    dir_consistent <- NA
  }

  tag <- if (PP_H4 >= 0.8) "*** HIGH-CONFIDENCE COLOC ***" else
         if (PP_H4 >= 0.5) "** suggestive **" else
         if (PP_H3 >= 0.8) "(LD contamination)" else ""
  cat(sprintf("  PP.H4=%.3f  PP.H3=%.3f  n=%d  pass=%s  dir=%s  %s\n",
              PP_H4, PP_H3, nrow(harm), pass,
              ifelse(is.na(dir_consistent), "NA", dir_consistent), tag))

  all_rows[[gene]] <- data.table(
    gene              = gene,
    n_snp             = nrow(harm),
    PP_H0             = PP_H0,
    PP_H1             = PP_H1,
    PP_H2             = PP_H2,
    PP_H3             = PP_H3,
    PP_H4             = PP_H4,
    pass              = pass,
    dir_consistent    = dir_consistent,
    dense_coloc_input = TRUE,
    skip_reason       = ""
  )
}

# Collate
res <- rbindlist(all_rows, fill = TRUE)

fwrite(res, OUT_FILE, sep = "\t")
cat(sprintf("\n=== Coloc results written: %s ===\n", OUT_FILE))
print(res[, .(gene, n_snp, PP_H3 = round(PP_H3, 3), PP_H4 = round(PP_H4, 3),
              pass, dir_consistent)])

cat("\nHigh-confidence coloc (PP.H4>=0.8 & ratio>=5):\n")
if (any(res$pass, na.rm = TRUE)) {
  print(res[pass == TRUE])
} else {
  cat("  (none)\n")
}
cat("Done: 02_coloc_eqtlgen_ss.R\n")
