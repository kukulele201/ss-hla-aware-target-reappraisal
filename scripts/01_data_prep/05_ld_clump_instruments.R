#!/usr/bin/env Rscript
# 05_ld_clump_instruments.R
# LD-clump each gene's all-cis eQTL instrument set using 1000G EUR and local PLINK.
# Writes instruments_all_clumped/{source}/GENE.tsv + updates a _clumped manifest.
# This replaces the "all-cis dense" instruments (LD pseudoreplicated) with
# statistically independent IVs for trustworthy IVW / Egger / weighted-median MR.

suppressPackageStartupMessages({
  library(data.table); library(ieugwasr)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

PLINK_BIN  <- file.path(cfg$project$root, "data/reference/plink/plink")
BFILE      <- file.path(cfg$project$root, "data/reference/1000G_EUR/EUR")
stopifnot(file.exists(PLINK_BIN),
          file.exists(paste0(BFILE, ".bim")))

r2_thr <- cfg$params$clump_r2
kb_thr <- cfg$params$clump_kb
p_thr  <- cfg$params$iv_pval_threshold

out_root <- cfg$processed$instruments_dir
man <- fread(file.path(out_root, "instruments_manifest.tsv"))

sources <- unique(man$source)
for (s in sources) {
  for (suf in c("instruments_all_clumped","instruments_top_clumped")) {
    dir.create(file.path(out_root, suf, s), recursive = TRUE, showWarnings = FALSE)
  }
}

clump_gene <- function(df, symbol) {
  if (!nrow(df)) return(df[0])
  # ld_clump uses rsid-keyed DF; if SNP is not rsid (GTEx), skip (handled elsewhere)
  n_rs <- sum(grepl("^rs", df$SNP))
  if (n_rs / nrow(df) < 0.5) return(NULL)  # caller handles GTEx differently
  input <- data.frame(rsid = df$SNP, pval = df$pval,
                      id = rep(symbol, nrow(df)))
  kept <- tryCatch(
    ld_clump(
      dat        = input,
      clump_r2   = r2_thr,
      clump_kb   = kb_thr,
      pop        = "EUR",
      plink_bin  = PLINK_BIN,
      bfile      = BFILE
    ),
    error = function(e) { message("    clump err ", symbol, ": ",
                                  conditionMessage(e)); NULL }
  )
  if (is.null(kept) || !nrow(kept)) return(df[0])
  df[SNP %in% kept$rsid]
}

new_man <- list()
for (src_nm in sources) {
  cat(sprintf("\n=== %s ===\n", src_nm))
  man_s <- man[source == src_nm]
  if (src_nm != "eqtlgen") {
    cat(sprintf("  skipping %s — non-rsid SNPs, handle in GTEx-specific step\n", src_nm))
    next
  }
  for (i in seq_len(nrow(man_s))) {
    row <- man_s[i]
    fin <- file.path(cfg$project$root, row$path_all)
    if (!file.exists(fin)) next
    df  <- fread(fin)
    if (!nrow(df)) next
    df_cl <- clump_gene(df, row$symbol)
    if (is.null(df_cl) || !nrow(df_cl)) next
    out_all <- file.path(out_root, "instruments_all_clumped", src_nm, paste0(row$symbol, ".tsv"))
    fwrite(df_cl, out_all, sep = "\t")
    top_cl <- df_cl[which.min(pval)][1]
    out_top <- file.path(out_root, "instruments_top_clumped", src_nm, paste0(row$symbol, ".tsv"))
    fwrite(top_cl, out_top, sep = "\t")
    new_man[[length(new_man)+1]] <- data.table(
      source = src_nm, symbol = row$symbol, ensembl = row$ensembl,
      tss = row$tss, chr = row$chr,
      n_cis_any = row$n_cis_any, n_iv_preclump = row$n_iv_all,
      n_iv_clumped = nrow(df_cl),
      top_snp = top_cl$SNP, top_pval = top_cl$pval,
      top_beta = top_cl$beta, top_se = top_cl$se, top_eaf = top_cl$eaf,
      F_stat_top = (top_cl$beta / top_cl$se)^2,
      path_top_clumped = file.path("data/processed/instruments/instruments_top_clumped", src_nm, paste0(row$symbol, ".tsv")),
      path_all_clumped = file.path("data/processed/instruments/instruments_all_clumped", src_nm, paste0(row$symbol, ".tsv"))
    )
    if (i %% 50 == 0) cat(sprintf("  [%d/%d] %s  kept %d/%d\n",
                                  i, nrow(man_s), row$symbol, nrow(df_cl), row$n_iv_all))
  }
}
man_cl <- rbindlist(new_man, fill = TRUE)
fwrite(man_cl, file.path(out_root, "instruments_manifest_clumped.tsv"), sep = "\t")

cat(sprintf("\n=== Summary ===\n"))
print(man_cl[, .(n_genes = .N,
                 median_nIV_preclump = as.integer(median(n_iv_preclump)),
                 median_nIV_clumped  = as.integer(median(n_iv_clumped)),
                 reduction_pct       = round(100*(1 - median(n_iv_clumped)/median(n_iv_preclump)))),
              by = source])
cat(sprintf("Weak IVs (F<%d): %d / %d\n",
            cfg$params$f_stat_min, sum(man_cl$F_stat_top < cfg$params$f_stat_min),
            nrow(man_cl)))
