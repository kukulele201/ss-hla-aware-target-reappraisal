#!/usr/bin/env Rscript
# 07_ld_clump_one_src.R
# Single-source variant of 07_ld_clump_all_hg38.R to enable parallel per-source
# clumping (run multiple R procs, one per source, vs the main unified script).
# Usage:
#   CLUMP_SRC=gtex_esophagus Rscript scripts/01_data_prep/07_ld_clump_one_src.R
#   CLUMP_SRC=gtex_salivary  Rscript scripts/01_data_prep/07_ld_clump_one_src.R

suppressPackageStartupMessages({
  library(data.table); library(ieugwasr)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

SRC <- Sys.getenv("CLUMP_SRC", "")
stopifnot(SRC %in% c("eqtlgen","gtex_esophagus","gtex_salivary"))

PLINK_BIN <- file.path(cfg$project$root, "data/reference/plink/plink")
BFILE     <- file.path(cfg$project$root, "data/reference/1000G_EUR_hg38/EUR")
r2_thr <- cfg$params$clump_r2
kb_thr <- cfg$params$clump_kb

out_root <- cfg$processed$instruments_dir
man <- fread(file.path(out_root, "instruments_manifest.tsv"))
man_s <- man[source == SRC]
cat(sprintf("[%s] source=%s, %d genes\n", format(Sys.time(), "%H:%M:%S"), SRC, nrow(man_s)))

# Load bim once (for eQTLGen rsid→id mapping)
bim <- fread(paste0(BFILE, ".bim"),
             col.names = c("chr","snp_id","cm","pos","a1","a2"))
bim[, chr := as.integer(chr)]
bim[, ak := pmin(a1, a2)]; bim[, bk := pmax(a1, a2)]
bim[, key := paste(chr, pos, ak, bk, sep = "_")]
setkey(bim, key)

for (sub in c("instruments_all_clumped_hg38","instruments_top_clumped_hg38")) {
  dir.create(file.path(out_root, sub, SRC), recursive = TRUE, showWarnings = FALSE)
}

match_to_bim <- function(df) {
  if (SRC == "eqtlgen") {
    d <- copy(df)
    d[, chr_i := as.integer(sub("^chr","", chr))]
    d[, ak := pmin(effect_allele, other_allele)]
    d[, bk := pmax(effect_allele, other_allele)]
    d[, key := paste(chr_i, pos, ak, bk, sep = "_")]
    j <- bim[d, on = "key", nomatch = 0L,
             .(orig_SNP = i.SNP, bim_id = x.snp_id, pval = i.pval)]
  } else {
    j <- bim[df, on = c(snp_id = "SNP"), nomatch = 0L,
             .(orig_SNP = i.SNP, bim_id = x.snp_id, pval = i.pval)]
  }
  j[!duplicated(bim_id)]
}
clump_one <- function(bim_ids, pvals, symbol) {
  input <- data.frame(rsid = bim_ids, pval = pvals, id = rep(symbol, length(bim_ids)))
  kept <- tryCatch(
    ld_clump(dat=input, clump_r2=r2_thr, clump_kb=kb_thr, pop="EUR",
             plink_bin=PLINK_BIN, bfile=BFILE),
    error = function(e) NULL)
  if (is.null(kept) || !nrow(kept)) return(character(0))
  kept$rsid
}

new_man <- list(); n_kept <- 0L
for (i in seq_len(nrow(man_s))) {
  row <- man_s[i]
  fin <- file.path(cfg$project$root, row$path_all)
  if (!file.exists(fin)) next
  df <- fread(fin)
  if (!nrow(df)) next
  j <- match_to_bim(df)
  if (!nrow(j)) next
  keep_ids <- clump_one(j$bim_id, j$pval, row$symbol)
  if (!length(keep_ids)) next
  keep_orig <- j[bim_id %in% keep_ids, orig_SNP]
  df_cl <- df[SNP %in% keep_orig]
  if (!nrow(df_cl)) next
  out_all <- file.path(out_root, "instruments_all_clumped_hg38", SRC, paste0(row$symbol, ".tsv"))
  fwrite(df_cl, out_all, sep = "\t")
  top_cl <- df_cl[which.min(pval)][1]
  out_top <- file.path(out_root, "instruments_top_clumped_hg38", SRC, paste0(row$symbol, ".tsv"))
  fwrite(top_cl, out_top, sep = "\t")
  n_kept <- n_kept + 1L
  new_man[[length(new_man)+1]] <- data.table(
    source = SRC, symbol = row$symbol, ensembl = row$ensembl,
    tss = row$tss, chr = row$chr, n_cis_any = row$n_cis_any,
    n_iv_preclump = row$n_iv_all, n_iv_matched = nrow(j),
    n_iv_clumped = nrow(df_cl),
    top_snp = top_cl$SNP, top_pval = top_cl$pval,
    top_beta = top_cl$beta, top_se = top_cl$se, top_eaf = top_cl$eaf,
    F_stat_top = (top_cl$beta / top_cl$se)^2,
    path_top_clumped = file.path("data/processed/instruments/instruments_top_clumped_hg38", SRC, paste0(row$symbol, ".tsv")),
    path_all_clumped = file.path("data/processed/instruments/instruments_all_clumped_hg38", SRC, paste0(row$symbol, ".tsv"))
  )
  if (i %% 25 == 0) cat(sprintf("  [%s:%d/%d] %s matched %d kept %d\n",
                                SRC, i, nrow(man_s), row$symbol, nrow(j), nrow(df_cl)))
}

out_man <- file.path(out_root, sprintf("instruments_manifest_clumped_hg38_%s.tsv", SRC))
fwrite(rbindlist(new_man, fill = TRUE), out_man, sep = "\t")
cat(sprintf("[%s] %s done: %d / %d kept. Wrote %s\n",
            format(Sys.time(), "%H:%M:%S"), SRC, n_kept, nrow(man_s), out_man))
