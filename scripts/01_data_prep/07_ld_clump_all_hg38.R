#!/usr/bin/env Rscript
# 07_ld_clump_all_hg38.R
# Unified LD clumping against the NYGC 30x GRCh38 EUR panel
# (data/reference/1000G_EUR_hg38/EUR.{bed,bim,fam}).
# Variant IDs in the bfile are chr{chr}:{pos}:{REF}:{ALT}.
#
# eQTLGen (rsid-keyed) : build bim-matching ID from chr/pos/effect_allele/other_allele
#                        by trying both REF/ALT orderings against the bim SNP index.
# GTEx    (chr:pos:ref:alt already) : use the SNP column directly.
#
# Output:
#   data/processed/instruments/instruments_{all,top}_clumped_hg38/{src}/GENE.tsv
#   data/processed/instruments/instruments_manifest_clumped_hg38.tsv

suppressPackageStartupMessages({
  library(data.table); library(ieugwasr)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

PLINK_BIN <- file.path(cfg$project$root, "data/reference/plink/plink")
BFILE     <- file.path(cfg$project$root, "data/reference/1000G_EUR_hg38/EUR")
stopifnot(file.exists(PLINK_BIN), file.exists(paste0(BFILE, ".bim")))
r2_thr <- cfg$params$clump_r2
kb_thr <- cfg$params$clump_kb

out_root <- cfg$processed$instruments_dir
man      <- fread(file.path(out_root, "instruments_manifest.tsv"))

# ---- Load bim once, keyed by chr_pos + sorted allele pair for eQTLGen matching ----
cat(sprintf("[%s] Reading bim ...\n", format(Sys.time(), "%H:%M:%S")))
bim <- fread(paste0(BFILE, ".bim"),
             col.names = c("chr","snp_id","cm","pos","a1","a2"))
bim[, chr := as.integer(chr)]
bim[, ak := pmin(a1, a2)]; bim[, bk := pmax(a1, a2)]
bim[, key := paste(chr, pos, ak, bk, sep = "_")]
setkey(bim, key)
cat(sprintf("  %d variants\n", nrow(bim)))

# ---- Prep output dirs ----
for (s in c("eqtlgen","gtex_esophagus","gtex_salivary")) {
  for (sub in c("instruments_all_clumped_hg38","instruments_top_clumped_hg38")) {
    dir.create(file.path(out_root, sub, s), recursive = TRUE, showWarnings = FALSE)
  }
}

# ---- Universal matcher: convert original SNP to bim-format ID ----
# For eqtlgen rows we require chr/pos/effect_allele/other_allele columns.
# For GTEx the SNP column is already chr:pos:ref:alt.
match_to_bim <- function(df, source) {
  if (source == "eqtlgen") {
    d <- copy(df)
    d[, chr_i := as.integer(sub("^chr","", chr))]
    d[, ak := pmin(effect_allele, other_allele)]
    d[, bk := pmax(effect_allele, other_allele)]
    d[, key := paste(chr_i, pos, ak, bk, sep = "_")]
    j <- bim[d, on = "key", nomatch = 0L,
             .(orig_SNP = i.SNP, bim_id = x.snp_id, pval = i.pval)]
    j <- j[!duplicated(bim_id)]
    return(j)
  } else {
    d <- copy(df)
    # GTEx SNP IDs lack chr prefix variance: they are 'chr12:9050157:A:G'
    j <- bim[d, on = c(snp_id = "SNP"), nomatch = 0L,
             .(orig_SNP = i.SNP, bim_id = x.snp_id, pval = i.pval)]
    j <- j[!duplicated(bim_id)]
    return(j)
  }
}

clump_one_gene <- function(bim_ids, pvals, symbol) {
  if (!length(bim_ids)) return(character(0))
  input <- data.frame(rsid = bim_ids, pval = pvals,
                      id   = rep(symbol, length(bim_ids)))
  kept <- tryCatch(
    ld_clump(dat = input, clump_r2 = r2_thr, clump_kb = kb_thr, pop = "EUR",
             plink_bin = PLINK_BIN, bfile = BFILE),
    error = function(e) { message("    clump err ", symbol, ": ", conditionMessage(e)); NULL }
  )
  if (is.null(kept) || !nrow(kept)) return(character(0))
  kept$rsid
}

# ---- Iterate over sources and genes ----
new_man <- list()
for (src_nm in c("eqtlgen","gtex_esophagus","gtex_salivary")) {
  cat(sprintf("\n[%s] === %s ===\n", format(Sys.time(), "%H:%M:%S"), src_nm))
  man_s <- man[source == src_nm]
  n_total <- nrow(man_s)
  n_kept <- 0L
  for (i in seq_len(n_total)) {
    row <- man_s[i]
    fin <- file.path(cfg$project$root, row$path_all)
    if (!file.exists(fin)) next
    df <- fread(fin)
    if (!nrow(df)) next
    # Map to bim IDs (handles eQTLGen rsid and GTEx chr:pos:ref:alt separately)
    j <- match_to_bim(df, src_nm)
    if (!nrow(j)) next
    keep_ids <- clump_one_gene(j$bim_id, j$pval, row$symbol)
    if (!length(keep_ids)) next
    # Keep original rows whose bim_id ended up in keep_ids
    keep_orig <- j[bim_id %in% keep_ids, orig_SNP]
    df_cl <- df[SNP %in% keep_orig]
    if (!nrow(df_cl)) next
    out_all <- file.path(out_root, "instruments_all_clumped_hg38", src_nm, paste0(row$symbol, ".tsv"))
    fwrite(df_cl, out_all, sep = "\t")
    top_cl <- df_cl[which.min(pval)][1]
    out_top <- file.path(out_root, "instruments_top_clumped_hg38", src_nm, paste0(row$symbol, ".tsv"))
    fwrite(top_cl, out_top, sep = "\t")
    n_kept <- n_kept + 1L
    new_man[[length(new_man)+1]] <- data.table(
      source = src_nm, symbol = row$symbol, ensembl = row$ensembl,
      tss = row$tss, chr = row$chr,
      n_cis_any     = row$n_cis_any,
      n_iv_preclump = row$n_iv_all,
      n_iv_matched  = nrow(j),
      n_iv_clumped  = nrow(df_cl),
      top_snp   = top_cl$SNP, top_pval = top_cl$pval,
      top_beta  = top_cl$beta, top_se = top_cl$se, top_eaf = top_cl$eaf,
      F_stat_top = (top_cl$beta / top_cl$se)^2,
      path_top_clumped = file.path("data/processed/instruments/instruments_top_clumped_hg38", src_nm, paste0(row$symbol, ".tsv")),
      path_all_clumped = file.path("data/processed/instruments/instruments_all_clumped_hg38", src_nm, paste0(row$symbol, ".tsv"))
    )
    if (i %% 50 == 0) cat(sprintf("  [%d/%d] %s  matched %d -> kept %d\n",
                                  i, n_total, row$symbol, nrow(j), nrow(df_cl)))
  }
  cat(sprintf("  %s: %d / %d genes retained\n", src_nm, n_kept, n_total))
}

man_cl <- rbindlist(new_man, fill = TRUE)
fwrite(man_cl, file.path(out_root, "instruments_manifest_clumped_hg38.tsv"), sep = "\t")

cat("\n=== Summary ===\n")
print(man_cl[, .(n_genes = .N,
                 median_nIV_preclump = as.integer(median(n_iv_preclump, na.rm=TRUE)),
                 median_nIV_matched  = as.integer(median(n_iv_matched,  na.rm=TRUE)),
                 median_nIV_clumped  = as.integer(median(n_iv_clumped,  na.rm=TRUE))),
             by = source])
cat(sprintf("Total (gene,source): %d\n", nrow(man_cl)))
cat(sprintf("Weak IVs (F<%d): %d / %d\n",
            cfg$params$f_stat_min,
            sum(man_cl$F_stat_top < cfg$params$f_stat_min),
            nrow(man_cl)))
