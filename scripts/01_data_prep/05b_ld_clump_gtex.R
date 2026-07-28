#!/usr/bin/env Rscript
# 05b_ld_clump_gtex.R
# GTEx SNPs are chr:pos:ref:alt (no rsid). ieugwasr::ld_clump wants rsid-keyed
# input, so we (a) map GTEx variants to 1000G EUR rsids by chr+pos+allele pair,
# (b) clump on those rsids, (c) write results back to the GTEx instrument set
# and append to the clumped manifest produced by 05_ld_clump_instruments.R.

suppressPackageStartupMessages({
  library(data.table); library(ieugwasr)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

PLINK_BIN <- file.path(cfg$project$root, "data/reference/plink/plink")
BFILE     <- file.path(cfg$project$root, "data/reference/1000G_EUR/EUR")
LOOKUP    <- file.path(cfg$project$root, "data/reference/1000G_EUR/EUR_hg38_lookup.tsv.gz")
r2_thr <- cfg$params$clump_r2
kb_thr <- cfg$params$clump_kb

out_root <- cfg$processed$instruments_dir
man_all  <- fread(file.path(out_root, "instruments_manifest.tsv"))
man_gtex <- man_all[source %in% c("gtex_esophagus", "gtex_salivary")]
cat(sprintf("GTEx instrument files to clump: %d\n", nrow(man_gtex)))

# ---- Load 1000G GRCh38 lookup (built by 05b_build_1kg_hg38_lookup.R) ----
stopifnot(file.exists(LOOKUP))
cat("Reading 1000G GRCh38 lookup ...\n")
bim <- fread(LOOKUP)
setkey(bim, key38)
cat(sprintf("  %d keys\n", nrow(bim)))

# ---- Parse GTEx SNP id "chr12:9050157:A:G" into chr/pos/ref/alt ----
parse_gtex_snp <- function(s) {
  m <- tstrsplit(s, ":", fixed = TRUE)
  data.table(
    chr_s = suppressWarnings(as.integer(sub("^chr","", m[[1]]))),
    pos_s = suppressWarnings(as.integer(m[[2]])),
    ref_s = m[[3]], alt_s = m[[4]]
  )
}

# ---- Map GTEx variants to rsid, then clump ----
clump_gtex_gene <- function(df, symbol) {
  # Attach parsed positions/alleles
  parsed <- parse_gtex_snp(df$SNP)
  df <- cbind(df, parsed)
  df <- df[!is.na(chr_s) & !is.na(pos_s)]
  # Build key matching GRCh38 lookup (chr + pos38 + sorted allele pair)
  df[, ak := pmin(ref_s, alt_s)]; df[, bk := pmax(ref_s, alt_s)]
  df[, key38 := paste(chr_s, pos_s, ak, bk, sep = "_")]
  # Join to bim (GRCh38 lookup) to pick up rsid
  df_j <- bim[df, on = "key38", nomatch = 0L, .(
    gtex_SNP = i.SNP, rsid = x.rsid, chr = i.chr_s, pos = i.pos_s,
    effect_allele = i.effect_allele, other_allele = i.other_allele,
    eaf = i.eaf, beta = i.beta, se = i.se, pval = i.pval,
    ensembl_clean = i.ensembl_clean, src = i.src, gene_symbol = i.gene_symbol
  )]
  if (!nrow(df_j)) return(list(kept = data.table(), n_matched = 0L))
  # One rsid per chr:pos (first match is fine for MR; dup removal below)
  df_j <- df_j[!duplicated(rsid)]
  input <- data.frame(rsid = df_j$rsid, pval = df_j$pval,
                      id = rep(symbol, nrow(df_j)))
  kept <- tryCatch(
    ld_clump(dat = input, clump_r2 = r2_thr, clump_kb = kb_thr, pop = "EUR",
             plink_bin = PLINK_BIN, bfile = BFILE),
    error = function(e) { message("    clump err ", symbol, ": ", conditionMessage(e)); NULL }
  )
  if (is.null(kept) || !nrow(kept)) return(list(kept = data.table(), n_matched = nrow(df_j)))
  out <- df_j[rsid %in% kept$rsid]
  # Rewrite SNP to rsid (what FinnGen/harmonize expects)
  out[, SNP := rsid]
  out[, c("rsid","gtex_SNP") := NULL]
  list(kept = out, n_matched = nrow(df_j))
}

# ---- Iterate over GTEx genes ----
new_man <- list()
for (src_nm in c("gtex_esophagus", "gtex_salivary")) {
  cat(sprintf("\n=== %s ===\n", src_nm))
  for (suf in c("instruments_all_clumped", "instruments_top_clumped")) {
    dir.create(file.path(out_root, suf, src_nm), recursive = TRUE, showWarnings = FALSE)
  }
  man_s <- man_gtex[source == src_nm]
  n_total <- nrow(man_s)
  n_kept  <- 0L
  for (i in seq_len(n_total)) {
    row <- man_s[i]
    fin <- file.path(cfg$project$root, row$path_all)
    if (!file.exists(fin)) next
    df  <- fread(fin)
    if (!nrow(df)) next
    res <- clump_gtex_gene(df, row$symbol)
    df_cl <- res$kept
    if (!nrow(df_cl)) next
    out_all <- file.path(out_root, "instruments_all_clumped", src_nm, paste0(row$symbol, ".tsv"))
    fwrite(df_cl, out_all, sep = "\t")
    top_cl <- df_cl[which.min(pval)][1]
    out_top <- file.path(out_root, "instruments_top_clumped", src_nm, paste0(row$symbol, ".tsv"))
    fwrite(top_cl, out_top, sep = "\t")
    n_kept <- n_kept + 1L
    new_man[[length(new_man)+1]] <- data.table(
      source = src_nm, symbol = row$symbol, ensembl = row$ensembl,
      tss = row$tss, chr = row$chr,
      n_cis_any    = row$n_cis_any,
      n_iv_preclump = row$n_iv_all,
      n_iv_matched  = res$n_matched,
      n_iv_clumped  = nrow(df_cl),
      top_snp  = top_cl$SNP, top_pval = top_cl$pval,
      top_beta = top_cl$beta, top_se = top_cl$se, top_eaf = top_cl$eaf,
      F_stat_top = (top_cl$beta / top_cl$se)^2,
      path_top_clumped = file.path("data/processed/instruments/instruments_top_clumped", src_nm, paste0(row$symbol, ".tsv")),
      path_all_clumped = file.path("data/processed/instruments/instruments_all_clumped", src_nm, paste0(row$symbol, ".tsv"))
    )
    if (i %% 25 == 0) cat(sprintf("  [%d/%d] %s  matched %d  kept %d\n",
                                  i, n_total, row$symbol, res$n_matched, nrow(df_cl)))
  }
  cat(sprintf("  %s: %d / %d genes retained\n", src_nm, n_kept, n_total))
}

# ---- Append GTEx to existing clumped manifest ----
man_cl_eqtl <- fread(file.path(out_root, "instruments_manifest_clumped.tsv"))
man_cl_gtex <- rbindlist(new_man, fill = TRUE)
man_cl_all  <- rbindlist(list(man_cl_eqtl, man_cl_gtex), fill = TRUE)
fwrite(man_cl_all, file.path(out_root, "instruments_manifest_clumped.tsv"), sep = "\t")

cat("\n=== Final clumped manifest summary ===\n")
print(man_cl_all[, .(n_genes = .N,
                     median_nIV_preclump = as.integer(median(n_iv_preclump, na.rm=TRUE)),
                     median_nIV_clumped  = as.integer(median(n_iv_clumped,  na.rm=TRUE))),
                 by = source])
cat(sprintf("Total clumped (gene,source): %d\n", nrow(man_cl_all)))
