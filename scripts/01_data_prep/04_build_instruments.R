#!/usr/bin/env Rscript
# 04_build_instruments.R
# Build cis-eQTL instruments per Tier 1 druggable gene.
#
# Two output sets (no LD-clumping here — avoids OpenGWAS rate limits):
#   * instruments_top/{source}/GENE.tsv   (top-pval SNP only; Wald-ratio MR)
#   * instruments_all/{source}/GENE.tsv   (all cis SNPs passing p-threshold;
#                                          for IVW/Egger sensitivity — LD noted)
#
# LD-clumping is deferred to an optional post-step that requires local 1000G EUR bfiles.
# Reference: Gaziano 2021 Nat Med / Storm 2021 / Chauquet 2021 all default to top-SNP cis-MR.

suppressPackageStartupMessages({
  library(data.table); library(dplyr)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

out_root <- cfg$processed$instruments_dir
for (mode in c("instruments_top","instruments_all")) {
  for (src in c("eqtlgen","gtex_esophagus","gtex_salivary")) {
    dir.create(file.path(out_root, mode, src), recursive = TRUE, showWarnings = FALSE)
  }
}

cat("Loading Tier 1 druggable genes ...\n")
gns <- fread(cfg$processed$druggable_gr38)
sym_col <- intersect(c("hgnc","gene_symbol","symbol"), names(gns))[1]
setnames(gns, sym_col, "symbol")
gns[, chr := sub("^chr","", as.character(chr))]
gns <- gns[chr %in% c(as.character(1:22), "X") & !is.na(tss) & symbol != ""]
cat(sprintf("  n=%d Tier 1 genes with GRCh38 coords and symbol\n", nrow(gns)))

cis_kb <- cfg$params$cis_window_kb
p_thr  <- cfg$params$iv_pval_threshold
p_fb   <- cfg$params$iv_fallback_pval

load_eqtlgen <- function() {
  f <- cfg$processed$eqtlgen_grch38
  if (!file.exists(f)) { cat("skip eqtlgen — file missing\n"); return(NULL) }
  x <- fread(f)
  x[, chr := sub("^chr","", as.character(chr))]
  x[, ensembl_clean := sub("\\..*$","", Gene)]
  x[, src := "eqtlgen"]; x[, N_exp := N]
  x
}
load_gtex <- function(path, label, n_samples) {
  if (!file.exists(path)) { cat(sprintf("skip %s — file missing\n", label)); return(NULL) }
  x <- fread(path)
  # GTEx signif_pairs cols: variant_id gene_id tss_distance ma_samples ma_count maf pval_nominal slope slope_se pval_nominal_threshold min_pval_nominal pval_beta
  x[, c("chr","pos","ref","alt","build") := tstrsplit(variant_id, "_", fixed = TRUE)]
  x[, chr := sub("^chr","", chr)]; x[, pos := as.integer(pos)]
  setnames(x, c("slope","slope_se","pval_nominal","maf"),
               c("beta","se","pval","eaf"))
  x[, SNP := paste0("chr", chr, ":", pos, ":", ref, ":", alt)]  # no rsid in GTEx
  x[, effect_allele := alt]; x[, other_allele := ref]
  x[, ensembl_clean := sub("\\..*$","", gene_id)]
  x[, src := label]; x[, N_exp := n_samples]
  x
}

srcs <- list(
  eqtlgen        = load_eqtlgen(),
  gtex_esophagus = load_gtex(cfg$data$eqtl$gtex_v8$esophagus_mucosa, "gtex_esophagus",
                             cfg$data$eqtl$gtex_v8$N$esophagus_mucosa),
  gtex_salivary  = load_gtex(cfg$data$eqtl$gtex_v8$salivary_gland,   "gtex_salivary",
                             cfg$data$eqtl$gtex_v8$N$salivary_gland)
)
srcs <- Filter(Negate(is.null), srcs)
cat(sprintf("Loaded sources: %s\n", paste(names(srcs), collapse=", ")))

# Pre-index each source by ensembl_clean for fast per-gene lookup
for (nm in names(srcs)) setkey(srcs[[nm]], ensembl_clean)

cols_keep <- c("SNP","chr","pos","effect_allele","other_allele","eaf",
               "beta","se","pval","N_exp","ensembl_clean","src")

manifest <- list()

for (src_nm in names(srcs)) {
  cat(sprintf("\n=== %s ===\n", src_nm))
  tbl <- srcs[[src_nm]]
  n_total_genes <- 0; n_any <- 0; n_top <- 0
  for (i in seq_len(nrow(gns))) {
    g <- gns[i]
    hit <- tbl[list(g$ensembl_clean)]
    if (!nrow(hit) || is.na(hit$chr[1])) next
    hit <- hit[chr == g$chr & pos >= g$tss - cis_kb*1000 & pos <= g$tss + cis_kb*1000]
    if (!nrow(hit)) next
    n_total_genes <- n_total_genes + 1
    # all-SNP set
    all_iv <- hit[pval < p_thr]
    used_fallback <- FALSE
    if (!nrow(all_iv)) {
      all_iv <- hit[pval < p_fb]
      used_fallback <- nrow(all_iv) > 0
    }
    if (!nrow(all_iv)) next
    n_any <- n_any + 1

    # harmonize col set; add gene symbol
    all_iv[, gene_symbol := g$symbol]
    write_cols <- intersect(c(cols_keep, "gene_symbol"), names(all_iv))
    fwrite(all_iv[, ..write_cols],
           file.path(out_root, "instruments_all", src_nm, paste0(g$symbol, ".tsv")),
           sep = "\t")

    top <- all_iv[which.min(pval)][1]
    fwrite(top[, ..write_cols],
           file.path(out_root, "instruments_top", src_nm, paste0(g$symbol, ".tsv")),
           sep = "\t")
    n_top <- n_top + 1

    manifest[[length(manifest)+1]] <- data.table(
      source = src_nm, symbol = g$symbol, ensembl = g$ensembl_clean,
      tss = g$tss, chr = g$chr, n_cis_any = nrow(hit), n_iv_all = nrow(all_iv),
      top_snp = top$SNP, top_pval = top$pval,
      top_beta = top$beta, top_se = top$se, top_eaf = top$eaf,
      used_fallback_pval = used_fallback,
      path_top = file.path("data/processed/instruments/instruments_top", src_nm, paste0(g$symbol, ".tsv")),
      path_all = file.path("data/processed/instruments/instruments_all", src_nm, paste0(g$symbol, ".tsv"))
    )
  }
  cat(sprintf("  genes with any cis variant: %d | with >=1 IV at p<%g: %d | top-IV written: %d\n",
              n_total_genes, p_thr, n_any, n_top))
}

man <- rbindlist(manifest, fill = TRUE)
fwrite(man, file.path(out_root, "instruments_manifest.tsv"), sep = "\t")

cat(sprintf("\n=== Manifest: %d (gene, source) pairs with IV ===\n", nrow(man)))
print(man[, .(n_pairs = .N, n_genes = uniqueN(symbol),
              median_nIV = as.integer(median(n_iv_all)),
              med_top_pval = signif(median(top_pval), 3)),
           by = source])

# Compute F-statistic approximation (t² = (beta/se)²; for top-SNP Wald, F ≈ t²)
man[, F_stat_top := (top_beta / top_se)^2]
man[, weak_iv := F_stat_top < cfg$params$f_stat_min]
fwrite(man, file.path(out_root, "instruments_manifest.tsv"), sep = "\t")
cat(sprintf("\nWeak IVs (F<%d): %d/%d top-SNP instruments\n",
            cfg$params$f_stat_min, sum(man$weak_iv), nrow(man)))
