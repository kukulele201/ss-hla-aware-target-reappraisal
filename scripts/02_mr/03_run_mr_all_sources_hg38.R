#!/usr/bin/env Rscript
# 03_run_mr_all_sources_hg38.R
# Two-sample MR: eQTLGen (blood) + GTEx Esophagus Mucosa + GTEx Minor Salivary
# Gland  ->  FinnGen R12 HNSCC, using LD-clumped (GRCh38 NYGC 30x EUR panel)
# instruments.  Per-gene modes:
#   - top_snp  -> Wald ratio
#   - all_cis  -> IVW + MR-Egger + weighted median + weighted mode; MR-PRESSO if >=4 IVs
# Outputs: results/tables/mr_primary_results_hg38.tsv  (one row per gene x source x method)

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(TwoSampleMR)
})
RUN_PRESSO <- as.logical(Sys.getenv("RUN_PRESSO", "FALSE"))
has_presso <- RUN_PRESSO && requireNamespace("MRPRESSO", quietly = TRUE)
if (has_presso) suppressPackageStartupMessages(library(MRPRESSO))

setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

TABIX <- Sys.which("tabix")
if (TABIX == "") TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
stopifnot(file.exists(cfg$processed$finngen_primary))

inst_dir <- cfg$processed$instruments_dir
man_file <- file.path(inst_dir, "instruments_manifest_clumped_hg38.tsv")
stopifnot(file.exists(man_file))
man <- fread(man_file)
man[, path_top := path_top_clumped]
man[, path_all := path_all_clumped]
man[, n_iv_all := n_iv_clumped]
cat("Clumped hg38 manifest: ", nrow(man), " gene-source entries across ",
    uniqueN(man$source), " sources\n")
print(man[, .N, by = source])

# GTEx expression-level sample sizes (v8 public release), used as N_exp proxy
GTEX_N <- c(gtex_esophagus = 497, gtex_salivary = 162)

finngen_bgz <- cfg$processed$finngen_primary

query_outcome <- function(chr, pos_lo, pos_hi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), pos_lo, pos_hi)
  txt <- tryCatch(system2(TABIX, c(finngen_bgz, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt,
        col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

# fmt_exp accepts a source string so we can fall back to tissue N when N_exp absent
fmt_exp <- function(df, id, source) {
  df <- as.data.frame(df)
  fallback_N <- if (source %in% names(GTEX_N)) GTEX_N[[source]] else NA_real_
  if (!"N_exp" %in% colnames(df)) {
    df$N_exp <- fallback_N
  } else {
    df$N_exp[is.na(df$N_exp)] <- fallback_N
  }
  format_data(df, type="exposure",
      snp_col="SNP", beta_col="beta", se_col="se",
      effect_allele_col="effect_allele", other_allele_col="other_allele",
      eaf_col="eaf", pval_col="pval", samplesize_col="N_exp")
}
fmt_out <- function(df) format_data(as.data.frame(df), type="outcome",
    snp_col="SNP", beta_col="beta", se_col="se",
    effect_allele_col="effect_allele", other_allele_col="other_allele",
    eaf_col="eaf", pval_col="pval", samplesize_col="N")

`%||%` <- function(a,b) if (is.null(a)) b else a

mr_gene <- function(exp_file_top, exp_file_all, symbol, source) {
  top <- fread(exp_file_top); all <- fread(exp_file_all)
  chr <- unique(sub("^chr","", as.character(all$chr)))[1]
  pos_lo <- min(all$pos) - 1; pos_hi <- max(all$pos) + 1
  out <- query_outcome(chr, pos_lo, pos_hi)
  if (is.null(out) || !nrow(out)) return(NULL)

  # GTEx SNP IDs are chr:pos:ref:alt but FinnGen uses rsids.
  # Relabel the GTEx exposure SNP by chr+pos+allele-pair so harmonise_data can match.
  relabel_by_pos <- function(df) {
    df <- copy(as.data.table(df))
    out_dt <- as.data.table(out)
    out_dt[, pos := as.integer(pos)]
    df[, pos := as.integer(pos)]
    out_dt[, ak := pmin(effect_allele, other_allele)]
    out_dt[, bk := pmax(effect_allele, other_allele)]
    df[, ak := pmin(effect_allele, other_allele)]
    df[, bk := pmax(effect_allele, other_allele)]
    lk <- unique(out_dt[, .(pos, ak, bk, new_SNP = SNP)])
    m <- merge(df, lk, by = c("pos","ak","bk"), all.x = TRUE)
    # Keep rows that matched; replace SNP
    m <- m[!is.na(new_SNP)]
    if (!nrow(m)) return(NULL)
    m[, SNP := new_SNP]
    m[, c("ak","bk","new_SNP") := NULL]
    m
  }
  if (source %in% c("gtex_esophagus","gtex_salivary")) {
    top <- relabel_by_pos(top); all <- relabel_by_pos(all)
    if (is.null(top) || is.null(all) || !nrow(top) || !nrow(all)) return(NULL)
  }

  # top-SNP Wald
  top_exp <- fmt_exp(top, symbol, source); top_exp$id.exposure <- symbol; top_exp$exposure <- symbol
  out_tsm <- fmt_out(out);                  out_tsm$id.outcome  <- "HNSCC";  out_tsm$outcome <- "HNSCC"
  dh1 <- tryCatch(harmonise_data(top_exp, out_tsm, action = 2), error = function(e) NULL)
  res_top <- NULL
  if (!is.null(dh1) && sum(dh1$mr_keep) >= 1) {
    res_top <- as.data.table(mr(dh1, method_list = "mr_wald_ratio"))
    res_top[, `:=`(gene = symbol, source = source, mode = "top_snp", n_iv = sum(dh1$mr_keep))]
  }

  # all-cis IVW + sensitivity
  res_all <- het <- ple <- presso_d <- NULL
  if (nrow(all) >= 2) {
    all_exp <- fmt_exp(all, symbol, source); all_exp$id.exposure <- symbol; all_exp$exposure <- symbol
    dh2 <- tryCatch(harmonise_data(all_exp, out_tsm, action = 2), error = function(e) NULL)
    if (!is.null(dh2) && sum(dh2$mr_keep) >= 2) {
      dh2k <- dh2[dh2$mr_keep, , drop = FALSE]
      n_iv <- nrow(dh2k)
      methods <- if (n_iv == 2) c("mr_ivw","mr_egger_regression")
                 else c("mr_ivw","mr_egger_regression","mr_weighted_median","mr_weighted_mode")
      res_all <- as.data.table(mr(dh2k, method_list = methods))
      res_all[, `:=`(gene = symbol, source = source, mode = "all_cis", n_iv = n_iv)]
      het <- as.data.table(mr_heterogeneity(dh2k))
      if (nrow(het)) het[, `:=`(gene = symbol, source = source)]
      if (n_iv >= 3) {
        ple <- as.data.table(mr_pleiotropy_test(dh2k))
        if (nrow(ple)) ple[, `:=`(gene = symbol, source = source)]
      }
      if (has_presso && n_iv >= 4) {
        presso_d <- tryCatch({
          pr <- MRPRESSO::mr_presso(
            BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
            SdOutcome="se.outcome",     SdExposure="se.exposure",
            data=dh2k,                  NbDistribution=1000,
            SignifThreshold=0.05,       OUTLIERtest=TRUE, DISTORTIONtest=TRUE)
          data.table(gene=symbol, source=source, n_iv=n_iv,
                     presso_global_pval = pr$`MR-PRESSO results`$`Global Test`$Pvalue,
                     presso_raw_beta    = pr$`Main MR results`$`Causal Estimate`[1],
                     presso_raw_se      = pr$`Main MR results`$Sd[1],
                     presso_raw_pval    = pr$`Main MR results`$`P-value`[1],
                     presso_adj_beta    = pr$`Main MR results`$`Causal Estimate`[2],
                     presso_adj_se      = pr$`Main MR results`$Sd[2],
                     presso_adj_pval    = pr$`Main MR results`$`P-value`[2],
                     n_outliers         = length(pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`))
        }, error = function(e) NULL)
      }
    }
  }
  list(res = rbind(res_top, res_all, fill = TRUE), het = het, ple = ple, presso = presso_d)
}

# --- Loop over full manifest ---
prog_file <- "results/tables/_mr_primary_progress_hg38.tsv"
file.create(prog_file)
all_res <- list(); all_het <- list(); all_ple <- list(); all_pre <- list()
t0 <- Sys.time()

for (i in seq_len(nrow(man))) {
  row <- man[i]
  if (i %% 50 == 0 || i == 1 || i == nrow(man)) {
    cat(sprintf("[%d/%d] %s %s  (n_iv_all=%d, elapsed=%.1fs)\n",
                i, nrow(man), row$source, row$symbol, row$n_iv_all,
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    flush.console()
  }
  r <- tryCatch(
    mr_gene(file.path(cfg$project$root, row$path_top),
            file.path(cfg$project$root, row$path_all),
            row$symbol, row$source),
    error = function(e) { message("  err: ", conditionMessage(e)); NULL })
  if (is.null(r)) next
  if (is.data.frame(r$res)    && nrow(r$res))    { all_res[[length(all_res)+1]]    <- r$res
    fwrite(r$res, prog_file, sep = "\t", append = file.exists(prog_file) && file.size(prog_file) > 0) }
  if (is.data.frame(r$het)    && nrow(r$het))    all_het[[length(all_het)+1]]    <- r$het
  if (is.data.frame(r$ple)    && nrow(r$ple))    all_ple[[length(all_ple)+1]]    <- r$ple
  if (is.data.frame(r$presso) && nrow(r$presso)) all_pre[[length(all_pre)+1]]    <- r$presso
}

res <- rbindlist(all_res, fill = TRUE); het <- rbindlist(all_het, fill = TRUE)
ple <- rbindlist(all_ple, fill = TRUE); pre <- rbindlist(all_pre, fill = TRUE)

if (!nrow(res)) stop("No MR results produced")
res[, OR    := exp(b)]
res[, OR_lo := exp(b - 1.96*se)]
res[, OR_hi := exp(b + 1.96*se)]
setorder(res, pval)

fwrite(res, "results/tables/mr_primary_results_hg38.tsv", sep = "\t")
fwrite(het, "results/tables/mr_heterogeneity_hg38.tsv",  sep = "\t")
fwrite(ple, "results/tables/mr_pleiotropy_hg38.tsv",     sep = "\t")
fwrite(pre, "results/tables/mr_presso_hg38.tsv",         sep = "\t")

# Per-(source, mode) Bonferroni. Multi-tissue Bonferroni: divide by unique genes per source.
summary_tbl <- res[, .(n_gene = uniqueN(gene),
                       n_row  = .N,
                       min_p  = min(pval)), by = .(source, mode, method)]
print(summary_tbl)

# Tier 1: genes significant at Bonferroni 0.05 / n_gene in top_snp Wald
for (src in unique(res$source)) {
  sub <- res[source == src & mode == "top_snp"]
  if (!nrow(sub)) next
  n_g <- uniqueN(sub$gene)
  a <- 0.05 / n_g
  n_sig <- sum(sub$pval < a)
  cat(sprintf("  %s  top_snp Bonf (0.05/%d = %.2e): %d sig\n", src, n_g, a, n_sig))
}
cat(sprintf("\nTotal result rows: %d across %d genes (x %d sources)\n",
            nrow(res), uniqueN(res$gene), uniqueN(res$source)))
