#!/usr/bin/env Rscript
# 01_run_mr_primary.R
# TwoSampleMR primary analysis: Tier 1 druggable genes -> FinnGen HNSCC.
# Primary source: eQTLGen (rsid-based harmonization with FinnGen).
# Two MR modes per gene:
#   * top-SNP     -> Wald ratio
#   * all-cis     -> IVW + MR-Egger + weighted median; MR-PRESSO if >=4 IVs
# Output: master results table per (gene, mode, method).
#
# GTEx sources handled in a later script (requires chr:pos keying, since GTEx
# has no rsid column).

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(TwoSampleMR)
})
# PRESSO is slow (1000 sims per gene); skip in pass 1 — rerun on top hits later.
RUN_PRESSO <- as.logical(Sys.getenv("RUN_PRESSO", "FALSE"))
has_presso <- RUN_PRESSO && requireNamespace("MRPRESSO", quietly = TRUE)
if (has_presso) suppressPackageStartupMessages(library(MRPRESSO))
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R")
cfg <- load_config()

TABIX <- Sys.which("tabix")
if (TABIX == "") TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

finngen_bgz <- cfg$processed$finngen_primary
stopifnot(file.exists(finngen_bgz))
inst_dir <- cfg$processed$instruments_dir
USE_CLUMPED <- as.logical(Sys.getenv("USE_CLUMPED", "FALSE"))
if (USE_CLUMPED) {
  man_file <- file.path(inst_dir, "instruments_manifest_clumped.tsv")
  stopifnot(file.exists(man_file))
  man <- fread(man_file)
  man[, path_top := path_top_clumped]
  man[, path_all := path_all_clumped]
  man[, n_iv_all := n_iv_clumped]
  OUT_SUFFIX <- "_clumped"
  cat("Using LD-clumped instruments\n")
} else {
  man <- fread(file.path(inst_dir, "instruments_manifest.tsv"))
  OUT_SUFFIX <- ""
}
man_eq <- man[source == "eqtlgen"]
cat(sprintf("eQTLGen manifest: %d genes\n", nrow(man_eq)))

query_outcome <- function(chr, pos_lo, pos_hi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), pos_lo, pos_hi)
  txt <- tryCatch(system2(TABIX, c(finngen_bgz, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt,
        col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

mr_gene <- function(exp_file_top, exp_file_all, symbol) {
  top <- fread(exp_file_top)
  all <- fread(exp_file_all)
  chr <- unique(sub("^chr","", as.character(all$chr)))[1]
  pos_lo <- min(all$pos) - 1; pos_hi <- max(all$pos) + 1
  out <- query_outcome(chr, pos_lo, pos_hi)
  if (is.null(out) || !nrow(out)) return(NULL)

  fmt_exp <- function(df, id) format_data(as.data.frame(df), type="exposure",
      snp_col="SNP", beta_col="beta", se_col="se",
      effect_allele_col="effect_allele", other_allele_col="other_allele",
      eaf_col="eaf", pval_col="pval", samplesize_col="N_exp")
  fmt_out <- function(df) format_data(as.data.frame(df), type="outcome",
      snp_col="SNP", beta_col="beta", se_col="se",
      effect_allele_col="effect_allele", other_allele_col="other_allele",
      eaf_col="eaf", pval_col="pval", samplesize_col="N")

  # --- mode 1: top-SNP Wald
  top_exp <- fmt_exp(top, symbol); top_exp$id.exposure <- symbol; top_exp$exposure <- symbol
  out_tsm <- fmt_out(out);         out_tsm$id.outcome  <- "HNSCC"; out_tsm$outcome    <- "HNSCC"
  dh1 <- tryCatch(harmonise_data(top_exp, out_tsm, action = 2), error = function(e) NULL)
  res_top <- NULL
  if (!is.null(dh1) && sum(dh1$mr_keep) >= 1) {
    res_top <- as.data.table(mr(dh1, method_list = "mr_wald_ratio"))
    res_top[, `:=`(gene = symbol, mode = "top_snp", n_iv = sum(dh1$mr_keep))]
  }

  # --- mode 2: all-cis (IVW + sensitivity)
  res_all <- het <- ple <- presso_d <- NULL
  if (nrow(all) >= 2) {
    all_exp <- fmt_exp(all, symbol); all_exp$id.exposure <- symbol; all_exp$exposure <- symbol
    dh2 <- tryCatch(harmonise_data(all_exp, out_tsm, action = 2), error = function(e) NULL)
    if (!is.null(dh2) && sum(dh2$mr_keep) >= 2) {
      dh2k <- dh2[dh2$mr_keep, , drop = FALSE]
      n_iv <- nrow(dh2k)
      methods <- if (n_iv == 2) c("mr_ivw","mr_egger_regression")
                 else c("mr_ivw","mr_egger_regression","mr_weighted_median","mr_weighted_mode")
      res_all <- as.data.table(mr(dh2k, method_list = methods))
      res_all[, `:=`(gene = symbol, mode = "all_cis", n_iv = n_iv)]
      het <- as.data.table(mr_heterogeneity(dh2k))
      if (nrow(het)) het[, `:=`(gene = symbol)]
      if (n_iv >= 3) {
        ple <- as.data.table(mr_pleiotropy_test(dh2k))
        if (nrow(ple)) ple[, `:=`(gene = symbol)]
      }
      if (has_presso && n_iv >= 4) {
        presso_d <- tryCatch({
          pr <- MRPRESSO::mr_presso(
            BetaOutcome  = "beta.outcome",  BetaExposure = "beta.exposure",
            SdOutcome    = "se.outcome",    SdExposure   = "se.exposure",
            data         = dh2k,            NbDistribution = 1000,
            SignifThreshold = 0.05,         OUTLIERtest = TRUE,
            DISTORTIONtest = TRUE)
          data.table(gene = symbol,
                     n_iv = n_iv,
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
  list(res = rbind(res_top, res_all, fill = TRUE),
       het = het, ple = ple, presso = presso_d)
}

# Incremental append to disk so a crash leaves partial results, and progress is visible.
prog_file <- sprintf("results/tables/_mr_primary_progress%s.tsv", OUT_SUFFIX)
file.create(prog_file)
all_res <- list(); all_het <- list(); all_ple <- list(); all_pre <- list()
t0 <- Sys.time()
sink_log <- file("logs/mr_primary_progress.log", open = "wt")
on.exit(try(close(sink_log), silent = TRUE), add = TRUE)

for (i in seq_len(nrow(man_eq))) {
  row <- man_eq[i]
  if (i %% 20 == 0 || i == 1 || i == nrow(man_eq)) {
    msg <- sprintf("[%d/%d] %s  (n_iv_all=%d, top_p=%.2e, elapsed=%.1fs)\n",
                   i, nrow(man_eq), row$symbol, row$n_iv_all, row$top_pval,
                   as.numeric(difftime(Sys.time(), t0, units = "secs")))
    writeLines(msg, con = sink_log); flush(sink_log)
    cat(msg); flush.console()
  }
  r <- tryCatch(
    mr_gene(file.path(cfg$project$root, row$path_top),
            file.path(cfg$project$root, row$path_all), row$symbol),
    error = function(e) { message("  err: ", conditionMessage(e)); NULL })
  if (is.null(r)) next
  if (is.data.frame(r$res) && nrow(r$res)) {
    all_res[[length(all_res)+1]] <- r$res
    fwrite(r$res, prog_file, sep = "\t", append = file.exists(prog_file) && file.size(prog_file) > 0)
  }
  if (is.data.frame(r$het)    && nrow(r$het))    all_het[[length(all_het)+1]]    <- r$het
  if (is.data.frame(r$ple)    && nrow(r$ple))    all_ple[[length(all_ple)+1]]    <- r$ple
  if (is.data.frame(r$presso) && nrow(r$presso)) all_pre[[length(all_pre)+1]]    <- r$presso
}
close(sink_log)
res <- rbindlist(all_res, fill = TRUE)
het <- rbindlist(all_het, fill = TRUE)
ple <- rbindlist(all_ple, fill = TRUE)
pre <- rbindlist(all_pre, fill = TRUE)

if (nrow(res)) {
  res[, OR    := exp(b)]
  res[, OR_lo := exp(b - 1.96*se)]
  res[, OR_hi := exp(b + 1.96*se)]
  setorder(res, pval)
} else {
  stop("No MR results generated — check harmonization errors above.")
}

fwrite(res, sprintf("results/tables/mr_primary_results%s.tsv", OUT_SUFFIX), sep = "\t")
fwrite(het, sprintf("results/tables/mr_heterogeneity%s.tsv",   OUT_SUFFIX), sep = "\t")
fwrite(ple, sprintf("results/tables/mr_pleiotropy%s.tsv",      OUT_SUFFIX), sep = "\t")
fwrite(pre, sprintf("results/tables/mr_presso%s.tsv",          OUT_SUFFIX), sep = "\t")

n_tested <- uniqueN(res$gene)
alpha_bonf <- 0.05 / n_tested
n_sig <- sum(res[mode=="top_snp"]$pval < alpha_bonf)
cat(sprintf("\n=== Summary ===\n"))
cat(sprintf("  genes tested:           %d\n", n_tested))
cat(sprintf("  Bonferroni alpha:       %.2e (0.05/%d)\n", alpha_bonf, n_tested))
cat(sprintf("  top-SNP Bonf-sig genes: %d\n", n_sig))
cat(sprintf("  result rows total:      %d\n", nrow(res)))
cat(sprintf("\nTop 15 by top-SNP Wald p-value:\n"))
print(head(res[mode=="top_snp", .(gene, b, se, OR, OR_lo, OR_hi, pval, n_iv)], 15))
