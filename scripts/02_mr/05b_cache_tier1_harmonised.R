#!/usr/bin/env Rscript
# Cache Tier-1 UKB-PPP pQTL instruments harmonised against FinnGen HNSCC for
# downstream sensitivity analyses (SFig3). Output a TwoSampleMR-style
# harmonised data.frame as data/processed/pqtl_tier1_harmonised.rds.

suppressPackageStartupMessages({
  library(data.table); library(TwoSampleMR)
})
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))

OUT  <- "data/processed/pqtl_tier1_harmonised.rds"
UKB  <- "data/synapse/ukb-e5-0.001.csv"
FG   <- "data/processed/finngen_primary_harmonized.tsv.bgz"
TABIX<- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

TIER1 <- c("AGER","HLA-E","FKBPL","CHMP1A","MESD","RBP7")

ukb <- fread(UKB)
# Columns: SNP Chr BP A1 A2 Freq Gene b SE p UniProt ensembl_id gene_start gene_end
# Effect allele = A1; GRCh38
iv <- ukb[Gene %in% TIER1, .(gene = Gene, rsid = SNP,
                              chr = Chr, pos = BP,
                              ea = A1, oa = A2, eaf = Freq,
                              beta_exp = b, se_exp = SE, pval_exp = p)]
cat("UKB-PPP Tier-1 IVs:\n"); print(table(iv$gene))

# For each IV, fetch FinnGen row by tabix
fetch_fg <- function(chr, pos) {
  reg <- sprintf("chr%s:%d-%d", chr, pos, pos)
  txt <- tryCatch(system2(TABIX, c(FG, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt,
        col.names = c("SNP","chr_fg","pos_fg","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

rows <- list()
for (i in seq_len(nrow(iv))) {
  r <- iv[i]
  fg <- fetch_fg(r$chr, r$pos)
  if (is.null(fg) || !nrow(fg)) next
  # allele-pair match (unordered)
  fg[, ak := pmin(effect_allele, other_allele)]
  fg[, bk := pmax(effect_allele, other_allele)]
  r_ak <- pmin(r$ea, r$oa); r_bk <- pmax(r$ea, r$oa)
  fg_m <- fg[ak == r_ak & bk == r_bk]
  if (!nrow(fg_m)) next
  fg_m <- fg_m[1]
  # Harmonise effect allele to exposure
  flip <- fg_m$effect_allele != r$ea
  b_out <- if (flip) -fg_m$beta else fg_m$beta
  ea_out <- r$ea; oa_out <- r$oa
  rows[[length(rows)+1]] <- data.frame(
    SNP = r$rsid, exposure = r$gene,
    id.exposure = r$gene, outcome = "FinnGen_HNSCC",
    id.outcome = "finngen_r12_C3_HAN",
    effect_allele.exposure = r$ea, other_allele.exposure = r$oa,
    beta.exposure = r$beta_exp, se.exposure = r$se_exp,
    pval.exposure = r$pval_exp, eaf.exposure = r$eaf,
    samplesize.exposure = 33657,
    effect_allele.outcome = ea_out, other_allele.outcome = oa_out,
    beta.outcome = b_out, se.outcome = fg_m$se,
    pval.outcome = fg_m$pval, eaf.outcome = if (flip) 1 - fg_m$eaf else fg_m$eaf,
    samplesize.outcome = fg_m$N,
    mr_keep = TRUE,
    stringsAsFactors = FALSE)
}
dat <- do.call(rbind, rows)
cat(sprintf("harmonised rows: %d\n", nrow(dat)))
cat("per-gene:\n"); print(table(dat$exposure))

# Use TwoSampleMR's harmonise to set action/palindrome flags
dat <- harmonise_data(
  exposure_dat = data.frame(SNP = dat$SNP, exposure = dat$exposure,
                             id.exposure = dat$id.exposure,
                             effect_allele.exposure = dat$effect_allele.exposure,
                             other_allele.exposure = dat$other_allele.exposure,
                             beta.exposure = dat$beta.exposure, se.exposure = dat$se.exposure,
                             pval.exposure = dat$pval.exposure, eaf.exposure = dat$eaf.exposure,
                             samplesize.exposure = dat$samplesize.exposure),
  outcome_dat  = data.frame(SNP = dat$SNP, outcome = dat$outcome,
                             id.outcome = dat$id.outcome,
                             effect_allele.outcome = dat$effect_allele.outcome,
                             other_allele.outcome = dat$other_allele.outcome,
                             beta.outcome = dat$beta.outcome, se.outcome = dat$se.outcome,
                             pval.outcome = dat$pval.outcome, eaf.outcome = dat$eaf.outcome,
                             samplesize.outcome = dat$samplesize.outcome),
  action = 2)

saveRDS(dat, OUT)
cat("wrote", OUT, "rows:", nrow(dat), "\n")
