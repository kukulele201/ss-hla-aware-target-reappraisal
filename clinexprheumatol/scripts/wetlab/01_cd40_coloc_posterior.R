#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(yaml)
})

SS_ROOT <- "/mnt/data3t/ss综合征"
setwd(SS_ROOT)
dir.create("results/wetlab", recursive = TRUE, showWarnings = FALSE)
source("scripts/utils/config_loader.R")
source("scripts/utils/harmonize_pair.R")
cfg <- load_config("config.yaml", root = SS_ROOT)

GENE_SYM <- "CD40"
GENE_CHR <- "20"
GENE_TSS_HG38 <- 46118316L
WIN <- 1000000L
PQTL_DIR <- "data/pqtl/ukb_ppp_full/CD40_P25942_OID20724_v1_Inflammation"
PQTL_FILE <- list.files(PQTL_DIR, pattern = "^discovery_chr20_.*gz$", full.names = TRUE)[1]
TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
BGZ <- cfg$processed$finngen_primary

meta <- fread("results/audit/ss_outcome_meta.tsv")
Nout <- meta$n_total[1]
Sout <- meta$s[1]
mr <- fread("results/mr/ss_pqtl_mr.tsv")
mr_b <- mr[Gene == GENE_SYM, b][1]
mr_dir_val <- sign(mr_b)

pq <- fread(cmd = sprintf("zcat '%s'", PQTL_FILE), sep = " ", showProgress = FALSE)
pq <- pq[GENPOS >= (GENE_TSS_HG38 - WIN) & GENPOS <= (GENE_TSS_HG38 + WIN)]
pq[, MAF := pmin(A1FREQ, 1 - A1FREQ)]
pq <- pq[INFO >= 0.7 & MAF > 0.005]
pq[, ak := pmin(ALLELE0, ALLELE1)]
pq[, bk := pmax(ALLELE0, ALLELE1)]
pq <- pq[order(-LOG10P)][!duplicated(paste(GENPOS, ak, bk, sep = "_"))]
N_pqtl <- as.integer(median(pq$N, na.rm = TRUE))

query_fg <- function(bgz, chr, plo, phi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr", "", as.character(chr)), plo, phi)
  txt <- tryCatch(system2(TABIX, c(bgz, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt, sep = "\t",
        col.names = c("SNP", "chr", "pos", "effect_allele", "other_allele", "eaf", "beta", "se", "pval", "N"))
}

out <- query_fg(BGZ, GENE_CHR, GENE_TSS_HG38 - WIN, GENE_TSS_HG38 + WIN)
stopifnot(!is.null(out), nrow(out) > 0)

exp_dt <- pq[, .(chr = GENE_CHR,
                 pos = GENPOS,
                 effect_allele = ALLELE1,
                 other_allele = ALLELE0,
                 beta = BETA,
                 se = SE,
                 eaf = A1FREQ,
                 varbeta_p = SE^2,
                 MAF_p = MAF,
                 LOG10P = LOG10P,
                 pvalue_p = 10^(-LOG10P),
                 pqtl_id = ID,
                 allele0 = ALLELE0,
                 allele1 = ALLELE1)]
out_dt <- out[, .(chr = sub("^chr", "", as.character(chr)),
                  pos = as.integer(pos),
                  effect_allele = effect_allele,
                  other_allele = other_allele,
                  beta = beta,
                  se = se,
                  eaf = eaf,
                  pval = pval,
                  SNP = SNP)]

merged <- harmonize_pair(exp_dt, out_dt,
                         maf_lo = cfg$params$palindrome_maf_lo,
                         maf_hi = cfg$params$palindrome_maf_hi)
if (!"pval_o" %in% names(merged) && "pval" %in% names(merged)) setnames(merged, "pval", "pval_o")
merged <- merged[order(pval_o)][!duplicated(key)]

D1 <- list(beta = merged$beta_e,
           varbeta = merged$se_e^2,
           snp = merged$key,
           N = N_pqtl,
           MAF = pmin(merged$eaf_e, 1 - merged$eaf_e),
           type = "quant",
           sdY = 1)
D2 <- list(beta = merged$beta_o,
           varbeta = merged$se_o^2,
           snp = merged$key,
           N = Nout,
           s = Sout,
           type = "cc",
           MAF = pmin(merged$eaf_o, 1 - merged$eaf_o))
res <- coloc.abf(D1, D2)
rr <- as.data.table(res$results)
setnames(rr, "snp", "key")
annot <- merged[, .(key, chr_e, pos_e, effect_allele_e, other_allele_e,
                    beta_e, se_e, eaf_e, MAF_p, LOG10P, pvalue_p, pqtl_id,
                    beta_o, se_o, eaf_o, pval_o, SNP, harm_action)]
rr <- merge(rr, annot, by = "key", all.x = TRUE)
rr[, coloc_summary_PP_H4 := res$summary[["PP.H4.abf"]]]
rr[, coloc_summary_PP_H3 := res$summary[["PP.H3.abf"]]]
rr[, mr_beta := mr_b]
rr[, mr_dir := mr_dir_val]
setorder(rr, -SNP.PP.H4, pval_o)
fwrite(rr, "results/wetlab/cd40_coloc_snp_posterior.tsv", sep = "\t")
top <- rr[1:min(.N, 100)]
fwrite(top, "results/wetlab/cd40_coloc_top100_variants.tsv", sep = "\t")

lead <- rr[which.max(SNP.PP.H4)]
cat("CD40 coloc summary PP.H4=", res$summary[["PP.H4.abf"]], "\n", sep = "")
cat("Top SNP posterior key=", lead$key, " SNP.PP.H4=", lead$SNP.PP.H4,
    " pqtl_id=", lead$pqtl_id, " finngen_snp=", lead$SNP, "\n", sep = "")
