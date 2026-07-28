#!/usr/bin/env Rscript
# 07_pqtl_coloc_meta_fixN.R — re-run FGF2 + CXCL8 pQTL coloc against the
# fixed-N 3-way meta (FG+UKB+MVP, 108,474 cases across 3 ancestries).
# Parameterized by GENE_SYM env var.
#
# Usage:
#   GENE_SYM=FGF2  Rscript scripts/03_coloc/07_pqtl_coloc_meta_fixN.R
#   GENE_SYM=CXCL8 Rscript scripts/03_coloc/07_pqtl_coloc_meta_fixN.R

suppressPackageStartupMessages({ library(data.table); library(coloc) })
ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"); setwd(ROOT)

GENE_SYM <- Sys.getenv("GENE_SYM")
stopifnot(nzchar(GENE_SYM))

GENE_CFG <- list(
  FGF2  = list(chr="4", tss=122826708, pqtl_dir="data/pqtl/ukb_ppp_full/FGF2_P09038_OID20503_v1_Inflammation"),
  CXCL8 = list(chr="4", tss= 73740568, pqtl_dir="data/pqtl/ukb_ppp/cxcl8/CXCL8_P10145_OID20631_v1_Inflammation"))
stopifnot(GENE_SYM %in% names(GENE_CFG))
CHR <- GENE_CFG[[GENE_SYM]]$chr
TSS <- GENE_CFG[[GENE_SYM]]$tss
PQTL_DIR <- GENE_CFG[[GENE_SYM]]$pqtl_dir
WIN <- 500000L
META_BGZ <- "data/processed/meta3way_K11_PARODON_OPER_harmonized_fixN.tsv.bgz"
TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

# Find pQTL file
# FGF2 dir needs downloading; CXCL8 dir already extracted
if (!dir.exists(PQTL_DIR) && GENE_SYM == "FGF2") {
  alt <- list.files("data/pqtl/ukb_ppp_full", pattern = "FGF2", full.names = TRUE)
  if (length(alt)) PQTL_DIR <- alt[1]
}
if (!dir.exists(PQTL_DIR)) {
  # Try baidu download folder
  alt <- Sys.glob(sprintf("/mnt/data3t/baiduDOWNLOAD/*/fgf2_*inflammation.tar"))
  if (length(alt) && GENE_SYM == "FGF2") {
    cat("Need to extract FGF2 tar:", alt[1], "\n")
    td <- "data/pqtl/ukb_ppp/fgf2"; dir.create(td, recursive=TRUE, showWarnings=FALSE)
    system2("tar", c("-xf", alt[1], "-C", td))
    PQTL_DIR <- list.dirs(td, recursive=FALSE)[1]
    cat("Extracted to:", PQTL_DIR, "\n")
  }
}
stopifnot(dir.exists(PQTL_DIR))
PQTL_FILE <- list.files(PQTL_DIR,
  pattern = sprintf("^discovery_chr%s_.*gz$", CHR), full.names = TRUE)[1]
stopifnot(file.exists(PQTL_FILE))

cat(sprintf("=== %s × META (3-way, N_eff median=1.1M) ===\n", GENE_SYM))
cat(sprintf("pQTL: %s\n", PQTL_FILE))
cat(sprintf("meta: %s  (N field now derived from sebeta+MAF)\n", META_BGZ))

# Load pQTL cis region
pq <- fread(cmd = sprintf("zcat %s", PQTL_FILE), sep=" ", showProgress=FALSE)
pq <- pq[GENPOS >= (TSS - WIN) & GENPOS <= (TSS + WIN)]
pq[, MAF := pmin(A1FREQ, 1 - A1FREQ)]
pq <- pq[INFO >= 0.7 & MAF > 0.005]
pq[, `:=`(ak = pmin(ALLELE0, ALLELE1), bk = pmax(ALLELE0, ALLELE1),
          varbeta_p = SE^2, p_pval = 10^(-LOG10P))]
pq <- pq[order(-LOG10P)][!duplicated(paste(GENPOS, ak, bk, sep="_"))]
N_p <- as.integer(median(pq$N, na.rm=TRUE))
cat(sprintf("  pQTL cis rows: %d  N=%d  Top SNP: BETA=%.3f LOG10P=%.1f\n",
            nrow(pq), N_p, pq[which.max(LOG10P), BETA],
            pq[which.max(LOG10P), LOG10P]))

# Query meta
reg <- sprintf("chr%s:%d-%d", CHR, TSS-WIN, TSS+WIN)
txt <- tryCatch(system2(TABIX, c(META_BGZ, reg), stdout=TRUE),
                error=function(e) character(0))
if (!length(txt)) {
  # try without chr prefix
  reg2 <- sprintf("%s:%d-%d", CHR, TSS-WIN, TSS+WIN)
  txt <- system2(TABIX, c(META_BGZ, reg2), stdout=TRUE)
}
out <- fread(text=txt, sep="\t",
             col.names=c("SNP","chr","pos","effect_allele","other_allele",
                         "eaf","beta","se","pval","N"))
cat(sprintf("  meta rows in cis: %d\n", nrow(out)))
out[, `:=`(pos = as.integer(pos),
           ak  = pmin(effect_allele, other_allele),
           bk  = pmax(effect_allele, other_allele))]

# Merge + harmonize
both <- merge(
  pq[, .(pos=GENPOS, ak, bk, ea_p=ALLELE1, b_p=BETA,
         varbeta_p, MAF_p=MAF, p_p=p_pval)],
  out[, .(SNP, pos, ak, bk, ea_o=effect_allele, b_o=beta, se_o=se,
          eaf_o=eaf, p_o=pval, N_o=N)],
  by = c("pos","ak","bk"))
flip <- both$ea_p != both$ea_o
both[(flip), b_p := -b_p]
both <- unique(both, by="SNP")
cat(sprintf("  shared SNPs: %d ; min meta p: %.2g\n",
            nrow(both), min(both$p_o, na.rm=TRUE)))
cat(sprintf("  meta N per-SNP: min=%d median=%d max=%d\n",
            min(both$N_o), as.integer(median(both$N_o)),
            max(both$N_o)))

# coloc
S_META <- 108474 / 1500474     # study s-fraction
N_META_TOTAL <- 1500474
D1 <- list(beta=both$b_p, varbeta=both$varbeta_p, snp=both$SNP,
           N=N_p, MAF=both$MAF_p, type="quant", sdY=1)
D2 <- list(beta=both$b_o, varbeta=both$se_o^2, snp=both$SNP,
           N=both$N_o, s=S_META, type="cc",
           MAF=pmin(both$eaf_o, 1-both$eaf_o))
res <- suppressMessages(coloc.abf(D1, D2))
pp4 <- res$summary[["PP.H4.abf"]]; pp3 <- res$summary[["PP.H3.abf"]]
tag <- ifelse(pp4>=0.8, "***HIGH***",
       ifelse(pp4>=0.5, "**suggestive**", ""))
cat(sprintf("\n=== Result ===\n"))
cat(sprintf("  PP.H0=%.3f H1=%.3f H2=%.3f H3=%.3f PP.H4=%.3f %s\n",
            res$summary[["PP.H0.abf"]], res$summary[["PP.H1.abf"]],
            res$summary[["PP.H2.abf"]], pp3, pp4, tag))

# Append to file
dir.create("results/tables", showWarnings=FALSE, recursive=TRUE)
out_row <- data.table(
  gene = GENE_SYM, source = "UKB-PPP_full",
  role = "parodon_oper_meta_fixN",
  n_snp = nrow(both), N_meta_median = as.integer(median(both$N_o)),
  PP_H0 = res$summary[["PP.H0.abf"]], PP_H1 = res$summary[["PP.H1.abf"]],
  PP_H2 = res$summary[["PP.H2.abf"]], PP_H3 = pp3, PP_H4 = pp4)
out_tsv <- sprintf("results/tables/pqtl_coloc_%s_meta_fixN.tsv", tolower(GENE_SYM))
fwrite(out_row, out_tsv, sep="\t")
cat(sprintf("\nSaved: %s\n", out_tsv))
