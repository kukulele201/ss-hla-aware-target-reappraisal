#!/usr/bin/env Rscript
# 14_shungin2019_tier12_validation.R  — Task 4 (Shungin 2019 replication)
# Per-file parsers because the 4 downloaded Shungin files have different schemas:
#   (1) EUR_perio_incl_HCHSSOL.txt         GLIDE meta METAL format, hg19 chr:pos
#   (2) EUR_looseteeth_clean_GC.txt        simple METAL, hg19 chr:pos
#   (3) perio_looseteeth_combined.txt      MTAG-like with Z + rsid + chr:pos
#   (4) EUR_bleedinggums.txt               UKB BOLT-LMM, hg19 chr:pos explicit
#
# Output: results/tables/shungin2019_tier12_wald.tsv

suppressPackageStartupMessages({
  library(data.table); library(yaml)
  library(rtracklayer); library(GenomicRanges)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root=getwd())

CHAIN <- import.chain(cfg$data$reference$hg38_to_hg19)

CANDIDATES <- data.table(
  gene     = c("FGF2","CXCL8","AKT3","AGER"),
  mr_beta  = c(+0.0383, +0.3390, -0.420, -0.1268),
  mr_or    = c(1.039, 1.404, 0.657, 0.881),
  mr_pval  = c(9.8e-3, 5.6e-3, 2.7e-3, 6.7e-3),
  stage_a_endpoint = c("sensitivity","hard_endpoint","parodon_oper","parodon_oper"))

# ---- Load UKB-PPP IVs, liftover hg38->hg19 ----
pq <- fread(cfg$data$pqtl$ukb_ppp$clumped_001)
setnames(pq, c("SNP","Chr","BP","A1","A2","Freq","Gene","b","SE","p",
               "UniProt","ensembl_id","gene_start","gene_end"))
pq_c <- pq[Gene %in% CANDIDATES$gene]
pq_c[, Chr := as.character(Chr)]
# dedup by Gene + SNP (some rsIDs appear multiple times with tiny β variation)
pq_c <- pq_c[order(p)][!duplicated(paste(Gene, SNP))]
cat(sprintf("UKB-PPP IVs for 4 candidates (deduped): %d\n", nrow(pq_c)))

gr <- GRanges(seqnames=paste0("chr", pq_c$Chr), IRanges(pq_c$BP, pq_c$BP))
mcols(gr)$SNP <- pq_c$SNP
lifted <- liftOver(gr, CHAIN)
pq_c$BP_hg19 <- sapply(lifted, function(x)
  if (length(x) == 1) start(x) else NA_integer_)
pq_c <- pq_c[!is.na(BP_hg19)]
pq_c[, `:=`(ak = pmin(A1,A2), bk = pmax(A1,A2))]
cat(sprintf("Lifted to hg19: %d\n", nrow(pq_c)))

# ---- Parser helpers ----
wald <- function(b_exp, se_exp, b_out, se_out) {
  b  <- b_out / b_exp
  se <- sqrt((se_out^2 / b_exp^2) + (b_out^2 * se_exp^2 / b_exp^4))
  p  <- 2 * pnorm(-abs(b/se))
  list(b=b, se=se, p=p)
}

parse_metal_chrpos <- function(path, b_col="Effect", se_col="StdErr",
                               p_col="P-value", maxlines=NULL) {
  d <- fread(path, fill=Inf, showProgress=FALSE,
             select = c("MarkerName","Allele1","Allele2",b_col,se_col,p_col))
  setnames(d, c("MarkerName","Allele1","Allele2",b_col,se_col,p_col),
              c("MarkerName","Allele1","Allele2","b","se","p"))
  # Strict chr:pos filter — some rows may have different MarkerName format
  d <- d[grepl("^[0-9XY]+:[0-9]+$", MarkerName)]
  parts <- tstrsplit(d$MarkerName, ":", fixed=TRUE)
  d[, chr := parts[[1]]]
  d[, pos := as.integer(parts[[2]])]
  d[, `:=`(A1 = toupper(Allele1), A2 = toupper(Allele2))]
  d[, `:=`(ak = pmin(A1,A2), bk = pmax(A1,A2))]
  d[, .(chr, pos, ea=A1, b, se, p, ak, bk)]
}

parse_bolt_ukb <- function(path) {
  d <- fread(path, showProgress=FALSE, fill=Inf,
             select = c("CHR","BP","ALLELE1","ALLELE0","BETA","SE","P_BOLT_LMM_INF"))
  setnames(d, c("CHR","BP","ALLELE1","ALLELE0","BETA","SE","P_BOLT_LMM_INF"),
              c("chr","pos","ea","oa","b","se","p"))
  d[, chr := as.character(chr)]
  d[, pos := as.integer(pos)]
  d[, `:=`(ea = toupper(ea), oa = toupper(oa))]
  d[, `:=`(ak = pmin(ea,oa), bk = pmax(ea,oa))]
  d[, .(chr, pos, ea, b, se, p, ak, bk)]
}

parse_mtag <- function(path) {
  # perio_looseteeth_combined: has beta/se columns AND Zscore — prefer beta
  d <- fread(path, fill=Inf, showProgress=FALSE,
             select = c("MarkerName","Allele1","Allele2","Zscore","p","CHR","POS","beta","se"))
  # beta/se may arrive as character due to mixed-type rows; coerce
  d[, beta := suppressWarnings(as.numeric(beta))]
  d[, se   := suppressWarnings(as.numeric(se))]
  d[, p    := suppressWarnings(as.numeric(p))]
  d <- d[!is.na(beta) & !is.na(se) & se > 0]
  setnames(d, c("Allele1","Allele2","CHR","POS","beta","se","p"),
              c("A1","A2","chr","pos","b","se","p"))
  d[, chr := as.character(chr)]
  d[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
  d[, `:=`(ak = pmin(A1,A2), bk = pmax(A1,A2))]
  d[, .(chr, pos, ea=A1, b, se, p, ak, bk)]
}

SOURCES <- list(
  perio_incl               = list(path="data/gwas/shungin2019/EUR_perio_incl_HCHSSOL.txt",
                                   parser=parse_metal_chrpos),
  ukb_looseteeth           = list(path="data/gwas/shungin2019/EUR_looseteeth_clean_GC.txt",
                                   parser=parse_metal_chrpos),
  perio_looseteeth_combined = list(path="data/gwas/shungin2019/perio_looseteeth_combined.txt",
                                    parser=parse_mtag),
  ukb_bleeding             = list(path="data/gwas/shungin2019/EUR_bleedinggums.txt",
                                   parser=parse_bolt_ukb))

all_results <- list()
for (src_name in names(SOURCES)) {
  cat(sprintf("\n========== %s ==========\n", src_name))
  src <- SOURCES[[src_name]]
  sh <- tryCatch(src$parser(src$path),
                 error = function(e){cat("parse err:",conditionMessage(e),"\n"); NULL})
  if (is.null(sh) || !nrow(sh)) next
  cat(sprintf("  rows: %d\n", nrow(sh)))

  merged <- merge(
    pq_c[, .(SNP, Gene, chr=Chr, BP=BP_hg19, A1_pq=A1, b_pq=b, se_pq=SE, p_pq=p, ak, bk)],
    sh  [, .(chr, pos, ea_sh=ea, b_sh=b, se_sh=se, p_sh=p, ak, bk)],
    by.x=c("chr","BP","ak","bk"), by.y=c("chr","pos","ak","bk"))
  cat(sprintf("  merged IVs (UKB-PPP ∩ source): %d\n", nrow(merged)))

  if (!nrow(merged)) next

  # Harmonize allele orientation (use_allele_1 from pQTL as reference)
  flip <- merged$A1_pq != merged$ea_sh
  merged[flip, b_pq := -b_pq]

  # Per-IV Wald
  w <- wald(merged$b_pq, merged$se_pq, merged$b_sh, merged$se_sh)
  merged[, `:=`(wald_b = w$b, wald_se = w$se, wald_p = w$p, source = src_name)]
  cat("\n  per-IV Wald:\n")
  print(merged[, .(source, Gene, SNP,
                   b_pq=round(b_pq,3), b_sh=round(b_sh,3),
                   wald_b=round(wald_b,3), wald_se=round(wald_se,3),
                   wald_p=signif(wald_p,3))])
  all_results[[src_name]] <- merged
}

if (!length(all_results)) {
  cat("No sources produced merged IVs. Done.\n"); quit(save="no")
}

all_dt <- rbindlist(all_results, fill=TRUE)
out_cols <- c("source","Gene","SNP","chr","BP","A1_pq","ea_sh",
              "b_pq","se_pq","p_pq","b_sh","se_sh","p_sh",
              "wald_b","wald_se","wald_p")
fwrite(all_dt[, ..out_cols], "results/tables/shungin2019_tier12_wald.tsv", sep="\t")

# ---- Per-gene IVW meta + direction concordance ----
cat("\n\n=== Per-gene IVW meta per source ===\n")
meta_rows <- all_dt[, {
  if (.N == 1) {
    list(n_iv=1L, b_ivw=as.numeric(wald_b[1]), se_ivw=as.numeric(wald_se[1]),
         p_ivw=as.numeric(wald_p[1]), Q_p=NA_real_, method="Wald")
  } else {
    wgts <- 1/(wald_se^2)
    b_ivw <- sum(wald_b * wgts) / sum(wgts)
    se_ivw <- sqrt(1/sum(wgts))
    p_ivw <- 2 * pnorm(-abs(b_ivw/se_ivw))
    Q <- sum(wgts * (wald_b - b_ivw)^2)
    Q_p <- pchisq(Q, .N-1, lower.tail=FALSE)
    list(n_iv=as.integer(.N), b_ivw=as.numeric(b_ivw),
         se_ivw=as.numeric(se_ivw), p_ivw=as.numeric(p_ivw),
         Q_p=as.numeric(Q_p), method="IVW")
  }
}, by=.(source, Gene)]
print(meta_rows[order(Gene, source)])
fwrite(meta_rows, "results/tables/shungin2019_tier12_meta.tsv", sep="\t")

# ---- Direction concordance report ----
cat("\n\n=== Direction concordance: Stage A MR (FinnGen) vs Shungin 2019 ===\n")
for (g in CANDIDATES$gene) {
  cr <- CANDIDATES[gene == g]
  cat(sprintf("\n  %s — Stage A (FinnGen %s): β=%.3f OR=%.3f p=%.2g\n",
              g, cr$stage_a_endpoint, cr$mr_beta, cr$mr_or, cr$mr_pval))
  for (src in unique(meta_rows$source)) {
    sub <- meta_rows[Gene == g & source == src]
    if (!nrow(sub)) { cat(sprintf("    Shungin %-28s : no IV\n", src)); next }
    same <- sign(sub$b_ivw) == sign(cr$mr_beta)
    cat(sprintf("    Shungin %-28s : n_iv=%d  b=%.3f  p=%.3g  %s\n",
                src, sub$n_iv, sub$b_ivw, sub$p_ivw,
                if (same) "✓ CONCORDANT" else "✗ discordant"))
  }
}
cat("\nDone.\n")
