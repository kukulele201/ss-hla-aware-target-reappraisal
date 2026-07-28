#!/usr/bin/env Rscript
# 06_pqtl_coloc.R   (perio Stage B closure — generic per-protein)
#
# Direct cis-pQTL × FinnGen perio coloc.abf using FULL UKB-PPP discovery sumstats.
# Parameterized by env GENE_SYM + GENE_CHR + GENE_TSS_HG38 + PQTL_PANEL.
#
# Usage:
#   GENE_SYM=SUSD1 GENE_CHR=9 GENE_TSS_HG38=112247268 \
#     PQTL_DIR=data/pqtl/ukb_ppp_full/SUSD1_Q6UWL2_OID20072_v1_Cardiometabolic \
#     Rscript scripts/03_coloc/06_pqtl_coloc.R
#
# UKB-PPP discovery file schema (space-sep, hg38 native):
#   CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA
#   BETA per ALLELE1 (alt); LOG10P = -log10 p

suppressPackageStartupMessages({
  library(data.table); library(coloc); library(yaml)
})

ROOT <- Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR")
setwd(ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = ROOT)

GENE_SYM      <- Sys.getenv("GENE_SYM")
GENE_CHR      <- Sys.getenv("GENE_CHR")
GENE_TSS_HG38 <- as.integer(Sys.getenv("GENE_TSS_HG38", "0"))
PQTL_DIR      <- Sys.getenv("PQTL_DIR")
WIN           <- as.integer(Sys.getenv("WIN_BP", "500000"))
if (!nzchar(GENE_SYM)) stop("set GENE_SYM env var")
if (!nzchar(GENE_CHR)) stop("set GENE_CHR env var")
stopifnot(GENE_TSS_HG38 > 0, dir.exists(PQTL_DIR))

PQTL_FILE <- list.files(PQTL_DIR,
                        pattern = sprintf("^discovery_chr%s_.*gz$", GENE_CHR),
                        full.names = TRUE)[1]
stopifnot(file.exists(PQTL_FILE))

TABIX <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

ENDPOINTS <- list(
  primary = list(
    bgz   = cfg$processed$finngen_primary,
    Ncase = cfg$data$gwas$finngen_r12$primary$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$primary$n_controls
  ),
  sensitivity = list(
    bgz   = cfg$processed$finngen_sensitivity,
    Ncase = cfg$data$gwas$finngen_r12$sensitivity$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$sensitivity$n_controls
  ),
  hard_endpoint = list(
    bgz   = cfg$processed$finngen_hard_endpoint,
    Ncase = cfg$data$gwas$finngen_r12$hard_endpoint$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$hard_endpoint$n_controls
  ),
  parodon_oper = list(
    bgz   = cfg$processed$finngen_parodon_oper,
    Ncase = cfg$data$gwas$finngen_r12$parodon_oper$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$parodon_oper$n_controls
  ),
  parodon_oper_meta = list(
    bgz   = cfg$processed$meta_parodon_oper,
    Ncase = cfg$data$gwas$finngen_r12$parodon_oper_meta$n_cases,
    Nctrl = cfg$data$gwas$finngen_r12$parodon_oper_meta$n_controls
  )
)
# Filter to endpoints that have a downloaded + harmonized bgz
ENDPOINTS <- ENDPOINTS[sapply(ENDPOINTS, function(e) file.exists(e$bgz))]
for (r in names(ENDPOINTS)) {
  ENDPOINTS[[r]]$Nout <- ENDPOINTS[[r]]$Ncase + ENDPOINTS[[r]]$Nctrl
  ENDPOINTS[[r]]$Sout <- ENDPOINTS[[r]]$Ncase / ENDPOINTS[[r]]$Nout
}
cat(sprintf("Endpoints available for this run: %s\n",
            paste(names(ENDPOINTS), collapse = ", ")))

cat(sprintf("=== %s pQTL coloc  (chr%s:%d ±%d kb) ===\n",
            GENE_SYM, GENE_CHR, GENE_TSS_HG38, WIN/1000))
cat(sprintf("UKB-PPP file: %s\n", PQTL_FILE))

# Load cis pQTL region
pq <- fread(cmd = sprintf("zcat %s", PQTL_FILE), sep = " ", showProgress = FALSE)
cat(sprintf("  total chr%s rows: %d\n", GENE_CHR, nrow(pq)))
pq <- pq[GENPOS >= (GENE_TSS_HG38 - WIN) & GENPOS <= (GENE_TSS_HG38 + WIN)]
cat(sprintf("  cis rows: %d\n", nrow(pq)))
pq[, MAF := pmin(A1FREQ, 1 - A1FREQ)]
pq <- pq[INFO >= 0.7 & MAF > 0.005]
cat(sprintf("  after INFO>=0.7 & MAF>0.005: %d\n", nrow(pq)))
pq[, ak := pmin(ALLELE0, ALLELE1)]
pq[, bk := pmax(ALLELE0, ALLELE1)]
pq[, varbeta_p := SE^2]
pq[, p_pval   := 10^(-LOG10P)]
pq <- pq[order(-LOG10P)][!duplicated(paste(GENPOS, ak, bk, sep="_"))]
N_pqtl <- as.integer(median(pq$N, na.rm = TRUE))
cat(sprintf("  after dedup + N=%d\n", N_pqtl))
cat(sprintf("  Top SNP: chr%s:%d  BETA=%.3f  LOG10P=%.1f\n",
            GENE_CHR,
            pq[which.max(LOG10P), GENPOS],
            pq[which.max(LOG10P), BETA],
            pq[which.max(LOG10P), LOG10P]))

query_fg <- function(bgz, chr, plo, phi) {
  reg <- sprintf("chr%s:%d-%d", sub("^chr","",chr), plo, phi)
  txt <- tryCatch(system2(TABIX, c(bgz, reg), stdout = TRUE),
                  error = function(e) character(0))
  if (!length(txt)) return(NULL)
  fread(text = txt, sep = "\t",
        col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
}

results <- list()
for (er in names(ENDPOINTS)) {
  ep <- ENDPOINTS[[er]]
  cat(sprintf("\n=== Endpoint: %s ===\n", er))
  out <- query_fg(ep$bgz, GENE_CHR, GENE_TSS_HG38 - WIN, GENE_TSS_HG38 + WIN)
  if (is.null(out) || !nrow(out)) { cat("  no FinnGen rows\n"); next }
  cat(sprintf("  FinnGen rows: %d\n", nrow(out)))
  out[, pos := as.integer(pos)]
  out[, ak := pmin(effect_allele, other_allele)]
  out[, bk := pmax(effect_allele, other_allele)]
  both <- merge(
    pq[, .(pos = GENPOS, ak, bk, ea_p = ALLELE1, b_p = BETA,
           varbeta_p, MAF_p = MAF, p_p = p_pval)],
    out [, .(SNP, pos, ak, bk, ea_o = effect_allele, b_o = beta, se_o = se,
             eaf_o = eaf, p_o = pval)],
    by = c("pos","ak","bk"))
  if (!nrow(both)) { cat("  no merge\n"); next }
  flip <- both$ea_p != both$ea_o
  both[(flip), b_p := -b_p]
  before <- nrow(both)
  both <- unique(both, by = "SNP")
  cat(sprintf("  shared SNPs (after dedup by SNP): %d  (raw merge: %d)\n",
              nrow(both), before))
  cat(sprintf("  top FinnGen p in region: %.2g\n", min(both$p_o, na.rm = TRUE)))

  D1 <- list(beta = both$b_p, varbeta = both$varbeta_p, snp = both$SNP,
             N = N_pqtl, MAF = both$MAF_p, type = "quant", sdY = 1)
  D2 <- list(beta = both$b_o, varbeta = both$se_o^2, snp = both$SNP,
             N = ep$Nout, s = ep$Sout, type = "cc",
             MAF = pmin(both$eaf_o, 1 - both$eaf_o))
  res <- tryCatch(suppressMessages(coloc.abf(D1, D2)),
                  error = function(e) {cat("  coloc err:",conditionMessage(e),"\n"); NULL})
  if (is.null(res)) next
  tag <- ""
  if (res$summary[["PP.H4.abf"]] >= 0.8)      tag <- "  *** HIGH-CONFIDENCE pQTL coloc ***"
  else if (res$summary[["PP.H4.abf"]] >= 0.5) tag <- "  ** suggestive **"
  cat(sprintf("  PP.H0=%.3f H1=%.3f H2=%.3f H3=%.3f  PP.H4=%.3f%s\n",
              res$summary[["PP.H0.abf"]], res$summary[["PP.H1.abf"]],
              res$summary[["PP.H2.abf"]], res$summary[["PP.H3.abf"]],
              res$summary[["PP.H4.abf"]], tag))
  results[[length(results)+1]] <- data.table(
    gene = GENE_SYM, source = sprintf("UKB-PPP_full_chr%s", GENE_CHR), role = er,
    n_snp = nrow(both),
    PP_H0 = res$summary[["PP.H0.abf"]],
    PP_H1 = res$summary[["PP.H1.abf"]],
    PP_H2 = res$summary[["PP.H2.abf"]],
    PP_H3 = res$summary[["PP.H3.abf"]],
    PP_H4 = res$summary[["PP.H4.abf"]])
}

if (length(results)) {
  res_dt <- rbindlist(results, fill = TRUE)
  out_tsv <- sprintf("results/tables/pqtl_coloc_%s.tsv", tolower(GENE_SYM))
  fwrite(res_dt, out_tsv, sep = "\t")
  cat(sprintf("\n=== %s pQTL coloc summary (3 perio endpoints) ===\n", GENE_SYM))
  print(res_dt[, .(role, n_snp, PP_H4 = round(PP_H4,3), PP_H3 = round(PP_H3,3))])
  cat(sprintf("\nSaved: %s\n", out_tsv))
}
