#!/usr/bin/env Rscript
# 09_susie_ager_mhc.R — SuSiE multi-variant fine-mapping of AGER MHC cis region
# to resolve the pQTL vs eQTL / GWAS discordance (single-variant coloc.abf gave
# pQTL × parodon_oper PP.H4=0.103 PP.H3=0.840 while eQTLGen × parodon_oper H4=0.834).
#
# Workflow:
#   1. Extract AGER cis region (chr6:32,180,921 ±500kb = 31.68M-32.68M) from
#      pQTL (UKB-PPP) and FinnGen K11_PARODON_OPER.
#   2. Intersect SNPs with 1000G EUR hg38 reference (chr6 bfile).
#   3. Build LD matrix via plink2 --r-square (GCTA-form) on EUR reference.
#   4. Run susie_rss() per dataset with L=10 (max credible sets).
#   5. coloc::coloc.susie() on the two SuSiE objects — pairwise per-CS PP.H4.

suppressPackageStartupMessages({
  library(data.table); library(coloc); library(susieR); library(Matrix)
})
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))

TABIX  <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
PLINK2 <- "data/reference/plink2/plink2"
LD_BFILE <- "/mnt/data3t/drugableMR/data/reference/1000G_EUR_hg38/per_chr/chr6"

CHR <- "6"
TSS <- 32180921L
WIN <- 500000L
LO  <- TSS - WIN; HI <- TSS + WIN
# Narrow down if MHC is too dense — start with ±500kb
cat(sprintf("=== AGER MHC SuSiE (chr%s:%d-%d, window ±%dkb) ===\n",
            CHR, LO, HI, WIN/1000))

# ---- Paths ----
PQTL_FILE <- "data/pqtl/ukb_ppp/ager/AGER_Q15109_OID20756_v1_Inflammation/discovery_chr6_AGER:Q15109:OID20756:v1:Inflammation.gz"
GWAS_BGZ  <- "data/processed/finngen_K11_PARODON_OPER_harmonized.tsv.bgz"
TMP_DIR   <- "data/processed/susie_ager"
dir.create(TMP_DIR, recursive=TRUE, showWarnings=FALSE)

# ---- 1. Load pQTL cis region ----
cat("\n-- Loading pQTL AGER cis --\n")
pq <- fread(cmd=sprintf("zcat %s", PQTL_FILE), sep=" ", showProgress=FALSE)
pq <- pq[GENPOS >= LO & GENPOS <= HI & INFO >= 0.7]
pq[, MAF := pmin(A1FREQ, 1-A1FREQ)]
pq <- pq[MAF > 0.01]                           # tighten MAF for SuSiE stability in MHC
pq[, `:=`(ak = pmin(ALLELE0, ALLELE1),
          bk = pmax(ALLELE0, ALLELE1))]
pq <- pq[order(-LOG10P)][!duplicated(paste(GENPOS, ak, bk, sep="_"))]
cat(sprintf("  pQTL rows: %d  median N=%d\n", nrow(pq), as.integer(median(pq$N))))

# ---- 2. Load FinnGen parodon_oper cis region ----
cat("\n-- Loading FinnGen parodon_oper cis --\n")
reg <- sprintf("chr%s:%d-%d", CHR, LO, HI)
txt <- system2(TABIX, c(GWAS_BGZ, reg), stdout=TRUE)
gw <- fread(text=txt, sep="\t",
            col.names=c("SNP","chr","pos","effect_allele","other_allele",
                        "eaf","beta","se","pval","N"))
gw[, `:=`(pos = as.integer(pos),
          ak  = pmin(effect_allele, other_allele),
          bk  = pmax(effect_allele, other_allele))]
gw[, maf := pmin(eaf, 1-eaf)]
gw <- gw[maf > 0.01 & !is.na(beta) & !is.na(se) & se > 0]
cat(sprintf("  FinnGen rows: %d\n", nrow(gw)))

# ---- 3. Merge pQTL × GWAS ----
cat("\n-- Merge pQTL × GWAS --\n")
both <- merge(
  pq[, .(pos=GENPOS, ak, bk, ea_p=ALLELE1, b_p=BETA, se_p=SE,
         MAF_p=MAF, N_p=N, p_p=10^(-LOG10P))],
  gw[, .(pos, ak, bk, ea_o=effect_allele, b_o=beta, se_o=se,
         maf_o=maf, N_o=N, p_o=pval)],
  by=c("pos","ak","bk"))
flip <- both$ea_p != both$ea_o
both[flip, b_p := -b_p]
cat(sprintf("  shared SNPs: %d\n", nrow(both)))
both[, snp_id := sprintf("chr%s:%d_%s_%s", CHR, pos, ak, bk)]

# ---- 4. Build LD matrix from 1000G EUR ----
cat("\n-- Build LD matrix from 1000G EUR (plink2) --\n")
# Find matching SNPs in the chr6 bim file
bim <- fread(paste0(LD_BFILE, ".bim"),
             col.names=c("chr","id","cm","pos","a1","a2"))
bim[, `:=`(ak = pmin(a1,a2), bk = pmax(a1,a2))]
bim_match <- merge(bim, both[, .(pos, ak, bk, snp_id)], by=c("pos","ak","bk"))
cat(sprintf("  bim ∩ summary: %d SNPs\n", nrow(bim_match)))

# Use plink2 to extract and get LD via --r-unphased-square bin
extract_file <- file.path(TMP_DIR, "extract.txt")
writeLines(bim_match$id, extract_file)

ld_prefix <- file.path(TMP_DIR, "ager_ld")
plink_cmd <- c(
  "--bfile", LD_BFILE,
  "--extract", extract_file,
  "--r-unphased", "square", "bin",
  "--out", ld_prefix)
cat(sprintf("  plink2 %s\n", paste(plink_cmd, collapse=" ")))
rc <- system2(PLINK2, plink_cmd, stdout=file.path(TMP_DIR, "plink.log"),
              stderr=file.path(TMP_DIR, "plink.err"))
cat(sprintf("  plink2 exit: %d\n", rc))
if (rc != 0) {
  cat("plink.err tail:\n"); writeLines(tail(readLines(file.path(TMP_DIR, "plink.err"))))
  stop("plink2 LD build failed")
}

# Read LD matrix (binary square, row-major float64)
ld_bin <- file.path(TMP_DIR, paste0(basename(ld_prefix), ".unphased.vcor1.bin"))
if (!file.exists(ld_bin)) {
  # try alternate naming
  alts <- list.files(TMP_DIR, pattern="vcor|ld.*bin", full.names=TRUE)
  cat("  searching for LD bin, found:", paste(basename(alts), collapse=", "), "\n")
  if (length(alts)) ld_bin <- alts[1]
}
ld_vars_file <- paste0(ld_bin, ".vars")  # plink2 v2.0: file is <prefix>.vcor1.bin.vars
if (!file.exists(ld_vars_file)) {
  alts <- list.files(TMP_DIR, pattern="vars$", full.names=TRUE)
  if (length(alts)) ld_vars_file <- alts[1]
}
cat(sprintf("  loading LD: %s\n", ld_bin))
ld_vars <- readLines(ld_vars_file)
n_ld <- length(ld_vars)
cat(sprintf("  LD matrix dim: %d × %d (from %d vars)\n", n_ld, n_ld, n_ld))
R <- matrix(readBin(ld_bin, "double", n_ld*n_ld, size=4),
            nrow=n_ld, byrow=FALSE)
# plink2 --r-unphased writes float32 (size=4)
if (any(is.na(R)) || any(!is.finite(R))) {
  cat("  NAs found in LD — attempting size=8 read instead\n")
  R <- matrix(readBin(ld_bin, "double", n_ld*n_ld, size=8),
              nrow=n_ld, byrow=FALSE)
}

# Align to our summary stats
bim_ld <- data.table(id=ld_vars)
bim_ld[, ord := seq_len(.N)]
match_df <- merge(bim_match, bim_ld, by="id")
setorder(match_df, ord)
cat(sprintf("  aligned SNPs (summary ∩ LD): %d\n", nrow(match_df)))
keep <- match_df$ord
R_use <- R[keep, keep]
# Ensure symmetry
R_use <- (R_use + t(R_use))/2
diag(R_use) <- 1

# Subset summary stats
both_use <- merge(both, match_df[, .(snp_id, ord)], by="snp_id")
setorder(both_use, ord)
stopifnot(nrow(both_use) == nrow(R_use))
cat(sprintf("  final aligned n=%d\n", nrow(both_use)))

# ---- 5. Run SuSiE-RSS on each trait ----
cat("\n-- susie_rss on pQTL --\n")
z_p <- both_use$b_p / both_use$se_p
N_p <- as.integer(median(both_use$N_p))
fit_p <- susie_rss(z = z_p, R = R_use, n = N_p, L = 10)
cs_p <- summary(fit_p)$cs
cat(sprintf("  pQTL: %d credible sets\n", if (is.null(cs_p)) 0 else nrow(cs_p)))
if (!is.null(cs_p)) print(cs_p)

cat("\n-- susie_rss on GWAS (parodon_oper) --\n")
z_o <- both_use$b_o / both_use$se_o
N_o <- as.integer(median(both_use$N_o))
fit_o <- susie_rss(z = z_o, R = R_use, n = N_o, L = 10)
cs_o <- summary(fit_o)$cs
cat(sprintf("  GWAS: %d credible sets\n", if (is.null(cs_o)) 0 else nrow(cs_o)))
if (!is.null(cs_o)) print(cs_o)

# ---- 6. coloc.susie — pairwise PP.H4 per (pQTL CS × GWAS CS) ----
cat("\n-- coloc.susie --\n")
D1 <- list(beta=both_use$b_p, varbeta=both_use$se_p^2, snp=both_use$snp_id,
           position=both_use$pos, N=N_p, type="quant", sdY=1,
           MAF=both_use$MAF_p, LD=R_use)
D2 <- list(beta=both_use$b_o, varbeta=both_use$se_o^2, snp=both_use$snp_id,
           position=both_use$pos, N=N_o, s=0.1, type="cc",
           MAF=both_use$maf_o, LD=R_use)
res_susie <- tryCatch(
  coloc.susie(fit_p, fit_o, p1=1e-4, p2=1e-4, p12=5e-6),
  error=function(e){cat("coloc.susie err:",conditionMessage(e),"\n"); NULL})

if (!is.null(res_susie) && !is.null(res_susie$summary)) {
  cat("\n=== coloc.susie pairwise results ===\n")
  print(res_susie$summary)
  sdt <- as.data.table(res_susie$summary)
  sdt[, gene := "AGER"]; sdt[, endpoint := "parodon_oper"]
  fwrite(sdt, "results/tables/susie_ager_mhc_parodon_oper.tsv", sep="\t")
  cat(sprintf("Saved: results/tables/susie_ager_mhc_parodon_oper.tsv\n"))

  # Find any CS with PP.H4 >= 0.5 — that's the rescued signal
  if ("PP.H4.abf" %in% names(sdt)) {
    best <- sdt[which.max(PP.H4.abf)]
    cat(sprintf("\n  Best CS pair: idx1=%s, idx2=%s, PP.H4=%.3f, PP.H3=%.3f\n",
                best$idx1, best$idx2, best$PP.H4.abf, best$PP.H3.abf))
  }
} else {
  cat("coloc.susie returned no summary — either no CS found in one dataset or algorithm failed\n")
}

# Save fit objects for downstream inspection
saveRDS(list(fit_p=fit_p, fit_o=fit_o, both=both_use, R=R_use, coloc=res_susie),
        "data/processed/susie_ager_parodon_oper.rds")
cat("\nDone.\n")
