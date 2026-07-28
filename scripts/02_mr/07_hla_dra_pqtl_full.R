#!/usr/bin/env Rscript
# 07_hla_dra_pqtl_full.R
# HLA-DRA pQTL (UKB-PPP full summary stats, chr6) → FinnGen HNSCC MR + coloc.abf.
# HLA-DRA serves as the MHC-II pathway proxy for HLA-DRB5 (which the 2,122-protein
# UKB-PPP subset did not cover).
#
# Inputs:
#   data/pqtl/ukb_ppp/hla_dra/HLA-DRA_P01903_OID20520_v1_Inflammation/discovery_chr6_*.gz
#       columns: CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA
#       build: GRCh38; effect allele = ALLELE1; N=33,657
#   data/processed/finngen_primary_harmonized.tsv.bgz (tabix-indexed, GRCh38)
#   data/reference/1000G_EUR_hg38/EUR.{bed,bim,fam} for LD clumping
#
# Outputs:
#   results/tables/mr_hla_dra_pqtl.tsv            (MR methods + instruments used)
#   results/tables/coloc_abf_hla_dra_pqtl.tsv     (full-data coloc.abf)
#   logs/07_hla_dra_pqtl_full.log

suppressPackageStartupMessages({
  library(data.table); library(coloc); library(TwoSampleMR)
  library(ieugwasr); library(rtracklayer); library(GenomicRanges)
})
setwd(Sys.getenv("DRUGMR_ROOT","/mnt/data3t/drugableMR"))
source("scripts/utils/config_loader.R"); cfg <- load_config()

TABIX   <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"
PLINK   <- "data/reference/plink/plink"
EUR_BF  <- "data/reference/1000G_EUR_hg38/EUR"
FG_BGZ  <- cfg$processed$finngen_primary
PQTL_GZ <- "data/pqtl/ukb_ppp/hla_dra/HLA-DRA_P01903_OID20520_v1_Inflammation/discovery_chr6_HLA-DRA:P01903:OID20520:v1:Inflammation.gz"

# HLA-DRA TSS in GRCh38 (Ensembl 111): chr6:32,439,878
TSS       <- 32439878
CIS_KB    <- 100        # ±100 kb window for MR instruments (matches eQTL config)
COLOC_KB  <- 500        # ±500 kb window for coloc
N_CASE <- 3942; N_CTRL <- 378749; N_OUT <- N_CASE + N_CTRL; S_OUT <- N_CASE / N_OUT
N_EXP  <- 33657

stopifnot(file.exists(PQTL_GZ), file.exists(FG_BGZ),
          file.exists(paste0(EUR_BF, ".bim")), file.exists(PLINK))

cat("HLA-DRA pQTL MR + coloc (UKB-PPP full sumstats)\n")
cat(sprintf("  TSS hg38: chr6:%d   cis ±%d kb   coloc ±%d kb   N_exp=%d\n",
            TSS, CIS_KB, COLOC_KB, N_EXP))

# --- 1. Load chr6 file, subset to coloc-wide window ---
cat("\n[1/5] Reading chr6 pQTL sumstats (~1M rows)...\n")
pq <- fread(cmd = paste("zcat", shQuote(PQTL_GZ)))
setnames(pq,
         old = c("CHROM","GENPOS","ID","ALLELE0","ALLELE1","A1FREQ","INFO","N","BETA","SE","LOG10P"),
         new = c("chr","pos","id","allele0","allele1","a1freq","info","n","beta","se","log10p"))
pq[, pval := pmax(10^(-log10p), 1e-300)]  # cap to avoid underflow→0 at extreme LOG10P
cat(sprintf("  chr6 rows: %d ; cis ±%d kb: %d ; coloc ±%d kb: %d\n",
            nrow(pq), CIS_KB,
            nrow(pq[abs(pos - TSS) <= CIS_KB * 1000]),
            COLOC_KB,
            nrow(pq[abs(pos - TSS) <= COLOC_KB * 1000])))

# --- 2. Build genome-wide-sig cis IVs, LD clump against 1000G EUR hg38 ---
cat(sprintf("\n[2/5] Building cis instruments (±%d kb, p<5e-8) + LD clumping...\n", CIS_KB))
cis <- pq[abs(pos - TSS) <= CIS_KB * 1000 & pval < 5e-8 & info > 0.8]
cis[, SNP := paste0("chr6:", pos)]
cat(sprintf("  cis-sig SNPs: %d ; unique positions: %d\n", nrow(cis), uniqueN(cis$pos)))

# Match to 1000G EUR hg38 bim by chr+pos+alleles; use its rs/ID for clumping
bim <- fread(paste0(EUR_BF, ".bim"),
             col.names = c("chr","rsid","cm","pos","a1","a2"))
bim <- bim[chr == 6 & pos >= TSS - CIS_KB * 1000 - 1 & pos <= TSS + CIS_KB * 1000 + 1]
cat(sprintf("  EUR-hg38 bim rows in cis window: %d\n", nrow(bim)))

# Merge on chr+pos + unordered allele pair
cis[, ak := pmin(allele0, allele1)]; cis[, bk := pmax(allele0, allele1)]
bim[, ak := pmin(a1, a2)];            bim[, bk := pmax(a1, a2)]
cis_j <- merge(cis, bim[, .(pos, rsid, a1_eur = a1, a2_eur = a2, ak, bk)],
               by = c("pos","ak","bk"))
cat(sprintf("  cis-sig ∩ EUR bim: %d\n", nrow(cis_j)))

if (!nrow(cis_j)) stop("no cis-sig SNPs match EUR reference — HLA-DRA cannot be instrumented in this window")

# LD-clump using local plink
cl <- tryCatch(
  ld_clump(dplyr::tibble(rsid = cis_j$rsid, pval = cis_j$pval, id = "HLA-DRA"),
           clump_r2 = 0.001, clump_kb = 10000, clump_p = 5e-8,
           plink_bin = normalizePath(PLINK), bfile = normalizePath(EUR_BF),
           pop = "EUR"),
  error = function(e) { cat("  clump ERR:", conditionMessage(e), "\n"); NULL })
if (is.null(cl) || !nrow(cl)) stop("LD clump produced 0 IVs")
cat(sprintf("  LD-clumped IVs: %d\n", nrow(cl)))

iv <- cis_j[rsid %in% cl$rsid][, .(rsid, pos, allele0, allele1, beta, se, pval, a1freq, n, SNP,
                                    a1_eur, a2_eur)]
cat("  IV preview:\n"); print(iv[order(pval)][1:min(5, .N)])

# --- 3. Look up each IV in FinnGen (tabix by chr:pos-pos) ---
cat("\n[3/5] Harmonizing IVs with FinnGen HNSCC ...\n")
query_fg <- function(pos_vec) {
  regs <- sprintf("chr6:%d-%d", pos_vec, pos_vec)
  out <- list()
  for (r in regs) {
    txt <- tryCatch(system2(TABIX, c(FG_BGZ, r), stdout = TRUE),
                    error = function(e) character(0))
    if (length(txt)) out[[length(out)+1]] <- fread(text = txt,
      col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
  }
  if (!length(out)) return(NULL)
  rbindlist(out, fill = TRUE)
}
fg <- query_fg(iv$pos)
if (is.null(fg) || !nrow(fg)) stop("no FinnGen rows for IVs")
cat(sprintf("  FinnGen rows returned: %d\n", nrow(fg)))

# Harmonize alleles (FinnGen effect_allele vs UKB ALLELE1) via chr:pos:allele-pair key
iv[, k := paste(pos, pmin(allele0, allele1), pmax(allele0, allele1), sep = "_")]
fg[, k := paste(pos, pmin(effect_allele, other_allele), pmax(effect_allele, other_allele), sep = "_")]
setkey(iv, k); setkey(fg, k)
ivh <- iv[fg, nomatch = 0L, on = "k",
          .(rsid, pos, allele0, allele1, beta_e = beta, se_e = se, pval_e = pval,
            eaf_e = a1freq, n_e = n,
            ea_o = effect_allele, oa_o = other_allele, beta_o = i.beta, se_o = i.se,
            pval_o = i.pval, eaf_o = eaf, N_o = N,
            SNP = i.SNP)]
cat(sprintf("  shared IVs after allele-pair match: %d\n", nrow(ivh)))

# Flip effect sign if alleles are oriented differently
flip <- ivh$allele1 != ivh$ea_o
ivh[(flip), `:=`(beta_e = -beta_e, eaf_e = 1 - eaf_e,
                 allele0 = allele1, allele1 = allele0)]
cat(sprintf("  flipped %d IVs to match FinnGen effect allele\n", sum(flip)))

fwrite(ivh, "results/tables/hla_dra_pqtl_iv_harmonized.tsv", sep = "\t")

# --- 4. MR via TwoSampleMR ---
cat("\n[4/5] Running MR ...\n")
exp_dat <- data.frame(SNP = ivh$rsid, beta.exposure = ivh$beta_e, se.exposure = ivh$se_e,
                      effect_allele.exposure = ivh$allele1, other_allele.exposure = ivh$allele0,
                      eaf.exposure = ivh$eaf_e, pval.exposure = ivh$pval_e,
                      exposure = "HLA-DRA_pQTL", id.exposure = "HLA-DRA",
                      samplesize.exposure = ivh$n_e)
out_dat <- data.frame(SNP = ivh$rsid, beta.outcome = ivh$beta_o, se.outcome = ivh$se_o,
                      effect_allele.outcome = ivh$ea_o, other_allele.outcome = ivh$oa_o,
                      eaf.outcome = ivh$eaf_o, pval.outcome = ivh$pval_o,
                      outcome = "FinnGen_HNSCC", id.outcome = "finngen_r12_C3_HAN",
                      samplesize.outcome = ivh$N_o)
hd <- harmonise_data(exp_dat, out_dat, action = 2)
cat(sprintf("  harmonised IVs: %d (kept %d)\n", nrow(hd), sum(hd$mr_keep)))
methods <- c("mr_wald_ratio","mr_ivw","mr_egger_regression","mr_weighted_median")
mr_res <- mr(hd, method_list = intersect(methods, mr_method_list()$obj))
cat("\n  MR results:\n"); print(mr_res)
if (nrow(hd[hd$mr_keep, ]) >= 3) {
  ple <- mr_pleiotropy_test(hd); het <- mr_heterogeneity(hd)
  cat("  Egger intercept:\n"); print(ple)
  cat("  Heterogeneity:\n"); print(het)
} else {
  ple <- NULL; het <- NULL
}
fwrite(as.data.table(mr_res), "results/tables/mr_hla_dra_pqtl.tsv", sep = "\t")
cat("Wrote results/tables/mr_hla_dra_pqtl.tsv\n")

# --- 4b. HEADSpAcE replication via ieugwasr (needs hg38->hg19 lift) ---
cat("\n[4b/5] HEADSpAcE (ieu-b-5123) replication ...\n")
CHAIN_38TO19 <- "data/reference/hg38ToHg19.over.chain"
if (file.exists(CHAIN_38TO19) && Sys.getenv("OPENGWAS_JWT") != "") {
  chain <- import.chain(CHAIN_38TO19)
  gr38 <- GRanges("chr6", IRanges(ivh$pos, ivh$pos))
  lo <- suppressWarnings(liftOver(gr38, chain))
  pos19 <- sapply(lo, function(x) if (!length(x)) NA_integer_ else as.integer(start(x)[1]))
  okp <- !is.na(pos19)
  cat(sprintf("  hg38→hg19 lifted: %d/%d\n", sum(okp), length(pos19)))
  if (sum(okp) > 0) {
    variants <- sprintf("6:%d", pos19[okp])
    rep_out <- tryCatch(
      ieugwasr::associations(variants = variants, id = "ieu-b-5123"),
      error = function(e) { cat("  ieugwasr ERR:", conditionMessage(e), "\n"); NULL })
    if (!is.null(rep_out) && nrow(rep_out)) {
      rep_out <- as.data.table(rep_out)
      setnames(rep_out, old = c("position","ea","nea","beta","se","p"),
                        new = c("pos_hg19","ea_rep","oa_rep","beta_rep","se_rep","p_rep"),
                        skip_absent = TRUE)
      # Flip rep beta to UKB effect allele orientation
      iv_sub <- ivh[okp]
      iv_sub[, pos_hg19 := pos19[okp]]
      rep_j <- merge(iv_sub[, .(rsid, pos, pos_hg19, allele1, allele0, beta_e, pval_e)],
                     rep_out[, .(pos_hg19, ea_rep, oa_rep, beta_rep, se_rep, p_rep)],
                     by = "pos_hg19", allow.cartesian = TRUE)
      flip_r <- rep_j$allele1 != rep_j$ea_rep
      rep_j[(flip_r), beta_rep := -beta_rep]
      cat(sprintf("  replication SNPs: %d\n", nrow(rep_j)))
      print(rep_j[order(pval_e)][1:min(5, .N)])
      fwrite(rep_j, "results/tables/mr_hla_dra_pqtl_replication.tsv", sep = "\t")
      # IVW in HEADSpAcE
      if (nrow(rep_j) >= 2) {
        w <- 1 / rep_j$se_rep^2
        b_ivw <- sum(rep_j$beta_rep * w) / sum(w)
        se_ivw <- sqrt(1 / sum(w))
        p_ivw <- 2 * pnorm(abs(b_ivw / se_ivw), lower.tail = FALSE)
        cat(sprintf("  HEADSpAcE IVW: b=%.3f se=%.3f p=%.2e (OR=%.3f)\n",
                    b_ivw, se_ivw, p_ivw, exp(b_ivw)))
      } else if (nrow(rep_j) == 1) {
        cat(sprintf("  HEADSpAcE Wald: b=%.3f se=%.3f p=%.2e (OR=%.3f)\n",
                    rep_j$beta_rep[1], rep_j$se_rep[1], rep_j$p_rep[1], exp(rep_j$beta_rep[1])))
      }
    } else cat("  no HEADSpAcE rows returned\n")
  }
} else {
  cat("  [skip] no hg38->hg19 chain OR no OPENGWAS_JWT env set\n")
}

# --- 5. Full-data coloc.abf on ±COLOC_KB window ---
cat(sprintf("\n[5/5] Full-data coloc.abf (±%d kb) ...\n", COLOC_KB))
reg <- pq[abs(pos - TSS) <= COLOC_KB * 1000 & info > 0.8]
reg[, k := paste(pos, pmin(allele0, allele1), pmax(allele0, allele1), sep = "_")]
cat(sprintf("  pQTL SNPs in coloc window: %d\n", nrow(reg)))

fg_reg_cmd <- sprintf("chr6:%d-%d", TSS - COLOC_KB * 1000, TSS + COLOC_KB * 1000)
fg_reg_txt <- system2(TABIX, c(FG_BGZ, fg_reg_cmd), stdout = TRUE)
fg_reg <- fread(text = fg_reg_txt,
  col.names = c("SNP","chr","pos","effect_allele","other_allele","eaf","beta","se","pval","N"))
fg_reg[, k := paste(pos, pmin(effect_allele, other_allele), pmax(effect_allele, other_allele), sep = "_")]
cat(sprintf("  FinnGen SNPs in coloc window: %d\n", nrow(fg_reg)))

# Merge by chr:pos + unordered allele pair
setkey(reg, k); setkey(fg_reg, k)
both <- reg[fg_reg, nomatch = 0L, on = "k",
            .(SNP = i.SNP, pos, allele0, allele1,
              beta_e = beta, se_e = se, p_e = pval, eaf_e = a1freq,
              ea_o = effect_allele, oa_o = other_allele,
              beta_o = i.beta, se_o = i.se, p_o = i.pval, eaf_o = i.eaf)]
flip <- both$allele1 != both$ea_o
both[(flip), beta_e := -beta_e]
both <- unique(both, by = "SNP")
cat(sprintf("  merged SNPs for coloc: %d\n", nrow(both)))

if (nrow(both) < 50) {
  cat("  [skip] too few shared SNPs for coloc\n")
} else {
  # pQTL is a quantitative trait; use varbeta directly
  D1 <- list(beta = both$beta_e, varbeta = both$se_e^2, snp = both$SNP,
             N = N_EXP, MAF = pmin(both$eaf_e, 1 - both$eaf_e),
             type = "quant", sdY = 1)
  D2 <- list(beta = both$beta_o, varbeta = both$se_o^2, snp = both$SNP,
             N = N_OUT, s = S_OUT, type = "cc",
             MAF = pmin(both$eaf_o, 1 - both$eaf_o))
  res <- coloc.abf(D1, D2)
  cat(sprintf("\n  PP.H0=%.3f  H1=%.3f  H2=%.3f  H3=%.3f  H4=%.3f\n",
              res$summary[["PP.H0.abf"]], res$summary[["PP.H1.abf"]],
              res$summary[["PP.H2.abf"]], res$summary[["PP.H3.abf"]],
              res$summary[["PP.H4.abf"]]))
  out <- data.table(
    gene = "HLA-DRA", source = "UKB-PPP", region_kb = COLOC_KB, n_snp = nrow(both),
    PP_H0 = res$summary[["PP.H0.abf"]], PP_H1 = res$summary[["PP.H1.abf"]],
    PP_H2 = res$summary[["PP.H2.abf"]], PP_H3 = res$summary[["PP.H3.abf"]],
    PP_H4 = res$summary[["PP.H4.abf"]])
  fwrite(out, "results/tables/coloc_abf_hla_dra_pqtl.tsv", sep = "\t")
  cat("Wrote results/tables/coloc_abf_hla_dra_pqtl.tsv\n")
}

cat("\n=== DONE: HLA-DRA pQTL MR + coloc ===\n")
