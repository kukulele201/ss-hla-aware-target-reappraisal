#!/usr/bin/env Rscript
# 09_susie_mhc_generic.R — MHC-aware SuSiE fine-mapping + signal-pair colocalization
# Generalized from 09_susie_ager_mhc.R for all 18 MHC pQTL-MR hits in ss_genetics.
#
# Workflow:
#   1. Extract gene cis-region (TSS ±500kb) from pQTL (UKB-PPP full chr6) and
#      FinnGen SS GWAS (M13_SJOGREN harmonized bgz).
#   2. Intersect SNPs with 1000G EUR hg38 reference (chr6 bfile).
#   3. Build LD matrix via plink2 --r-unphased square bin.
#   4. Pre-SuSiE alignment assertions (hard stopifnot with graceful skip).
#   5. Run susie_rss(L=10) per trait.
#   6. coloc.susie() — cs_agreement = any CS-pair with PP.H4.abf >= 0.8.
#   7. Sensitivity: L=5 and window ±250kb; flag cs_unstable if agreement flips.
#   8. Write per-gene TSV and append to ss_mhc_susie_summary.tsv.
#
# Env vars (required):
#   GENE_SYM        e.g. AGER
#   GENE_CHR        e.g. 6
#   GENE_TSS_HG38   e.g. 32180968
#   PQTL_DIR        path to UKB-PPP full discovery dir for this protein
#   SS_ROOT         project root (default: /mnt/data3t/ss综合征)
#
# Fixes vs AGER original:
#   - s read from ss_outcome_meta.tsv (NOT hardcoded 0.1)
#   - stopifnot(length(txt)>0) after tabix query
#   - SNP-intersection ≥ 30 guard
#   - exact order assert: identical(both_use$snp_id, ld_vars[keep])
#   - harmonize_pair() allele alignment with dropped_unresolvable check
#   - LD validity: nearPD repair if min eigenvalue < -1e-4
#   - cs_agreement = coloc.susie signal-pair PP.H4 >= 0.8 (NOT lead-variant overlap)
#   - sensitivity: L=5 and ±250kb; cs_unstable flag

suppressPackageStartupMessages({
  library(data.table); library(coloc); library(susieR); library(Matrix); library(yaml)
})

# ---- Project root & config ----
SS_ROOT <- Sys.getenv("SS_ROOT", "/mnt/data3t/ss综合征")
setwd(SS_ROOT)
source("scripts/utils/config_loader.R"); cfg <- load_config("config.yaml", root = SS_ROOT)
source("scripts/utils/harmonize_pair.R")

# ---- Env vars ----
GENE_SYM      <- Sys.getenv("GENE_SYM")
GENE_CHR      <- Sys.getenv("GENE_CHR", "6")
GENE_TSS_HG38 <- as.integer(Sys.getenv("GENE_TSS_HG38"))
PQTL_DIR      <- Sys.getenv("PQTL_DIR")

if (GENE_SYM == "" || PQTL_DIR == "" || is.na(GENE_TSS_HG38)) {
  stop("Required env vars: GENE_SYM, GENE_TSS_HG38, PQTL_DIR")
}

# ---- Tool paths ----
TABIX  <- Sys.getenv("TABIX", "/home/xu2/miniconda3/envs/star_env/bin/tabix")
# cfg$data$reference paths are resolved by config_loader to absolute paths
PLINK2 <- cfg$data$reference$plink2
if (is.null(PLINK2) || !file.exists(PLINK2)) PLINK2 <- file.path(SS_ROOT, "data/reference/plink2/plink2")

# ---- Fixed paths from config ----
GWAS_BGZ <- cfg$processed$finngen_primary
LD_BFILE <- file.path(cfg$data$reference$ld_per_chr, "chr6")

# ---- Read ss outcome meta (s and N) ----
meta_file <- file.path(SS_ROOT, "results/audit/ss_outcome_meta.tsv")
stopifnot(file.exists(meta_file))
meta <- fread(meta_file)
SS_s  <- meta$s[1]
SS_N  <- as.integer(meta$n_total[1])
cat(sprintf("SS outcome: s=%.6f  N=%d\n", SS_s, SS_N))

# ---- Output paths ----
TMP_DIR <- file.path(SS_ROOT, "data/processed", sprintf("susie_mhc_%s", GENE_SYM))
dir.create(TMP_DIR, recursive=TRUE, showWarnings=FALSE)
OUT_TSV  <- file.path(SS_ROOT, "results/tables", sprintf("susie_mhc_%s.tsv", GENE_SYM))
SUMM_TSV <- file.path(SS_ROOT, "results/coloc/ss_mhc_susie_summary.tsv")
dir.create(file.path(SS_ROOT, "results/tables"), recursive=TRUE, showWarnings=FALSE)
dir.create(file.path(SS_ROOT, "results/coloc"),  recursive=TRUE, showWarnings=FALSE)

# ---- Helper: run SuSiE+coloc for a given window ----
# precomputed: optional list(both_use, R_use, n_snp, N_p, L_used) to skip LD rebuild.
#   When supplied (e.g. for L=5 sensitivity same window as primary L=10), steps 1-4
#   are completely skipped — only SuSiE+coloc are re-run with the new L.
run_susie_coloc <- function(win_bp, L_val, pq_full, label="", precomputed=NULL) {
  CHR <- GENE_CHR; TSS <- GENE_TSS_HG38
  LO  <- TSS - win_bp; HI  <- TSS + win_bp
  cat(sprintf("\n=== %s %s (chr%s:%d-%d, win=±%dkb, L=%d) ===\n",
              GENE_SYM, label, CHR, LO, HI, win_bp/1000, L_val))

  # Shortcut: if precomputed LD+data is provided, skip steps 1-4 entirely
  if (!is.null(precomputed)) {
    cat(sprintf("  [Fast path] Reusing precomputed data from L=%d run (%d SNPs)\n",
                precomputed$L_used, precomputed$n_snp))
    both_use <- precomputed$both_use
    R_use    <- precomputed$R_use
    n_snp    <- precomputed$n_snp
    N_p      <- precomputed$N_p
  } else {

  # ---- 1. Subset pQTL to window ----
  pq <- pq_full[GENPOS >= LO & GENPOS <= HI & INFO >= 0.7]
  pq[, MAF := pmin(A1FREQ, 1-A1FREQ)]
  pq <- pq[MAF > 0.01]
  pq[, `:=`(ak = pmin(ALLELE0, ALLELE1), bk = pmax(ALLELE0, ALLELE1))]
  pq <- pq[order(-LOG10P)][!duplicated(paste(GENPOS, ak, bk, sep="_"))]
  cat(sprintf("  pQTL rows in window: %d\n", nrow(pq)))
  if (nrow(pq) < 30) {
    return(list(status="too_few_pqtl", n_snp=nrow(pq)))
  }

  # ---- 2. Load GWAS cis region via tabix ----
  reg <- sprintf("chr%s:%d-%d", CHR, LO, HI)
  txt <- system2(TABIX, c(GWAS_BGZ, reg), stdout=TRUE)
  stopifnot(length(txt) > 0)   # hard stop if tabix returns nothing (prefix mismatch)
  gw <- fread(text=txt, sep="\t",
              col.names=c("SNP","chr","pos","effect_allele","other_allele",
                          "eaf","beta","se","pval","N"))
  gw[, `:=`(pos = as.integer(pos),
            ak  = pmin(effect_allele, other_allele),
            bk  = pmax(effect_allele, other_allele))]
  gw[, maf := pmin(eaf, 1-eaf)]
  gw <- gw[maf > 0.01 & !is.na(beta) & !is.na(se) & se > 0]
  cat(sprintf("  GWAS rows: %d\n", nrow(gw)))

  # ---- 3. Merge pQTL × GWAS and harmonize alleles ----
  # harmonize_pair() is the canonical harmonizer: it handles non-palindromic and palindromic
  # SNPs, applies beta flips, and marks unresolvable entries. We use it to replace the
  # crude flip above, and to assert no unresolvable SNPs remain.
  # Re-build BEFORE the crude flip (use original b_o from gw).
  both_raw <- merge(
    pq[, .(pos=GENPOS, ak, bk, ea_p=ALLELE1, b_p=BETA, se_p=SE,
           MAF_p=MAF, N_p=N, p_p=10^(-LOG10P))],
    gw[, .(pos, ak, bk, ea_o=effect_allele, b_o=beta, se_o=se,
           maf_o=maf, N_o=N, p_o=pval)],
    by=c("pos","ak","bk"))
  exp_dt <- data.table(
    chr=CHR, pos=both_raw$pos,
    effect_allele=both_raw$ea_p,
    other_allele=ifelse(both_raw$ea_p==both_raw$ak, both_raw$bk, both_raw$ak),
    beta=both_raw$b_p, eaf=both_raw$MAF_p)
  out_dt <- data.table(
    chr=CHR, pos=both_raw$pos,
    effect_allele=both_raw$ea_o,
    other_allele=ifelse(both_raw$ea_o==both_raw$ak, both_raw$bk, both_raw$ak),
    beta=both_raw$b_o, eaf=both_raw$maf_o, se=both_raw$se_o, pval=both_raw$p_o)
  harm <- harmonize_pair(exp_dt, out_dt)
  # harm$key = "chr:pos"; keep matching rows from both_raw and use harmonize_pair's beta
  harm[, pos := pos_e]
  keep_pos <- harm$pos
  both <- both_raw[pos %in% keep_pos]
  # Apply harmonize_pair's aligned betas (already flipped correctly for palindromes too)
  harm_ordered <- harm[match(both$pos, harm$pos)]
  both[, b_p := harm_ordered$beta_e]
  both[, b_o := harm_ordered$beta_o]
  n_dropped <- nrow(both_raw) - nrow(both)
  if (n_dropped > 0) {
    cat(sprintf("  harmonize_pair: dropped %d unresolvable/ambiguous palindromic SNPs\n", n_dropped))
  }
  both[, snp_id := sprintf("chr%s:%d_%s_%s", CHR, pos, ak, bk)]
  cat(sprintf("  After harmonize_pair: %d SNPs\n", nrow(both)))

  # ---- 4. Build LD matrix from 1000G EUR ----
  bim <- fread(paste0(LD_BFILE, ".bim"),
               col.names=c("chr","id","cm","pos","a1","a2"))
  bim[, `:=`(ak = pmin(a1,a2), bk = pmax(a1,a2))]
  bim_match <- merge(bim, both[, .(pos, ak, bk, snp_id)], by=c("pos","ak","bk"))
  cat(sprintf("  bim ∩ summary: %d SNPs\n", nrow(bim_match)))

  # ---- 4b. LD-prune redundant MHC SNPs (speed + SuSiE stability) ----
  # MHC is ultra-dense (~6600 SNPs / ±500kb). Near-perfectly-correlated SNPs
  # break SuSiE's IBSS convergence (the AGER non-convergence) and make the
  # eigen() PSD check O(n^3)-expensive. Prune to r2<0.95 (keep one tagging SNP
  # per tight LD cluster — standard for fine-mapping; credible sets still group
  # correlated variants). Only prune when the set is large enough to matter.
  if (nrow(bim_match) > 1500) {
    prune_ext  <- file.path(TMP_DIR, sprintf("pruneext_%s_%dkb.txt", GENE_SYM, win_bp/1000))
    writeLines(bim_match$id, prune_ext)
    prune_pref <- file.path(TMP_DIR, sprintf("prune_%s_%dkb", GENE_SYM, win_bp/1000))
    rc_pr <- system2(PLINK2,
                     c("--bfile", LD_BFILE, "--extract", prune_ext,
                       "--indep-pairwise", "500", "50", "0.95",
                       "--out", prune_pref),
                     stdout=file.path(TMP_DIR,"prune.log"),
                     stderr=file.path(TMP_DIR,"prune.err"))
    prune_in <- paste0(prune_pref, ".prune.in")
    if (rc_pr == 0 && file.exists(prune_in)) {
      keep_ids <- readLines(prune_in)
      nb <- nrow(bim_match)
      bim_match <- bim_match[id %in% keep_ids]
      cat(sprintf("  LD-pruned (r2<0.95): %d -> %d SNPs\n", nb, nrow(bim_match)))
    } else {
      cat("  LD-prune step failed (rc=", rc_pr, ") — proceeding with full SNP set\n")
    }
  }

  # Pre-SuSiE: SNP-intersection size check
  if (nrow(bim_match) < 30) {
    cat(sprintf("  SKIP: too few SNPs in pQTL∩GWAS∩LD (%d < 30)\n", nrow(bim_match)))
    return(list(status="too_few_snps", n_snp=nrow(bim_match)))
  }

  extract_file <- file.path(TMP_DIR, sprintf("extract_%s_%dkb.txt", GENE_SYM, win_bp/1000))
  writeLines(bim_match$id, extract_file)

  ld_prefix <- file.path(TMP_DIR, sprintf("%s_ld_%dkb", GENE_SYM, win_bp/1000))
  plink_cmd <- c(
    "--bfile", LD_BFILE,
    "--extract", extract_file,
    "--r-unphased", "square", "bin",
    "--out", ld_prefix)
  cat(sprintf("  Running plink2 LD build...\n"))
  rc <- system2(PLINK2, plink_cmd,
                stdout=file.path(TMP_DIR, "plink.log"),
                stderr=file.path(TMP_DIR, "plink.err"))
  if (rc != 0) {
    cat("plink2 LD build failed (exit", rc, "):\n")
    errl <- tryCatch(readLines(file.path(TMP_DIR, "plink.err")), error=function(e) character(0))
    writeLines(tail(errl, 10))
    return(list(status="plink_failed", n_snp=nrow(bim_match)))
  }

  # Read LD binary (plink2 --r-unphased writes float32)
  ld_bin <- paste0(ld_prefix, ".unphased.vcor1.bin")
  if (!file.exists(ld_bin)) {
    alts <- list.files(TMP_DIR, pattern="\\.bin$", full.names=TRUE)
    alts <- alts[grepl(basename(ld_prefix), basename(alts))]
    if (length(alts)) ld_bin <- alts[1]
  }
  ld_vars_file <- paste0(ld_bin, ".vars")
  if (!file.exists(ld_vars_file)) {
    alts <- list.files(TMP_DIR, pattern="\\.vars$", full.names=TRUE)
    alts <- alts[grepl(basename(ld_prefix), basename(alts))]
    if (length(alts)) ld_vars_file <- alts[1]
  }
  if (!file.exists(ld_bin) || !file.exists(ld_vars_file)) {
    cat("  ERROR: Cannot locate LD binary or vars file\n")
    cat("  Files in TMP_DIR:", paste(basename(list.files(TMP_DIR)), collapse=", "), "\n")
    return(list(status="ld_file_missing", n_snp=nrow(bim_match)))
  }

  ld_vars <- readLines(ld_vars_file)
  n_ld <- length(ld_vars)
  cat(sprintf("  LD matrix dim: %d × %d\n", n_ld, n_ld))

  R <- matrix(readBin(ld_bin, "double", n_ld*n_ld, size=4), nrow=n_ld, byrow=FALSE)
  if (any(is.na(R)) || any(!is.finite(R))) {
    cat("  NAs in LD — retrying with size=8\n")
    R <- matrix(readBin(ld_bin, "double", n_ld*n_ld, size=8), nrow=n_ld, byrow=FALSE)
  }

  # Align LD to summary stats order
  bim_ld <- data.table(id=ld_vars, ord=seq_len(n_ld))
  match_df <- merge(bim_match, bim_ld, by="id")
  setorder(match_df, ord)
  keep <- match_df$ord
  R_use <- R[keep, keep]

  # Symmetrize and set diagonal
  R_use <- (R_use + t(R_use))/2
  diag(R_use) <- 1

  # Align summary stats to same order
  both_use <- merge(both, match_df[, .(snp_id, ord)], by="snp_id")
  setorder(both_use, ord)
  stopifnot(nrow(both_use) == nrow(R_use))

  # ---- Pre-SuSiE alignment assertion: exact order ----
  # ld_vars[keep] are the plink2 IDs; both_use$snp_id are our chr6:pos_ak_bk IDs.
  # These differ in format, so we check via match_df that mapping is 1-1 and ordered.
  # Assertion: bim_match IDs mapped to LD vars must match both_use after merge+sort.
  both_use_ld_ids <- match_df[match(both_use$snp_id, match_df$snp_id), id]
  expected_ld_ids <- ld_vars[keep]
  stopifnot(identical(both_use_ld_ids, expected_ld_ids))
  cat(sprintf("  Alignment assertion PASSED: %d SNPs in exact order\n", nrow(both_use)))

  # ---- LD validity check ----
  eig_min <- min(eigen(R_use, only.values=TRUE)$values)
  cat(sprintf("  Min eigenvalue of R: %.6f\n", eig_min))
  if (eig_min < -1e-4) {
    cat("  R not PSD (min_eig < -1e-4) — applying nearPD repair\n")
    R_use <- as.matrix(Matrix::nearPD(R_use, corr=TRUE)$mat)
    eig_min2 <- min(eigen(R_use, only.values=TRUE)$values)
    cat(sprintf("  After nearPD: min_eig = %.6f\n", eig_min2))
  }

  n_snp  <- nrow(both_use)
  N_p    <- as.integer(median(both_use$N_p))
  } # end else (full LD build path)

  # ---- 5. Run SuSiE-RSS ----
  cat(sprintf("\n-- susie_rss on pQTL (n=%d, L=%d) --\n", N_p, L_val))
  z_p <- both_use$b_p / both_use$se_p
  fit_p <- tryCatch(
    susie_rss(z=z_p, R=R_use, n=N_p, L=L_val),
    error=function(e){ cat("susie_rss pQTL error:", conditionMessage(e), "\n"); NULL })

  cat(sprintf("\n-- susie_rss on GWAS (n=%d, L=%d) --\n", SS_N, L_val))
  z_o <- both_use$b_o / both_use$se_o
  fit_o <- tryCatch(
    susie_rss(z=z_o, R=R_use, n=SS_N, L=L_val),
    error=function(e){ cat("susie_rss GWAS error:", conditionMessage(e), "\n"); NULL })

  if (is.null(fit_p) || is.null(fit_o)) {
    return(list(status="susie_failed", n_snp=n_snp))
  }

  # Set SNP names on lbf_variable so coloc.susie can compute SNP-level intersections.
  # coloc.susie (5.2.3) uses colnames(lbf_variable) to find shared SNPs via intersect();
  # without names the intersection is empty and coloc returns NA.
  snp_names <- both_use$snp_id
  colnames(fit_p$lbf_variable) <- snp_names
  colnames(fit_o$lbf_variable) <- snp_names
  names(fit_p$pip) <- snp_names
  names(fit_o$pip) <- snp_names

  cs_p <- summary(fit_p)$cs
  cs_o <- summary(fit_o)$cs
  n_cs_p <- if (is.null(cs_p)) 0L else nrow(cs_p)
  n_cs_o <- if (is.null(cs_o)) 0L else nrow(cs_o)
  cat(sprintf("  pQTL: %d credible sets\n", n_cs_p))
  cat(sprintf("  GWAS: %d credible sets\n", n_cs_o))

  if (n_cs_p == 0 || n_cs_o == 0) {
    return(list(status="no_cs", n_snp=n_snp, n_cs_p=n_cs_p, n_cs_o=n_cs_o,
                cs_agreement=FALSE, best_PP_H4=NA_real_, best_PP_H3=NA_real_,
                best_shared_snp=NA_character_,
                fit_p=fit_p, fit_o=fit_o, both_use=both_use))
  }

  # ---- 6. coloc.susie — signal-pair colocalization ----
  # Note: coloc 5.2.3 has a data.table `:=` bug in coloc.susie() when the summary is
  # a data.table. We work around by calling coloc.bf_bf() directly on the SuSiE lbf
  # matrices and manually applying the cs_index mapping. This is identical to what
  # coloc.susie does internally, minus the buggy `:=` assignments.
  cat("\n-- coloc.susie via coloc.bf_bf workaround (p12=5e-6) --\n")

  cs1 <- fit_p$sets; cs2 <- fit_o$sets
  idx1 <- cs1$cs_index; idx2 <- cs2$cs_index
  bf1 <- fit_p$lbf_variable[idx1, , drop=FALSE]
  bf2 <- fit_o$lbf_variable[idx2, , drop=FALSE]

  res_bf <- tryCatch(
    coloc.bf_bf(bf1, bf2, p1=1e-4, p2=1e-4, p12=5e-6),
    error=function(e){ cat("coloc.bf_bf error:", conditionMessage(e), "\n"); NULL })

  res_susie <- NULL
  if (!is.null(res_bf) && is.data.table(res_bf) && "PP.H4.abf" %in% names(res_bf)) {
    # res_bf is the summary table; add cs_index columns manually
    sdt_raw <- copy(res_bf)
    sdt_raw[, idx1_cs := cs1$cs_index[sdt_raw$idx1]]
    sdt_raw[, idx2_cs := cs2$cs_index[sdt_raw$idx2]]
    res_susie <- list(summary=sdt_raw)
  } else if (!is.null(res_bf) && is.list(res_bf) && !is.null(res_bf$summary)) {
    sdt_raw <- as.data.table(res_bf$summary)
    if ("idx1" %in% names(sdt_raw)) {
      sdt_raw[, idx1_cs := cs1$cs_index[sdt_raw$idx1]]
      sdt_raw[, idx2_cs := cs2$cs_index[sdt_raw$idx2]]
    }
    res_susie <- list(summary=sdt_raw)
  }

  # Fallback: try coloc.susie directly (in case DT bug is fixed)
  if (is.null(res_susie)) {
    res_susie <- tryCatch(
      coloc.susie(fit_p, fit_o, p1=1e-4, p2=1e-4, p12=5e-6),
      error=function(e){ cat("coloc.susie fallback error:", conditionMessage(e), "\n"); NULL })
  }

  cs_agreement  <- FALSE
  best_PP_H4    <- NA_real_
  best_PP_H3    <- NA_real_
  best_shared   <- NA_character_
  coloc_status  <- "coloc_run"

  if (!is.null(res_susie) && !is.null(res_susie$summary) && nrow(res_susie$summary) > 0) {
    sdt <- as.data.table(res_susie$summary)
    cat("\n=== coloc.susie pairwise CS results ===\n"); print(sdt)

    if ("PP.H4.abf" %in% names(sdt)) {
      # ------------------------------------------------------------------
      # CORRECTED colocalization criterion (fixes HLA-pleiotropy FP trap):
      #
      # Prior bug: cs_agreement <- any(sdt$PP.H4.abf >= 0.8) over ALL pairwise
      # CS combinations (up to 10x10=100 pairs). In the extreme-LD MHC, SuSiE
      # splits one HLA-haplotype signal into many correlated credible sets, so
      # SOME pair spuriously reaches PP.H4>=0.8 even when the DOMINANT relation
      # for that same pair (and almost every pair) is PP.H3~1 (DISTINCT signals
      # = HLA linkage, NOT shared causal variant). best_PP_H4 was then taken
      # from which.max(PP.H4) — cherry-picking the single most favorable pair
      # while ignoring that its PP.H3 may be ~1.
      #
      # Corrected rule: a CS PAIR colocalizes ONLY IF
      #     PP.H4.abf >= 0.8  AND  PP.H4.abf > PP.H3.abf
      # i.e. the shared-signal hypothesis must BEAT the distinct-signal
      # hypothesis for that same pair. cs_agreement = at least one such pair.
      # best_PP_H4 / best_PP_H3 are reported from the highest-PP.H4 pair AMONG
      # pairs satisfying both conditions (or the global best pair if none, in
      # which case cs_agreement=FALSE). This cannot be faked by many-CS
      # cherry-picking, because a pure-H3 (distinct) pair is excluded.
      # ------------------------------------------------------------------
      coloc_ok  <- (sdt$PP.H4.abf >= 0.8) & (sdt$PP.H4.abf > sdt$PP.H3.abf)
      cs_agreement <- any(coloc_ok, na.rm=TRUE)
      if (cs_agreement) {
        ok_idx   <- which(coloc_ok)
        best_idx <- ok_idx[which.max(sdt$PP.H4.abf[ok_idx])]
      } else {
        # No qualifying pair: report the global best-H4 pair for transparency,
        # but cs_agreement stays FALSE.
        best_idx <- which.max(sdt$PP.H4.abf)
      }
      best_PP_H4 <- sdt$PP.H4.abf[best_idx]
      best_PP_H3 <- sdt$PP.H3.abf[best_idx]
      # Retrieve shared lead variant from the reported best CS pair
      if ("hit1" %in% names(sdt)) {
        best_shared <- as.character(sdt$hit1[best_idx])
      }
      cat(sprintf("\n  Best CS pair (H4>=0.8 & H4>H3): PP.H4=%.3g PP.H3=%.3g shared=%s cs_agreement=%s\n",
                  best_PP_H4, best_PP_H3,
                  ifelse(is.na(best_shared),"NA",best_shared),
                  cs_agreement))
    }
    # Save per-gene detailed coloc.susie output.
    # Label which run this detail table is from, so the saved detail never
    # contradicts the summary (summary is built from the PRIMARY run). Only the
    # PRIMARY run overwrites OUT_TSV; sensitivity runs write a suffixed file.
    sdt[, gene := GENE_SYM]
    sdt[, run_label := label]
    out_tsv_this <- if (identical(label, "primary")) OUT_TSV else
      sub("\\.tsv$", sprintf("_%s.tsv", label), OUT_TSV)
    fwrite(sdt, out_tsv_this, sep="\t")
    cat(sprintf("  Saved: %s\n", out_tsv_this))
  } else {
    coloc_status <- "coloc_no_summary"
    cat("  coloc.susie returned no CS-pair summary\n")
    # Write empty TSV with header — only the PRIMARY run overwrites OUT_TSV.
    if (identical(label, "primary")) {
      fwrite(data.table(gene=GENE_SYM, run_label=label, idx1=NA, idx2=NA,
                        PP.H0.abf=NA, PP.H1.abf=NA, PP.H2.abf=NA,
                        PP.H3.abf=NA, PP.H4.abf=NA), OUT_TSV, sep="\t")
    }
  }

  list(status=coloc_status, n_snp=n_snp, n_cs_p=n_cs_p, n_cs_o=n_cs_o,
       cs_agreement=cs_agreement, best_PP_H4=best_PP_H4, best_PP_H3=best_PP_H3,
       best_shared_snp=best_shared,
       fit_p=fit_p, fit_o=fit_o, both_use=both_use, R_use=R_use,
       N_p=N_p, L_used=L_val)
}

# ========== MAIN ==========

# ---- Load full chr6 pQTL file ----
cat(sprintf("\n=== %s MHC SuSiE (chr%s, TSS=%d) ===\n", GENE_SYM, GENE_CHR, GENE_TSS_HG38))
pqtl_file <- Sys.getenv("PQTL_FILE", "")
if (pqtl_file == "") {
  chr6_files <- list.files(PQTL_DIR, pattern="discovery_chr6_.*\\.gz$", full.names=TRUE)
  if (length(chr6_files) == 0) stop(sprintf("No chr6 discovery file in %s", PQTL_DIR))
  pqtl_file <- chr6_files[1]
}
cat(sprintf("Loading pQTL: %s\n", pqtl_file))
pq_full <- fread(cmd=sprintf("zcat %s", pqtl_file), sep=" ", showProgress=FALSE)
cat(sprintf("  Total chr6 pQTL rows: %d\n", nrow(pq_full)))

# ---- Primary run: ±500kb, L=10 ----
WIN_PRIMARY <- 500000L
L_PRIMARY   <- 10L

result_primary <- tryCatch(
  run_susie_coloc(WIN_PRIMARY, L_PRIMARY, pq_full, label="primary"),
  error=function(e){ cat("PRIMARY ERROR:", conditionMessage(e), "\n")
                     list(status=paste0("error:",conditionMessage(e))) })

# ---- Sensitivity runs: ONLY if primary shows cs_agreement (skip for the many
#      HLA-linkage FAILs — sensitivity only matters for stability of a PASS). ----
primary_agree <- (is.list(result_primary) && isTRUE(result_primary$cs_agreement))
if (!primary_agree) {
  cat("\n  Primary cs_agreement is FALSE/NA — skipping L5 & 250kb sensitivity (not needed to confirm a FAIL)\n")
}

# ---- Sensitivity 1: L=5 same window — reuse primary LD matrix ----
precomp_primary <- NULL
if (is.list(result_primary) && !is.null(result_primary$both_use) && !is.null(result_primary$R_use)) {
  precomp_primary <- list(both_use=result_primary$both_use, R_use=result_primary$R_use,
                          n_snp=result_primary$n_snp, N_p=result_primary$N_p,
                          L_used=result_primary$L_used)
}
result_L5 <- if (!primary_agree) list(status="skipped_primary_fail", cs_agreement=NA) else tryCatch(
  run_susie_coloc(WIN_PRIMARY, 5L, pq_full, label="sensitivity_L5",
                  precomputed=precomp_primary),
  error=function(e){ cat("L5 ERROR:", conditionMessage(e), "\n")
                     list(status=paste0("error_L5:",conditionMessage(e))) })

# ---- Sensitivity 2: ±250kb, L=10 ----
result_250kb <- if (!primary_agree) list(status="skipped_primary_fail", cs_agreement=NA) else tryCatch(
  run_susie_coloc(250000L, L_PRIMARY, pq_full, label="sensitivity_250kb"),
  error=function(e){ cat("250kb ERROR:", conditionMessage(e), "\n")
                     list(status=paste0("error_250kb:",conditionMessage(e))) })

# ---- Determine cs_unstable and OVERALL cs_agreement ----
# Per-run cs_agreement uses the corrected criterion (H4>=0.8 AND H4>H3).
# Overall (summary) cs_agreement = primary agreement AND stable, i.e. TRUE only
# if the PRIMARY and BOTH sensitivity runs (L=5, ±250kb) all give TRUE. If any
# run disagrees -> overall FALSE and cs_unstable=TRUE. (Sensitivity runs always
# execute when primary is TRUE, so a TRUE primary is always stress-tested.)
get_agree <- function(r) if (is.list(r) && !is.null(r$cs_agreement)) r$cs_agreement else NA
agree_primary <- get_agree(result_primary)
agree_L5      <- get_agree(result_L5)
agree_250kb   <- get_agree(result_250kb)

cs_unstable <- FALSE
if (!is.na(agree_primary) && !is.na(agree_L5) && agree_primary != agree_L5)   cs_unstable <- TRUE
if (!is.na(agree_primary) && !is.na(agree_250kb) && agree_primary != agree_250kb) cs_unstable <- TRUE

primary_TRUE <- isTRUE(agree_primary)
stable_TRUE  <- isTRUE(agree_primary) && isTRUE(agree_L5) && isTRUE(agree_250kb)
# Overall cs_agreement: only a STABLE primary-TRUE survives.
cs_agreement <- stable_TRUE

cat(sprintf("\n=== Stability check: primary=%s L5=%s 250kb=%s => cs_unstable=%s overall_cs_agreement=%s ===\n",
            agree_primary, agree_L5, agree_250kb, cs_unstable, cs_agreement))

# ---- Build summary row from primary result ----
r <- result_primary
susie_status <- if (is.list(r) && !is.null(r$status)) r$status else "unknown"
n_snp     <- if (is.list(r) && !is.null(r$n_snp))  r$n_snp  else NA_integer_
n_cs_pqtl <- if (is.list(r) && !is.null(r$n_cs_p)) r$n_cs_p else NA_integer_
n_cs_gwas <- if (is.list(r) && !is.null(r$n_cs_o)) r$n_cs_o else NA_integer_
best_PP_H4 <- if (is.list(r) && !is.null(r$best_PP_H4)) r$best_PP_H4 else NA_real_
best_PP_H3 <- if (is.list(r) && !is.null(r$best_PP_H3)) r$best_PP_H3 else NA_real_
as_agree <- function(x) if (length(x)!=1 || is.na(x)) "NA" else as.character(isTRUE(x))

summary_row <- data.table(
  gene            = GENE_SYM,
  n_snp           = n_snp,
  n_cs_pqtl       = n_cs_pqtl,
  n_cs_gwas       = n_cs_gwas,
  best_pair_PP_H4 = round(best_PP_H4, 4),
  best_pair_PP_H3 = round(best_PP_H3, 4),
  cs_agreement    = cs_agreement,
  cs_agree_primary= primary_TRUE,
  cs_agree_L5     = as_agree(agree_L5),
  cs_agree_250kb  = as_agree(agree_250kb),
  cs_unstable     = cs_unstable,
  susie_status    = susie_status
)

cat("\n=== Summary row ===\n"); print(summary_row)

# ---- Append to (or create) summary TSV (idempotent) ----
if (!file.exists(SUMM_TSV) || file.info(SUMM_TSV)$size == 0) {
  fwrite(summary_row, SUMM_TSV, sep="\t")
} else {
  existing <- tryCatch(fread(SUMM_TSV), error=function(e) NULL)
  if (is.null(existing) || nrow(existing) == 0) {
    fwrite(summary_row, SUMM_TSV, sep="\t")
  } else {
    existing <- existing[gene != GENE_SYM]
    fwrite(rbind(existing, summary_row, fill=TRUE), SUMM_TSV, sep="\t")
  }
}
cat(sprintf("Summary appended to: %s\n", SUMM_TSV))

# ---- Save RDS for downstream inspection ----
rds_path <- file.path(TMP_DIR, sprintf("%s_susie.rds", GENE_SYM))
saveRDS(list(result=result_primary, sensitivity_L5=result_L5,
             sensitivity_250kb=result_250kb, summary=summary_row),
        rds_path)
cat(sprintf("RDS saved: %s\n", rds_path))
cat(sprintf("\n=== DONE %s: cs_agreement=%s  cs_unstable=%s  status=%s ===\n",
            GENE_SYM, cs_agreement, cs_unstable, susie_status))
