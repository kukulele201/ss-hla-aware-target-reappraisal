#!/usr/bin/env Rscript
# 04_gtex_tissue_concordance_ss.R  (SS Stage 2.4 — Task 8)
#
# For each coloc survivor (CD40, SH2B3, STAT4):
#   1. Identify the cis lead SNP from the gene's primary eQTL/pQTL source.
#   2. GTEx Minor_Salivary_Gland: look up that gene + lead SNP in signif pairs.
#      → NA if the gene is not a salivary eGene (expected: N=162, underpowered).
#   3. Blood direction via eQTLGen:
#      - STAT4: use full-cis cache (STAT4_cis_hg38.tsv.gz), min-Pvalue lead.
#      - CD40/SH2B3: use eqtlgen_signif_grch38.tsv.gz, filter gene_symbol, cis lead.
#      This is a direction check only (NOT coloc); significant-only file acceptable.
#   4. Concordance: sign(tissue eQTL slope aligned to effect allele) vs SS MR dir.
#      concordant = NA if tissue has no significant eQTL.
#
# Output: results/validation/ss_gtex_concordance.tsv
#   cols: gene, source, tissue, tissue_lead_snp, tissue_slope, tissue_slope_sign,
#         tissue_pval, ss_mr_dir, concordant, note
#
# Data-取数 discipline: all column names verified before use; listed in comments.

suppressPackageStartupMessages({ library(data.table) })

ROOT <- Sys.getenv("SS_ROOT", "/mnt/data3t/ss综合征")
setwd(ROOT)

TABIX  <- "/home/xu2/miniconda3/envs/star_env/bin/tabix"

# ---- Paths ----
MSG_EGENES    <- "data/eqtl/gtex_v8/GTEx_Analysis_v8_eQTL/Minor_Salivary_Gland.v8.egenes.txt.gz"
MSG_SIGNIF    <- "data/eqtl/gtex_v8/GTEx_Analysis_v8_eQTL/Minor_Salivary_Gland.v8.signif_variant_gene_pairs.txt.gz"
EQTLGEN_SIGNIF <- "data/processed/eqtlgen_signif_grch38.tsv.gz"
STAT4_CACHE   <- "data/processed/eqtlgen_full_cis_hg38/STAT4_cis_hg38.tsv.gz"

CD40_GZ  <- "data/pqtl/ukb_ppp_full/CD40_P25942_OID20724_v1_Inflammation/discovery_chr20_CD40:P25942:OID20724:v1:Inflammation.gz"
SH2B3_GZ <- "data/pqtl/ukb_ppp_full/SH2B3_Q9UQQ2_OID21222_v1_Oncology/discovery_chr12_SH2B3:Q9UQQ2:OID21222:v1:Oncology.gz"

# ---- SS MR directions (verified from results/mr/ss_pqtl_mr.tsv and results/eqtl_mr/ss_ifn_hubs.tsv) ----
# ss_pqtl_mr.tsv cols: UniProt Gene chr n_iv F_min b se OR pval sig mhc_flag
# CD40: b=-0.20344739665676875 → dir=-1
# SH2B3: b=+1.3124617026743888 → dir=+1
# ss_ifn_hubs.tsv cols: gene n_iv F_min b se p OR method sig_hub single_iv ...
# STAT4: b=-2.16216301989477 → dir=-1
SS_MR_DIR <- list(CD40=list(b=-0.20345, dir=-1, source="pQTL"),
                   SH2B3=list(b=1.31246, dir=+1, source="pQTL"),
                   STAT4=list(b=-2.16216, dir=-1, source="eQTL"))

# ---- Gene positions (TSS hg38, for cis window ±1Mb) ----
GENE_INFO <- list(
  CD40  = list(chr=20, tss=46118316, chr_str="chr20"),
  SH2B3 = list(chr=12, tss=111405000, chr_str="chr12"),
  STAT4 = list(chr=2,  tss=191099907, chr_str="chr2")
)

# ---- Helper: UKB-PPP discovery file schema ----
# Cols: CHROM GENPOS(hg38) ID ALLELE0(other/ref) ALLELE1(effect/alt) A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA
# indices: 1=CHROM 2=GENPOS 3=ID 4=ALLELE0 5=ALLELE1 6=A1FREQ 7=INFO 8=N 9=TEST 10=BETA 11=SE 12=CHISQ 13=LOG10P
ukb_ppp_lead <- function(gz, tss, chr) {
  cat(sprintf("  [ukb_ppp_lead] Reading %s cis ±1Mb\n", gz))
  # Read with explicit colnames to avoid parsing issues
  dt <- tryCatch(
    fread(cmd = sprintf("zcat '%s'", gz),
          header = TRUE,
          showProgress = FALSE),
    error = function(e) { cat("  ERROR reading gz:", conditionMessage(e), "\n"); return(NULL) }
  )
  if (is.null(dt) || !nrow(dt)) return(NULL)
  # Schema: CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA
  cat(sprintf("    cols: %s\n", paste(names(dt), collapse=" ")))
  # Filter cis window and INFO>0.8
  dt <- dt[GENPOS >= (tss - 1e6) & GENPOS <= (tss + 1e6) & INFO > 0.8]
  if (!nrow(dt)) { cat("    no SNPs in cis window after INFO filter\n"); return(NULL) }
  # Lead = max LOG10P
  lead <- dt[which.max(LOG10P)]
  # SNP ID from column 3 (ID), pos=GENPOS, effect=ALLELE1, other=ALLELE0
  list(
    snp_id   = lead$ID,
    pos      = lead$GENPOS,
    chr      = chr,
    effect_a = lead$ALLELE1,
    other_a  = lead$ALLELE0,
    eaf      = lead$A1FREQ,
    beta     = lead$BETA,
    log10p   = lead$LOG10P,
    pval     = 10^(-lead$LOG10P)
  )
}

# ---- Helper: eQTLGen signif file schema ----
# Cols: SNP chr pos effect_allele other_allele eaf beta se pval Zscore N Gene gene_symbol GeneChr GenePos FDR BonferroniP
eqtlgen_signif_lead <- function(gene_sym) {
  cat(sprintf("  [eqtlgen_signif_lead] Filtering gene_symbol==%s\n", gene_sym))
  dt <- tryCatch(
    fread(cmd = sprintf("zcat '%s' | awk -F'\\t' 'NR==1 || $13==\"%s\"'", EQTLGEN_SIGNIF, gene_sym),
          header = TRUE,
          showProgress = FALSE),
    error = function(e) { cat("  ERROR:", conditionMessage(e), "\n"); return(NULL) }
  )
  if (is.null(dt) || !nrow(dt)) { cat("  No rows for", gene_sym, "\n"); return(NULL) }
  cat(sprintf("    cols: %s\n", paste(names(dt), collapse=" ")))
  cat(sprintf("    rows: %d\n", nrow(dt)))
  # cis lead = min pval
  lead <- dt[which.min(pval)]
  list(
    snp_id   = lead$SNP,
    pos      = lead$pos,
    chr      = lead$chr,
    effect_a = lead$effect_allele,
    other_a  = lead$other_allele,
    eaf      = lead$eaf,
    beta     = lead$beta,
    pval     = lead$pval
  )
}

# ---- Helper: eQTLGen full-cis STAT4 cache schema ----
# Cols: SNP chr pos effect_allele other_allele eaf MAF beta_e se_e varbeta_e Zscore Pvalue NrSamples gene_symbol Gene FDR BonferroniP
eqtlgen_fullcis_lead <- function(gz) {
  cat(sprintf("  [eqtlgen_fullcis_lead] Reading %s\n", gz))
  dt <- tryCatch(
    fread(cmd = sprintf("zcat '%s'", gz),
          header = TRUE,
          showProgress = FALSE),
    error = function(e) { cat("  ERROR:", conditionMessage(e), "\n"); return(NULL) }
  )
  if (is.null(dt) || !nrow(dt)) { cat("  No rows\n"); return(NULL) }
  cat(sprintf("    cols: %s\n", paste(names(dt), collapse=" ")))
  cat(sprintf("    rows: %d\n", nrow(dt)))
  # Lead = min Pvalue
  lead <- dt[which.min(Pvalue)]
  list(
    snp_id   = lead$SNP,
    pos      = lead$pos,
    chr      = lead$chr,
    effect_a = lead$effect_allele,
    other_a  = lead$other_allele,
    eaf      = lead$eaf,
    beta     = lead$beta_e,
    pval     = lead$Pvalue
  )
}

# ---- GTEx salivary gland lookup ----
# egenes cols: gene_id, gene_name, gene_chr, gene_start, gene_end, ...
# signif cols: variant_id, gene_id, tss_distance, ma_samples, ma_count, maf, pval_nominal, slope, slope_se, ...
gtex_salivary_lookup <- function(gene_sym, lead_pos, lead_chr_str) {
  # Step 1: map gene_name → gene_id
  eg <- fread(cmd = sprintf("zcat '%s' | awk -F'\\t' 'NR==1 || $2==\"%s\"'", MSG_EGENES, gene_sym),
              header = TRUE, showProgress = FALSE)
  cat(sprintf("    egenes cols: %s\n", paste(names(eg), collapse=" ")))
  if (!nrow(eg) || is.na(eg$gene_id[1])) {
    return(list(found=FALSE, reason="not_egene"))
  }
  gene_id <- eg$gene_id[1]
  gene_id_base <- sub("\\..*$", "", gene_id)
  cat(sprintf("    gene_id: %s (base: %s)\n", gene_id, gene_id_base))

  # Step 2: extract all signif eQTL rows for this gene
  dt <- fread(cmd = sprintf("zcat '%s' | awk -F'\\t' 'NR==1 || $2 ~ /^%s($|\\.)/'",
                            MSG_SIGNIF, gene_id_base),
              header = TRUE, showProgress = FALSE)
  cat(sprintf("    signif eQTL rows for %s: %d\n", gene_sym, nrow(dt)))
  cat(sprintf("    signif cols: %s\n", paste(names(dt), collapse=" ")))
  if (!nrow(dt)) {
    return(list(found=FALSE, reason="no_signif_eqtl"))
  }

  # Step 3: parse variant_id → chr, pos, ref, alt
  # format: chrN_pos_ref_alt_b38
  parts <- tstrsplit(dt$variant_id, "_", fixed = TRUE)
  dt[, v_chr := parts[[1]]]
  dt[, v_pos := as.integer(parts[[2]])]
  dt[, v_ref := parts[[3]]]
  dt[, v_alt := parts[[4]]]  # slope is beta of alt allele

  # Step 4: match lead SNP by chr+pos
  match_rows <- dt[v_chr == lead_chr_str & v_pos == lead_pos]
  if (!nrow(match_rows)) {
    # Return the gene's own min-pval salivary eQTL, but concordance = NA
    # because the salivary lead SNP is not the same as the exposure lead SNP —
    # comparing their slopes is not a valid direction-concordance test.
    cat(sprintf("    lead SNP not in salivary signif; using gene's salivary lead eQTL (concordance=NA: different SNP)\n"))
    lead_row <- dt[which.min(pval_nominal)]
    return(list(
      found      = TRUE,
      reason     = "salivary_lead_not_pqtl_lead",
      snp        = lead_row$variant_id,
      pos        = lead_row$v_pos,
      slope      = lead_row$slope,
      slope_sign = sign(lead_row$slope),
      pval       = lead_row$pval_nominal,
      note       = "salivary eQTL exists but lead SNP differs from pQTL lead; concordance NA (different index SNP)"
    ))
  }
  # Use the matching row (or pick min pval if multiple)
  row <- match_rows[which.min(pval_nominal)]
  list(
    found      = TRUE,
    reason     = "matched_lead",
    snp        = row$variant_id,
    pos        = row$v_pos,
    slope      = row$slope,
    slope_sign = sign(row$slope),
    pval       = row$pval_nominal,
    note       = "lead SNP matched in salivary signif eQTL"
  )
}

# ---- Main concordance logic ----
cat("=== SS Stage 2.4: Tissue concordance ===\n\n")
results <- list()

# ---- Gene loop ----
for (g in c("CD40", "SH2B3", "STAT4")) {
  cat(sprintf("\n--- %s ---\n", g))
  info <- GENE_INFO[[g]]
  mr   <- SS_MR_DIR[[g]]

  # Step A: Get the gene's cis lead SNP
  if (g == "CD40") {
    lead <- ukb_ppp_lead(CD40_GZ, info$tss, info$chr)
  } else if (g == "SH2B3") {
    lead <- ukb_ppp_lead(SH2B3_GZ, info$tss, info$chr)
  } else {  # STAT4
    lead <- eqtlgen_fullcis_lead(STAT4_CACHE)
  }
  if (is.null(lead)) {
    cat(sprintf("  WARNING: could not find cis lead SNP for %s\n", g))
    lead <- list(snp_id=NA, pos=NA, chr_str=info$chr_str, effect_a=NA, other_a=NA, beta=NA, pval=NA)
  } else {
    cat(sprintf("  Cis lead SNP: %s  pos=%s  beta=%.4f  pval=%.2e\n",
                lead$snp_id, lead$pos, lead$beta, lead$pval))
  }

  # Step B: GTEx Minor_Salivary_Gland
  cat(sprintf("  [salivary gland] N=162, likely underpowered\n"))
  sal <- tryCatch(
    gtex_salivary_lookup(g, lead$pos, info$chr_str),
    error = function(e) { cat("  ERROR salivary:", conditionMessage(e), "\n"); list(found=FALSE, reason="error") }
  )

  if (!sal$found) {
    # NA row: no significant eQTL
    tissue_lead_snp  <- NA_character_
    tissue_slope     <- NA_real_
    tissue_slope_sign <- NA_real_
    tissue_pval      <- NA_real_
    concordant       <- NA
    sal_note <- sprintf("no_significant_eqtl_in_tissue (%s)", sal$reason)
    cat(sprintf("  salivary: not found — %s\n", sal$reason))
  } else {
    tissue_lead_snp  <- sal$snp
    tissue_slope     <- sal$slope
    tissue_slope_sign <- sal$slope_sign
    tissue_pval      <- sal$pval
    # Concordance logic:
    # We ask: does the tissue eQTL for this gene point in the same direction as the
    # primary exposure instrument (pQTL/eQTL lead)?
    # Method: compare sign(tissue_slope) vs sign(lead$beta) only when the two are for
    # the SAME index SNP (sal$reason == "matched_lead"). If SNP differs → NA.
    # Both slopes are per the alt/effect allele, so sign comparison is valid.
    if (sal$reason == "matched_lead" && !is.na(lead$beta) && !is.na(tissue_slope)) {
      concordant <- (sign(tissue_slope) == sign(lead$beta))
    } else {
      concordant <- NA  # different SNP or missing data — not a valid comparison
    }
    sal_note <- sal$note
    cat(sprintf("  salivary: slope=%.4f (sign=%+d) pval=%.2e  concordant=%s\n",
                tissue_slope, as.integer(tissue_slope_sign), tissue_pval, concordant))
  }

  results[[length(results)+1]] <- data.table(
    gene             = g,
    source           = mr$source,
    tissue           = "GTEx_Minor_Salivary_Gland",
    tissue_lead_snp  = tissue_lead_snp,
    tissue_slope     = tissue_slope,
    tissue_slope_sign = tissue_slope_sign,
    tissue_pval      = tissue_pval,
    ss_mr_dir        = mr$dir,
    concordant       = concordant,
    note             = sal_note
  )

  # Step C: Blood direction via eQTLGen
  # Concordance semantics: sign(eQTLGen beta, aligned to exposure effect allele)
  #   == sign(exposure instrument lead beta)
  # at the MATCHED lead SNP (same chr+pos). This measures tissue-vs-instrument
  # allele-direction agreement, NOT agreement with the SS MR outcome direction
  # (ss_mr_dir is a separate reported column).
  # If the exposure lead position is NOT present in eQTLGen → concordant=NA.
  # Allele alignment: if eQTLGen effect_allele == exposure other_allele
  #   (i.e. strands match but alleles are swapped), flip eQTLGen beta sign.
  #   If alleles don't correspond even after swap → NA.
  cat(sprintf("  [blood / eQTLGen]\n"))
  if (g == "STAT4") {
    # STAT4's exposure IS eQTLGen blood (full-cis cache); the cis lead IS the
    # blood data source. Comparing it to itself is a tautology, not an
    # independent direction check.
    blood_snp      <- lead$snp_id
    blood_slope    <- lead$beta
    blood_slope_s  <- sign(lead$beta)
    blood_pval     <- lead$pval
    blood_note     <- "cis lead IS the eQTLGen blood data source; not a separate check"
    blood_conc     <- NA
    cat(sprintf("  blood (STAT4): tautology — concordant=NA (%s)\n", blood_note))
  } else {
    # CD40 / SH2B3: look up exposure lead position in eQTLGen signif
    # eQTLGen signif schema: SNP chr pos effect_allele other_allele eaf beta se pval Zscore N Gene gene_symbol GeneChr GenePos FDR BonferroniP
    bl_all <- tryCatch(
      fread(cmd = sprintf("zcat '%s' | awk -F'\\t' 'NR==1 || $13==\"%s\"'", EQTLGEN_SIGNIF, g),
            header = TRUE, showProgress = FALSE),
      error = function(e) { cat("  ERROR blood:", conditionMessage(e), "\n"); NULL }
    )
    if (is.null(bl_all) || !nrow(bl_all)) {
      blood_snp   <- NA_character_
      blood_slope <- NA_real_
      blood_slope_s <- NA_real_
      blood_pval  <- NA_real_
      blood_note  <- "no_significant_eqtl_in_eQTLGen"
      blood_conc  <- NA
    } else {
      # Look up exposure lead position
      lead_match <- bl_all[pos == lead$pos]
      if (!nrow(lead_match)) {
        # Exposure lead SNP not present in eQTLGen signif data
        # Use the eQTLGen lead's SNP ID and slope for reporting but mark concordant=NA
        bl_lead <- bl_all[which.min(pval)]
        blood_snp     <- bl_lead$SNP
        blood_slope   <- bl_lead$beta
        blood_slope_s <- sign(bl_lead$beta)
        blood_pval    <- bl_lead$pval
        blood_note    <- sprintf(
          "different_index_snp_no_position_match; exposure lead pos=%s not in eQTLGen signif; eQTLGen lead pos=%s",
          lead$pos, bl_lead$pos)
        blood_conc    <- NA
        cat(sprintf("  blood (%s): exposure lead pos=%s NOT in eQTLGen → concordant=NA\n", g, lead$pos))
      } else {
        # Position matched — align alleles to exposure effect allele, then compare sign
        row <- lead_match[1]
        exp_eff <- toupper(lead$effect_a)
        exp_oth <- toupper(lead$other_a)
        eqt_eff <- toupper(row$effect_allele)
        eqt_oth <- toupper(row$other_allele)
        if (eqt_eff == exp_eff) {
          # Same effect allele → no flip needed
          aligned_beta <- row$beta
          align_note <- "matched_lead"
        } else if (eqt_eff == exp_oth && eqt_oth == exp_eff) {
          # eQTLGen effect allele is the exposure OTHER allele → flip beta
          aligned_beta <- -row$beta
          align_note <- "matched_lead (allele-flipped to align to exposure effect allele)"
        } else {
          # Alleles don't correspond → cannot align
          aligned_beta <- NA_real_
          align_note <- "matched_lead_pos_but_allele_mismatch_cannot_align"
        }
        blood_snp     <- row$SNP
        blood_slope   <- aligned_beta
        blood_slope_s <- if (!is.na(aligned_beta)) sign(aligned_beta) else NA_real_
        blood_pval    <- row$pval
        blood_note    <- sprintf("eQTLGen signif at exposure lead position; %s", align_note)
        blood_conc    <- if (!is.na(aligned_beta) && !is.na(lead$beta)) (sign(aligned_beta) == sign(lead$beta)) else NA
        cat(sprintf("  blood (%s): matched pos=%s eqt_eff=%s exp_eff=%s aligned_beta=%.4f concordant=%s\n",
                    g, lead$pos, eqt_eff, exp_eff, ifelse(is.na(aligned_beta), NA, aligned_beta), blood_conc))
      }
    }
  }

  results[[length(results)+1]] <- data.table(
    gene             = g,
    source           = mr$source,
    tissue           = "eQTLGen_Blood",
    tissue_lead_snp  = blood_snp,
    tissue_slope     = blood_slope,
    tissue_slope_sign = blood_slope_s,
    tissue_pval      = blood_pval,
    ss_mr_dir        = mr$dir,
    concordant       = blood_conc,
    note             = blood_note
  )
}

# ---- Write output ----
out_dt <- rbindlist(results, fill = TRUE)
dir.create("results/validation", recursive = TRUE, showWarnings = FALSE)
fwrite(out_dt, "results/validation/ss_gtex_concordance.tsv", sep = "\t")
cat(sprintf("\nSaved: results/validation/ss_gtex_concordance.tsv  (%d rows)\n", nrow(out_dt)))
print(out_dt[, .(gene, tissue, tissue_slope, tissue_pval, concordant, note)])
cat("\nDone.\n")
