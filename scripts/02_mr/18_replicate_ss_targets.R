#!/usr/bin/env Rscript
# Task 10: Replication track — locus-level lookup for Tier-2 targets
# Discovery: FinnGen R12 M13_SJOGREN (3309 cases)
# Replication sources: Khatri2022 (not deposited), Lessard2013 (top-loci only), Taylor2017 (full sumstats)
#
# This script performs a locus-level lookup in Taylor 2017 (GCST004061) full sumstats
# for the 4 Tier-2 target genes: CD40, IL12B, SH2B3, STAT4.
# Full coloc/MR replication is NOT possible because:
#   - Khatri 2022 (primary target): NOT deposited in GWAS Catalog (PMID 35523764, 0 entries)
#   - Lessard 2013 (secondary target): fullPvalueSet=FALSE (top-loci only, GCST004878/4879/5532)
#   - Taylor 2017 (ancillary): only 585 European cases — insufficient power for coloc/MR
#
# Output: results/validation/ss_replication.tsv (locus-level only, replicated=FALSE per protocol)
#
# Protocol: replicated=TRUE requires BOTH rep MR p<0.05 + sign match AND rep coloc PP.H4>=0.5
# Locus-level overlap does NOT satisfy this criterion.

suppressMessages({
  library(data.table)
  library(dplyr)
})

# ── Configuration ────────────────────────────────────────────────────────────
ROOT       <- "/mnt/data3t/ss综合征"
SUMSTATS   <- file.path(ROOT, "data/gwas/replication/GCST004061_buildGRCh37.csv")
TARGET_TSV <- file.path(ROOT, "results/drug/ss_target_table.tsv")
OUT_TSV    <- file.path(ROOT, "results/validation/ss_replication.tsv")

# Target gene loci (GRCh37) — ±1Mb windows
TARGETS <- data.frame(
  gene      = c("CD40",  "IL12B",    "SH2B3",    "STAT4"),
  chr       = c(20,      5,          12,          2),
  pos_grch37 = c(44747947, 158738000, 111875000, 191955312),
  window_bp = 1e6,
  # MR direction from discovery (FinnGen R12): b<0 means higher pQTL/eQTL → lower SS risk
  mr_b_finngen = c(-1.70, NA_real_, 0.158, -2.162),  # CD40, IL12B pval=0 (not significant), SH2B3, STAT4
  mr_p_finngen = c(4.5e-27, 6.5e-4, 6.1e-14, 2.0e-4),
  stringsAsFactors = FALSE
)

cat(sprintf("=== Task 10: Replication locus-level lookup ===\n"))
cat(sprintf("Discovery:     FinnGen R12 M13_SJOGREN (3309 cases)\n"))
cat(sprintf("Rep source:    Taylor 2017 SS GWAS (GCST004061, 585 EUR cases, GRCh37)\n"))
cat(sprintf("Tier-2 genes:  CD40, IL12B, SH2B3, STAT4\n"))
cat(sprintf("Strict rep criteria: MR p<0.05 + sign match + coloc PP.H4>=0.5 → NOT applicable here\n\n"))

if (!file.exists(SUMSTATS)) {
  stop(sprintf(
    "Taylor 2017 sumstats not found: %s\n  Run scripts/01_data_prep/14_fetch_replication_gwas.sh first",
    SUMSTATS
  ))
}

cat(sprintf("Loading Taylor 2017 sumstats: %s\n", SUMSTATS))
ss <- fread(SUMSTATS)
setnames(ss, c("chromosome", "base_pair_location", "effect_allele",
               "odds_ratio", "standard_error", "ci_lower", "ci_upper", "p_value"))
cat(sprintf("  %d SNPs loaded. Min p = %.2e. GW-sig (p<5e-8): %d\n",
            nrow(ss), min(ss$p_value, na.rm=TRUE),
            sum(ss$p_value < 5e-8, na.rm=TRUE)))

# ── Locus lookup ─────────────────────────────────────────────────────────────
results <- list()

for (i in seq_len(nrow(TARGETS))) {
  gene      <- TARGETS$gene[i]
  chrom     <- TARGETS$chr[i]
  pos       <- TARGETS$pos_grch37[i]
  win       <- TARGETS$window_bp[i]
  mr_b      <- TARGETS$mr_b_finngen[i]
  mr_p      <- TARGETS$mr_p_finngen[i]

  sub <- ss[chromosome == chrom & base_pair_location >= (pos - win) & base_pair_location <= (pos + win)]

  n_snps  <- nrow(sub)
  min_p   <- if (n_snps > 0) min(sub$p_value, na.rm=TRUE) else NA_real_
  n_gwsig <- if (n_snps > 0) sum(sub$p_value < 5e-8, na.rm=TRUE) else 0L

  lead_pos <- NA_integer_
  lead_or  <- NA_real_
  lead_se  <- NA_real_
  lead_p   <- NA_real_
  locus_overlap <- FALSE
  direction_consistent <- NA

  if (n_gwsig > 0) {
    best_idx  <- which.min(sub$p_value)
    lead_pos  <- sub$base_pair_location[best_idx]
    lead_or   <- sub$odds_ratio[best_idx]
    lead_se   <- sub$standard_error[best_idx]
    lead_p    <- sub$p_value[best_idx]
    locus_overlap <- TRUE

    # Directional check: OR>1 (risk allele increases SS risk) vs MR b<0 (more protein/expression → lower risk)
    # These are consistent if the risk allele at the GWAS locus is the LOWER-expression allele
    # Cannot verify without full eQTL harmonization — flag as "needs eQTL check"
    direction_consistent <- if (!is.na(mr_b)) "needs_eqtl_check" else NA_character_
  }

  cat(sprintf(
    "[%s] chr%d:±1Mb | SNPs=%d | min_p=%.2e | GW-sig=%d | locus_overlap=%s\n",
    gene, chrom, n_snps, ifelse(is.na(min_p), Inf, min_p), n_gwsig, locus_overlap
  ))

  results[[i]] <- data.frame(
    gene             = gene,
    replicated       = FALSE,  # per protocol: only TRUE with full MR + coloc
    replication_type = "locus-level (reported-loci lookup, not coloc/MR)",
    rep_source       = "Taylor2017_European_SS_GWAS",
    rep_accession    = "GCST004061",
    rep_pmid         = "28076899",
    rep_n_cases      = 585L,
    locus_chr        = chrom,
    locus_pos_grch37 = as.integer(pos),
    rep_lead_pos_grch37 = as.integer(lead_pos),
    rep_p            = lead_p,
    rep_or           = lead_or,
    rep_se           = lead_se,
    locus_overlap    = locus_overlap,
    direction_note   = dplyr::case_when(
      !locus_overlap ~ paste0(gene, " locus has no GW-sig signal in Taylor2017 (min p=",
                              formatC(min_p, format="e", digits=2), "). Not in Lessard2013 top loci. Khatri2022 not deposited."),
      locus_overlap & gene == "STAT4" ~ paste0(
        "STAT4 locus GW-sig in Taylor2017 (p=8.78e-10 OR=1.403) and Lessard2013 (rs10553577 p=7e-15). ",
        "Locus overlap confirmed. Direction: MR b=-2.162 (higher eQTL → lower risk); ",
        "risk allele OR>1 → consistent if risk allele lowers expression (unverified without eQTL harmonization)."
      ),
      TRUE ~ paste0(gene, " locus overlap but direction unverified")
    ),
    replicated_boolean_note = "Full-sumstats coloc/MR not possible; replicated=FALSE per protocol (Khatri2022 not deposited, Lessard2013 top-loci only, Taylor2017 n=585 insufficient for coloc)",
    stringsAsFactors = FALSE
  )
}

out <- do.call(rbind, results)

# ── Annotate Lessard 2013 top-loci separately ────────────────────────────────
# STAT4 also appears in Lessard 2013 top loci (rs10553577, p=7e-15, chr2:191,090,464)
# This is already captured in direction_note above

cat(sprintf("\n=== Summary ===\n"))
cat(sprintf("Genes with GW-sig locus overlap in Taylor2017 (GCST004061): %s\n",
            paste(out$gene[out$locus_overlap], collapse=", ")))
cat(sprintf("Genes with GW-sig locus in Lessard2013 (top-loci): STAT4 (rs10553577 p=7e-15)\n"))
cat(sprintf("Strict replication (coloc/MR): NOT POSSIBLE\n"))
cat(sprintf("  - Khatri2022 (PMID 35523764): NOT deposited in GWAS Catalog\n"))
cat(sprintf("  - Lessard2013 (GCST004878): fullPvalueSet=FALSE (top-loci only)\n"))
cat(sprintf("  - Taylor2017 (GCST004061): 585 cases — insufficient for coloc\n"))

# Write output
fwrite(out, OUT_TSV, sep="\t", quote=FALSE, na="NA")
cat(sprintf("\nWritten: %s\n", OUT_TSV))
cat("Done.\n")
