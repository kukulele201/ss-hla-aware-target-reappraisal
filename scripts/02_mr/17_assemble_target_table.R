#!/usr/bin/env Rscript
# 17_assemble_target_table.R
# Stage 2.5: Assemble + apply the promotion gate for the SS Layer-2 tiered target table.
#
# Input tables (all paths relative to SS_ROOT):
#   results/mr/ss_pqtl_mr.tsv               — 18 MHC pQTL hits (BONF)
#   results/eqtl_mr/ss_ifn_hubs.tsv         — 5 eQTL IFN hubs
#   results/coloc/ss_pqtl_coloc.tsv         — non-MHC pQTL ABF coloc (CD40/IL12B/SH2B3)
#   results/coloc/ss_ifn_hubs_coloc.tsv     — IFN hub ABF coloc
#   results/coloc/ss_mhc_susie_summary.tsv  — 18 MHC SuSiE summary
#   results/validation/ss_smr_heidi.tsv     — SMR/HEIDI (CD40/SH2B3/STAT4)
#   results/validation/ss_gtex_concordance.tsv — optional GTEx concordance
#   results/drug/ss_drug_annotation.tsv     — drug tractability (Step 1)
#   results/drug/ss_phewas_safety.tsv       — pheWAS safety (Step 2, non-blocking)
#
# Output: results/drug/ss_target_table.tsv
#
# Tier / promotion gate: verbatim from Global Constraints spec §3.5 with ONE user-locked override:
#
# LOCKED DECISION (authorized by user, documented in PROGRESS.md and .superpowers/sdd/progress.md):
#   ALL mhc_flag==TRUE proteins → tier=3L, claim_label="excluded", regardless of cs_agreement.
#   The 3 cs_agreement==TRUE MHC passers (HLA-E, BTN2A1, BTN3A2) are specifically NOT promoted
#   to Tier 2 because signal-pair colocalizations in the MHC region are not separable from
#   HLA-haplotype LD effects; these are flagged for HLA-conditional follow-up only.
#   mhc_note distinguishes the two sub-groups (see gate rule A below).

suppressPackageStartupMessages({
  library(data.table)
})

SS_ROOT <- Sys.getenv("SS_ROOT", "/mnt/data3t/ss综合征")
setwd(SS_ROOT)

# Helper: safe read
rd <- function(p) {
  fp <- file.path(SS_ROOT, p)
  if (!file.exists(fp)) stop(paste("Missing:", fp))
  fread(fp)
}

# ============================================================
# 1. Load MR tables
# ============================================================

# pQTL MR (18 MHC hits)
pqtl <- rd("results/mr/ss_pqtl_mr.tsv")
# Standardise columns: Gene -> gene, pval -> pval
setnames(pqtl, "Gene", "gene", skip_absent = TRUE)
setnames(pqtl, "pval", "pval", skip_absent = TRUE)
pqtl[, source := "pQTL"]
pqtl[, sig_hub := NA_character_]
# non-MHC pQTL (CD40/IL12B/SH2B3) — also in ss_pqtl_mr but those 3 aren't there;
# they are nominal hits. We load from coloc table and supplement MR stats from pqtl_mr if present.

# eQTL MR (5 IFN hubs)
eqtl <- rd("results/eqtl_mr/ss_ifn_hubs.tsv")
setnames(eqtl, "p", "pval", skip_absent = TRUE)
eqtl[, source := "eQTL"]
eqtl[, mhc_flag := FALSE]
eqtl[, sig := NA_character_]
eqtl[, UniProt := NA_character_]
eqtl[, chr := NA_integer_]

# ============================================================
# 2. Load coloc tables
# ============================================================

pqtl_coloc <- rd("results/coloc/ss_pqtl_coloc.tsv")
# Keep primary rows (may have one row per gene with multiple sources; take first/primary)
pqtl_coloc_g <- pqtl_coloc[, .(
  PP_H4         = PP_H4[1],
  PP_H3         = PP_H3[1],
  dir_consistent    = dir_consistent[1],
  dense_coloc_input = dense_coloc_input[1],
  coloc_pass    = pass[1]
), by = gene]

ifn_coloc <- rd("results/coloc/ss_ifn_hubs_coloc.tsv")
setnames(ifn_coloc, "pass", "coloc_pass", skip_absent = TRUE)
ifn_coloc_g <- ifn_coloc[, .(gene, PP_H4, PP_H3, dir_consistent, dense_coloc_input, coloc_pass)]

# Combined coloc (non-MHC only — MHC gets SuSiE instead)
coloc_all <- rbindlist(list(pqtl_coloc_g, ifn_coloc_g), use.names = TRUE, fill = TRUE)

# ============================================================
# 3. Load MHC SuSiE summary
# ============================================================

mhc_susie <- rd("results/coloc/ss_mhc_susie_summary.tsv")
# cs_agreement is character "TRUE"/"FALSE"/"NA" possibly; standardize
mhc_susie[, cs_agreement := as.logical(cs_agreement)]

# ============================================================
# 4. Load SMR/HEIDI
# ============================================================

smr <- rd("results/validation/ss_smr_heidi.tsv")
setnames(smr, "p_HEIDI", "heidi_p", skip_absent = TRUE)
smr_g <- smr[, .(gene, b_SMR, se_SMR, p_SMR, heidi_p, heidi_linkage, smr_status)]

# ============================================================
# 5. Load drug annotation (non-blocking)
# ============================================================

drug_path <- file.path(SS_ROOT, "results/drug/ss_drug_annotation.tsv")
if (file.exists(drug_path)) {
  drug <- fread(drug_path)
  drug_g <- drug[, .(gene, ot_tier, modalities, clinical_known)]
} else {
  cat("[WARN] ss_drug_annotation.tsv not found — drug columns will be NA\n")
  drug_g <- data.table(gene = character(0), ot_tier = character(0),
                       modalities = character(0), clinical_known = character(0))
}

# ============================================================
# 6. Load pheWAS safety (non-blocking)
# ============================================================

phewas_path <- file.path(SS_ROOT, "results/drug/ss_phewas_safety.tsv")
if (file.exists(phewas_path)) {
  phewas_raw <- fread(phewas_path)
  # Summarise to one row per gene: top non-cancer flag and api status
  phewas_g <- phewas_raw[, .(
    phewas_top_disease = ifelse(
      any(status == "ok" & !(is.na(is_cancer)) & !is_cancer, na.rm = TRUE),
      disease_name[which.max(ifelse(status=="ok" & !is.na(is_cancer) & !is_cancer, overall_score, -1))],
      NA_character_
    ),
    phewas_top_score = max(overall_score[status=="ok" & !is.na(is_cancer) & !is_cancer], na.rm = TRUE),
    phewas_status = status[1]
  ), by = gene]
  phewas_g[is.infinite(phewas_top_score), phewas_top_score := NA_real_]
} else {
  cat("[WARN] ss_phewas_safety.tsv not found — pheWAS columns will be NA\n")
  phewas_g <- data.table(gene = character(0), phewas_top_disease = character(0),
                         phewas_top_score = numeric(0), phewas_status = character(0))
}

# ============================================================
# 7. Build universe: one row per candidate
# ============================================================

# Non-MHC pQTL targets (CD40, IL12B, SH2B3) — MR stats from nominal run
# These appear in ss_pqtl_mr.tsv with mhc_flag=False; grab them if present, else construct
non_mhc_genes <- c("CD40", "IL12B", "SH2B3")
# Check pqtl table for non-MHC entries (mhc_flag=="False" or FALSE)
pqtl_copy <- copy(pqtl)
pqtl_copy[, mhc_flag := as.logical(mhc_flag)]

# Restrict MHC rows to the 18 Bonferroni hits only (as specified in task brief + config.yaml).
# Non-BONF MHC proteins (nom/blank sig) are excluded from the universe — they are not
# part of the 18 Bonferroni MHC hits targeted by MHC SuSiE colocalization.
mhc_rows   <- pqtl_copy[mhc_flag == TRUE & sig == "BONF"]
nonmhc_pqtl <- pqtl_copy[mhc_flag == FALSE & gene %in% non_mhc_genes]

# non-MHC pQTL (CD40/IL12B/SH2B3) are present in ss_pqtl_mr.tsv with sig=nom, mhc_flag=False.
# They may appear multiple rows if multiple UKB-PPP sources; deduplicate by taking lowest pval row.
if (nrow(nonmhc_pqtl) > 0) {
  nonmhc_pqtl <- nonmhc_pqtl[order(pval)][!duplicated(gene)]
}
existing_nonmhc <- nonmhc_pqtl$gene
missing_nonmhc  <- setdiff(non_mhc_genes, existing_nonmhc)
if (length(missing_nonmhc) > 0) {
  cat(sprintf("[WARN] Non-MHC pQTL genes not found in ss_pqtl_mr.tsv: %s — these will have NA MR stats\n",
              paste(missing_nonmhc, collapse=", ")))
}

# Combine all rows
# MHC rows
mhc_rows[, sig_hub := NA_character_]
# eQTL rows — rename columns for uniform stack
eqtl_rows <- copy(eqtl)
setnames(eqtl_rows, "p", "pval", skip_absent = TRUE)

# Build unified table
all_rows <- rbindlist(list(mhc_rows, nonmhc_pqtl, eqtl_rows), use.names = TRUE, fill = TRUE)
dt <- copy(all_rows)
dt[, mhc_flag := as.logical(mhc_flag)]

# ============================================================
# 8. Join MHC SuSiE columns
# ============================================================

dt <- merge(dt, mhc_susie[, .(gene, cs_agreement, best_pair_PP_H4,
                                best_pair_PP_H3, susie_status, cs_unstable)],
            by = "gene", all.x = TRUE)

# ============================================================
# 9. Join non-MHC coloc columns (only for non-MHC genes)
# ============================================================

dt <- merge(dt, coloc_all[, .(gene, PP_H4, PP_H3, dir_consistent,
                               dense_coloc_input, coloc_pass)],
            by = "gene", all.x = TRUE)

# MHC genes' ABF PP_H4 stays NA (they did not run standard ABF coloc)
# That is already the case since mhc_susie rows have no PP_H4 column

# ============================================================
# 10. Join SMR/HEIDI
# ============================================================

dt <- merge(dt, smr_g, by = "gene", all.x = TRUE)

# ============================================================
# 11. Join drug + pheWAS
# ============================================================

dt <- merge(dt, drug_g,   by = "gene", all.x = TRUE)
dt <- merge(dt, phewas_g, by = "gene", all.x = TRUE)

# ============================================================
# 12. Compute gate intermediate flags
# ============================================================

# class-corrected significance
dt[, class_sig := (source == "pQTL" & sig == "BONF") |
                  (source == "eQTL" & sig_hub == "BONF_hub")]

# dense coloc support (requires dense_coloc_input==TRUE, PP_H4>=0.8, ratio>=5)
dt[is.na(dense_coloc_input), dense_coloc_input := FALSE]
dt[, dense_coloc_input := as.logical(dense_coloc_input)]
dt[, dir_consistent := as.logical(dir_consistent)]
dt[is.na(dir_consistent), dir_consistent := FALSE]
dt[, coloc_supported := !is.na(PP_H4) & PP_H4 >= 0.8 &
     (PP_H4 / ifelse(is.na(PP_H3) | PP_H3 == 0, 1e-9, PP_H3)) >= 5 &
     dense_coloc_input == TRUE]

# HEIDI: p<0.05 = likely linkage (NA = SMR not run, does NOT block)
dt[, heidi_p := as.numeric(heidi_p)]
dt[, heidi_fail := !is.na(heidi_p) & heidi_p < 0.05]

# Replication (Task 10): join the per-gene `replicated` boolean from ss_replication.tsv
# if present, so the "confirmed SS target" claim_label path is data-driven (not dead code).
# Current Task-10 outcome: no full independent SS sumstats deposited → all replicated=FALSE
# (STAT4 is locus-level only, NOT statistical replication). Absent file → default FALSE.
dt[, replicated := FALSE]
rep_path <- file.path(SS_ROOT, "results/validation/ss_replication.tsv")
if (file.exists(rep_path)) {
  rep <- fread(rep_path)
  if (all(c("gene", "replicated") %in% names(rep))) {
    rep[, replicated := as.logical(replicated)]
    dt[rep, on = "gene", replicated := ifelse(is.na(i.replicated), FALSE, i.replicated)]
  }
}

# ============================================================
# 13. PROMOTION GATE
# ============================================================

dt[, tier := NA_integer_]
dt[, mhc_note := NA_character_]

# (A) HARD EXCLUSION: ALL mhc_flag==TRUE → tier=3, REGARDLESS of cs_agreement.
#
# LOCKED USER DECISION (see PROGRESS.md + .superpowers/sdd/progress.md):
#   The 3 MHC proteins with cs_agreement==TRUE (HLA-E, BTN2A1, BTN3A2) MUST also be
#   excluded (Tier 3), NOT promoted to Tier 2.
#   Rationale: signal-pair SuSiE coloc in the MHC region cannot separate genuine
#   causal effects from HLA-haplotype LD; flagged for HLA-conditional follow-up only.
#   Overrides the plan's gate rule (A) which would have let cs_agreement==TRUE pass through.
dt[mhc_flag == TRUE & (is.na(cs_agreement) | cs_agreement != TRUE),
   `:=`(tier = 3L,
        mhc_note = "HLA-linkage (no SuSiE signal-pair coloc)")]
dt[mhc_flag == TRUE & !is.na(cs_agreement) & cs_agreement == TRUE,
   `:=`(tier = 3L,
        mhc_note = "MHC-region signal-pair not separable from HLA-haplotype; flagged for HLA-conditional follow-up")]

# (B) Tier 1: class-sig AND >=2 IV AND dense coloc-supported AND dir-consistent AND not HEIDI-fail
dt[is.na(tier) & class_sig & n_iv >= 2 & coloc_supported & dir_consistent & !heidi_fail,
   tier := 1L]

# (C) Tier 2 (suggestive)
dt[is.na(tier) & (
     (class_sig & n_iv < 2) |
     (pval < 0.05) |
     (!is.na(PP_H4) & PP_H4 >= 0.5 & PP_H4 < 0.8) |
     (coloc_supported & !dir_consistent) |
     (coloc_supported & heidi_fail)
   ), tier := 2L]

# (D) everything else → excluded
dt[is.na(tier), tier := 3L]

# Promote flag
dt[, promote_to_layer3 := tier == 1L]

# Claim label
dt[, claim_label := fifelse(tier == 1L & replicated == TRUE, "confirmed SS target",
                    fifelse(tier == 1L,  "FinnGen-anchored candidate",
                    fifelse(tier == 2L,  "suggestive",
                            "excluded")))]

# ============================================================
# 14. Column ordering and output
# ============================================================

col_order <- c(
  "gene", "UniProt", "chr", "source", "n_iv", "F_min",
  "b", "se", "OR", "pval", "sig", "sig_hub",
  "class_sig", "mhc_flag", "cs_agreement", "best_pair_PP_H4", "susie_status", "cs_unstable", "mhc_note",
  "PP_H4", "PP_H3", "dir_consistent", "dense_coloc_input", "coloc_pass", "coloc_supported",
  "b_SMR", "se_SMR", "p_SMR", "heidi_p", "heidi_linkage", "smr_status", "heidi_fail",
  "replicated", "tier", "promote_to_layer3", "claim_label",
  "ot_tier", "modalities", "clinical_known",
  "phewas_top_disease", "phewas_top_score", "phewas_status"
)

present_cols <- intersect(col_order, names(dt))
extra_cols   <- setdiff(names(dt), col_order)
dt <- dt[, c(present_cols, extra_cols), with = FALSE]

# ============================================================
# 15. Print summary
# ============================================================

cat("\n========== SS Layer-2 Target Table Summary ==========\n")
cat(sprintf("Total rows: %d\n", nrow(dt)))
cat(sprintf("Tier 1 (FinnGen-anchored / confirmed): %d\n", sum(dt$tier == 1L)))
cat(sprintf("Tier 2 (suggestive): %d — %s\n", sum(dt$tier == 2L),
            paste(sort(dt$gene[dt$tier == 2L]), collapse = ", ")))
cat(sprintf("Tier 3 (excluded): %d\n", sum(dt$tier == 3L)))
cat(sprintf("  MHC-excluded: %d (incl. %d cs-passers with locked-decision override)\n",
            sum(dt$mhc_flag == TRUE),
            sum(dt$mhc_flag == TRUE & !is.na(dt$cs_agreement) & dt$cs_agreement == TRUE)))

cat("\n--- Tier 2 details ---\n")
if (sum(dt$tier == 2L) > 0) {
  t2_cols <- c("gene","source","n_iv","pval","sig","sig_hub","PP_H4","coloc_supported",
                "dir_consistent","heidi_p","heidi_linkage","class_sig","mhc_flag")
  print(dt[tier == 2L, intersect(t2_cols, names(dt)), with = FALSE])
}

cat("\n--- MHC passers (cs_agreement==TRUE, excluded per locked decision) ---\n")
print(dt[mhc_flag == TRUE & !is.na(cs_agreement) & cs_agreement == TRUE,
         .(gene, tier, claim_label, mhc_note)])

# --- Locked-decision invariants (hard self-check; fail loudly if the gate regresses) ---
# ALL mhc_flag proteins must be Tier 3 / excluded, INCLUDING the 3 cs_agreement==TRUE passers.
stopifnot(all(dt$tier[dt$mhc_flag == TRUE] == 3L))
stopifnot(all(dt$claim_label[dt$mhc_flag == TRUE] == "excluded"))
stopifnot(all(dt$tier[dt$mhc_flag == TRUE & !is.na(dt$cs_agreement) & dt$cs_agreement == TRUE] == 3L))
# No non-Tier-1 row may be promoted to Layer 3.
stopifnot(all(dt$promote_to_layer3[dt$tier != 1L] == FALSE))

out_path <- file.path(SS_ROOT, "results/drug/ss_target_table.tsv")
fwrite(dt, out_path, sep = "\t")
cat(sprintf("\n[OK] Wrote %s (%d rows x %d cols)\n", out_path, nrow(dt), ncol(dt)))
cat("[DONE] Assembly complete\n")
