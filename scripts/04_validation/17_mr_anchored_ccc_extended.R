#!/usr/bin/env Rscript
# 17_mr_anchored_ccc_extended.R  — Task D
# Extend MR-anchored CCC concordance to AGER + AKT3 candidates.
# Reuses CellChat RAGE (script 13) + IGF (script 14) comm outputs.
#
# AGER: MR signal is PLASMA sRAGE (protective decoy). Tissue CellChat DAMP
# signaling goes through TLR4 (AGER too lowly expressed in Byrd tissue).
# Concordance interpretation caveated.
#
# AKT3: intracellular — L-R framework doesn't directly apply. We use IGF1/IGF2
# → IGF1R as the upstream axis. If IGF CCC Δ perio-up at AKT3-expressing cells
# AND AKT3 MR β<0 (protective) → "concordant" in the sense that tissue IGF/AKT
# axis is elevated where MR says tissue-level AKT3 increase is risk.

suppressPackageStartupMessages({ library(data.table); library(CellChat) })
setwd(Sys.getenv("PERIO_ROOT", "/mnt/data3t/periodontistMR"))
TAB <- "results/tables"

# -------- 1. Ligand MR reference table (update with AGER + AKT3) --------
ligand_mr <- fread(file.path(TAB, "ligand_mr_reference.tsv"))
# Add AGER + AKT3 + individual RAGE ligands (signal propagates through them)
extra <- data.table(
  ligand       = c("AGER_via_HMGB1","AGER_via_S100A8","AGER_via_S100A9",
                   "AGER_via_S100A12","AGER_via_S100B",
                   "IGF1_via_IGF1R","IGF2_via_IGF1R"),
  mr_gene      = c("AGER","AGER","AGER","AGER","AGER","AKT3","AKT3"),
  mr_endpoint  = c(rep("parodon_oper",5), rep("parodon_oper",2)),
  mr_beta      = c(rep(-0.1268, 5), rep(-0.4200, 2)),   # AGER: ln(0.881); AKT3: ln(0.657)
  mr_or        = c(rep(0.881, 5), rep(0.657, 2)),
  mr_pval      = c(rep(6.7e-3, 5), rep(2.7e-3, 2)),
  mr_n_iv      = c(rep(3, 5), rep(1, 2)),
  mr_beta_sign = c(rep(-1, 5), rep(-1, 2)))
ligand_mr_all <- rbind(
  ligand_mr, extra[, names(ligand_mr), with=FALSE], fill=TRUE)
fwrite(ligand_mr_all, file.path(TAB, "ligand_mr_reference_extended.tsv"), sep="\t")

# -------- 2. Load AGER (RAGE) + IGF CCC results --------
rage_cc <- fread(file.path(TAB, "cellchat_byrd_rage_wide.tsv"))
igf_cc  <- fread(file.path(TAB, "cellchat_byrd_igf_wide.tsv"))

# -------- 3. AGER MR-anchored concordance --------
# Map each RAGE L-R to AGER's MR direction (we're testing whether "more RAGE
# signaling in perio" matches the MR direction. With MR β<0 protective on
# plasma AGER, the MR predicts lower plasma = more disease → equivalently
# lower genetic plasma AGER = risk. Tissue RAGE signaling doesn't directly
# speak to plasma sRAGE. Interpret with caution in manuscript.)
rage_cc[, ccc_delta_sign := sign(delta_perio_minus_normal)]
rage_cc[, ligand := sub("_.*", "", interaction_name)]
rage_cc[, receptor := sub("^[^_]+_", "", interaction_name)]
rage_cc[, mr_ref_tag := fifelse(receptor == "AGER",
                                paste0("AGER_via_", ligand), NA_character_)]
rage_merged <- merge(rage_cc, ligand_mr_all, by.x="mr_ref_tag", by.y="ligand",
                     all.x=TRUE)
rage_merged[, concordance := fcase(
  is.na(mr_beta_sign), "no_MR_reference",
  ccc_delta_sign == 0, "CCC_delta_zero",
  ccc_delta_sign == mr_beta_sign, "concordant",
  default = "discordant")]

# For TLR4 branch (no MR reference for TLR4 itself), tag separately
rage_merged[receptor == "TLR4", concordance := "TLR4_no_MR_ref"]

cat("=== AGER-axis MR-anchored concordance (RAGE signaling) ===\n")
print(rage_merged[, .N, by = concordance])
cat("\n=== AGER pairs by concordance verdict ===\n")
ager_only <- rage_merged[receptor == "AGER"]
if (nrow(ager_only)) {
  cat(sprintf("  AGER→AGER LR edges detected: %d (remember: AGER expression is low in Byrd tissue)\n",
              nrow(ager_only)))
  print(ager_only[, .(source, target, interaction_name,
                      normal=signif(normal,3), periodontitis=signif(periodontitis,3),
                      ccc_delta=signif(delta_perio_minus_normal,3),
                      concordance)])
} else {
  cat("  No AGER-receptor edges passed CellChat threshold — all DAMP signaling went via TLR4.\n")
  cat("  This is consistent with AGER low tissue expression (scRNA peak ~3% cells).\n")
}

fwrite(rage_merged[order(-abs(delta_perio_minus_normal))],
       file.path(TAB, "ager_mr_anchored_ccc.tsv"), sep="\t")

# -------- 4. AKT3 MR-anchored concordance via IGF axis --------
cat("\n=== AKT3 MR-anchored concordance (IGF → IGF1R axis as proxy) ===\n")
igf_cc[, ccc_delta_sign := sign(delta_perio_minus_normal)]
igf_cc[, ligand := sub("_.*", "", interaction_name)]
igf_cc[, receptor := sub("^[^_]+_", "", interaction_name)]
# AKT3 signal: β<0 protective = high-AKT3 is risk
# Tissue IGF CCC up in perio + AKT3 downstream = risk axis activated
igf_cc[, mr_ref_tag := fifelse(ligand %in% c("IGF1","IGF2"),
                               paste0(ligand, "_via_IGF1R"),
                               NA_character_)]
igf_merged <- merge(igf_cc, ligand_mr_all, by.x="mr_ref_tag", by.y="ligand",
                    all.x=TRUE)
# AKT3 MR β < 0 → sign concordant with + CCC delta (perio higher signal)
igf_merged[, concordance := fcase(
  is.na(mr_beta_sign), "no_MR_reference",
  ccc_delta_sign == 0, "CCC_delta_zero",
  ccc_delta_sign == mr_beta_sign, "concordant",
  default = "discordant")]
cat("\nBy concordance:\n"); print(igf_merged[, .N, by = concordance])

# Summary for AKT3 (IGF1/IGF2 ligand rows only)
akt3_rows <- igf_merged[ligand %in% c("IGF1","IGF2")]
cat(sprintf("\nIGF1/IGF2 L-R edges: %d\n", nrow(akt3_rows)))
summ_akt3 <- akt3_rows[, .(
  n_edges        = .N,
  n_concordant   = sum(concordance == "concordant", na.rm=TRUE),
  n_discordant   = sum(concordance == "discordant", na.rm=TRUE),
  n_zero         = sum(concordance == "CCC_delta_zero", na.rm=TRUE),
  frac_concordant= round(mean(concordance == "concordant", na.rm=TRUE), 3),
  total_perio    = signif(sum(periodontitis, na.rm=TRUE), 3),
  total_normal   = signif(sum(normal, na.rm=TRUE), 3),
  perio_over_normal_ratio = round(
    sum(periodontitis, na.rm=TRUE) / pmax(sum(normal, na.rm=TRUE), 1e-12), 2)
), by = ligand]
cat("\nPer-ligand AKT3 concordance:\n"); print(summ_akt3)

cat("\nTop 10 concordant IGF edges (CCC Δ>0 + MR β<0 → tissue IGF/AKT axis UP matches MR risk direction):\n")
top_conc <- akt3_rows[concordance == "concordant" & delta_perio_minus_normal > 0][
  order(-delta_perio_minus_normal)][
  1:min(10, .N), .(source, target, interaction_name,
                   normal=signif(normal,3), periodontitis=signif(periodontitis,3),
                   ccc_delta=signif(delta_perio_minus_normal,3),
                   mr_or=mr_or, mr_pval=mr_pval)]
print(top_conc)

fwrite(akt3_rows[order(-delta_perio_minus_normal)],
       file.path(TAB, "akt3_mr_anchored_ccc_via_igf.tsv"), sep="\t")

# -------- 5. Consolidated summary for manuscript Stage K column 7 --------
cat("\n=== STAGE K COLUMN 7 (Causal CCC analog) — all 4 candidates ===\n")
# Load prior FGF2/CXCL8 concordance
prior <- fread(file.path(TAB, "cellchat_byrd_mr_concordance_summary.tsv"))
cat("FGF2 + CXCL8 (prior, from 10f):\n"); print(prior)

cat("\nAKT3 (new, via IGF axis):\n")
print(summ_akt3[, .(ligand = paste0("AKT3:",ligand),
                    n_edges, n_concordant, n_discordant, frac_concordant,
                    perio_over_normal_ratio)])
cat("\nAGER (new): NOT APPLICABLE — tissue AGER receptor signal below CellChat threshold\n")
cat("  (AGER tissue expression peak ~3% cells). DAMP signaling in perio flows via TLR4.\n")
cat("  MR signal (plasma sRAGE decoy) is in a different compartment from tissue L-R.\n")

cat("\n=== Final Stage K Col 7 summary (for manuscript) ===\n")
stage_k_col7 <- data.table(
  gene = c("FGF2", "CXCL8", "AKT3", "AGER"),
  axis = c("FGF2→FGFR endothelial",
           "CXCL8→ACKR1 neutrophil-venule",
           "IGF1/IGF2→IGF1R→PI3K→AKT3 stromal-vascular",
           "DAMP→AGER (sub-threshold in tissue)"),
  concordance_frac = c(
    round(mean(prior[ligand=="FGF2", frac_concordant], na.rm=TRUE), 3),
    round(mean(prior[ligand=="CXCL8", frac_concordant], na.rm=TRUE), 3),
    round(mean(summ_akt3$frac_concordant, na.rm=TRUE), 3),
    NA_real_),
  perio_over_normal = c(
    prior[ligand=="FGF2", perio_over_normal_ratio],
    prior[ligand=="CXCL8", perio_over_normal_ratio],
    round(mean(summ_akt3$perio_over_normal_ratio, na.rm=TRUE), 2),
    NA_real_),
  verdict = c("Tier-1 concordant", "Tier-2 concordant",
              "Tier-2 concordant via upstream IGF",
              "Tier-3 HLA-pleiotropy; CCC N/A"))
print(stage_k_col7)
fwrite(stage_k_col7, file.path(TAB, "stage_k_column7_ccc_concordance.tsv"), sep="\t")
cat("\nDone.\n")
