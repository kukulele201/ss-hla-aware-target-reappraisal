#!/usr/bin/env Rscript
# =============================================================================
# L3-8: Layer2 -> Layer3 Bridge + Evidence Grid Figure + Summary
# =============================================================================
# Purpose: Join Layer-2 genetic tiers to Layer-3 single-cell/spatial evidence
#          for the 4 Tier-2 SS target genes. Produce an honest bridge table,
#          an evidence-grid figure, and write SS_layer3_summary.md.
#
# HARD FRAMING RULE: NEVER use "confirms/validates/strong/strongest/causal" affirmatively.
#   Use "cellular compatibility / localization / associational" only.
#   CD40 framing: "genetically suggestive, localization-compatible (B-cell localization;
#   GOBP_B_CELL_ACTIVATION is pan-glandular/structural NOT B-cell-specific per L3-7)"
#
# Evidence grade taxonomy (EXACTLY these four values, no others):
#   "no-cellular-data"        -- no detected localization in L3-1
#   "localization-only"       -- only (i) localization
#   "localization-compatible" -- (i) + (ii) same-gene DE (same-gene-only = WEAK)
#   "cellularly-compatible"   -- (i/ii) + >=1 INDEPENDENT context (iii/iv/v)
#                                that is "supported" in L3-7
#
# Evidence types:
#   (i)   localization  - detected in L3-1 (01_target_localization.tsv)
#   (ii)  disease-DE    - same target gene has DE data in top celltype
#   (iii) pathway ctx   - INDEPENDENT pathway supported in L3-7 (not same gene)
#   (iv)  communication - L3-4 CellChat/LR (CD40 only; all exploratory in L3-7)
#   (v)   spatial/traj  - L3-5/L3-6 (CD40 only; all exploratory in L3-7)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(stringr)
  library(gridExtra)
})

# ---- Paths ------------------------------------------------------------------
ROOT      <- "/mnt/data3t/ss综合征"
L3TABLES  <- file.path(ROOT, "cellmech/results/layer3/tables")
L3FIGS    <- file.path(ROOT, "cellmech/results/layer3/figures")
OUTTSV    <- file.path(L3TABLES, "08_layer2_layer3_bridge.tsv")
SUMMARY   <- file.path(ROOT, "cellmech/SS_layer3_summary.md")
CAPTIONS  <- file.path(L3FIGS, "08_figure_captions.md")

dir.create(L3FIGS,    showWarnings = FALSE, recursive = TRUE)
dir.create(L3TABLES,  showWarnings = FALSE, recursive = TRUE)

TIER2_GENES <- c("CD40", "SH2B3", "IL12B", "STAT4")

# =============================================================================
# DATA DISCIPLINE: verify column names BEFORE any column access
# =============================================================================
message("=== Verifying column names ===")

target_raw <- read_tsv(file.path(ROOT, "results/drug/ss_target_table.tsv"),
                        show_col_types = FALSE)
message("ss_target_table.tsv cols: ", paste(colnames(target_raw), collapse=", "))
stopifnot(all(c("gene","tier","claim_label","PP_H4","pval","OR","ot_tier",
                 "modalities","clinical_known","phewas_top_disease","single_iv")
               %in% colnames(target_raw)))

loc_raw <- read_tsv(file.path(L3TABLES, "01_target_localization.tsv"),
                    show_col_types = FALSE)
message("01_target_localization.tsv cols: ", paste(colnames(loc_raw), collapse=", "))
stopifnot(all(c("dataset","gene","celltype_harmonized","disease",
                 "n_cells","pct_expr","mean_expr","detectability")
               %in% colnames(loc_raw)))

de_cngb <- read_tsv(file.path(L3TABLES, "02_pseudobulk_de_cngb10884425.tsv"), show_col_types=FALSE)
de_cxg  <- read_tsv(file.path(L3TABLES, "02_pseudobulk_de_cxg_gzmk.tsv"),     show_col_types=FALSE)
de_zen  <- read_tsv(file.path(L3TABLES, "02_pseudobulk_de_zen20588865.tsv"),   show_col_types=FALSE)
message("DE cols: ", paste(colnames(de_cngb), collapse=", "))
stopifnot(all(c("gene","log2FC_shrunk","pval","padj","celltype",
                 "contrast","n_donors_case","n_donors_ctrl","powered")
               %in% colnames(de_cngb)))

cons <- read_tsv(file.path(L3TABLES, "07_layer3_consistency.tsv"), show_col_types=FALSE)
message("07_layer3_consistency.tsv cols: ", paste(colnames(cons), collapse=", "))
stopifnot(all(c("finding_type","target","celltype","datasets_used",
                 "n_powered","n_descriptive","verdict","note")
               %in% colnames(cons)))

spat_raw <- read_tsv(file.path(L3TABLES, "06_cd40_colocalization.tsv"), show_col_types=FALSE)
message("06_cd40_colocalization.tsv cols: ", paste(colnames(spat_raw), collapse=", "))
stopifnot(all(c("dataset","instrument","unit","subset","gene","n_units",
                 "rho_spearman","p_value","evidence_class")
               %in% colnames(spat_raw)))

traj <- read_tsv(file.path(L3TABLES, "05_trajectory_abundance.tsv"), show_col_types=FALSE)
message("05_trajectory_abundance.tsv cols: ", paste(colnames(traj), collapse=", "))
stopifnot(all(c("dataset","n_donors_SS","n_donors_Control","cd40_pseudotime_spearman_rho",
                 "cd40_pseudotime_spearman_p")
               %in% colnames(traj)))

lr_cngb <- read_tsv(file.path(L3TABLES, "04_cellchat_LR_cngb10884425.tsv"), show_col_types=FALSE)
message("04_cellchat_LR_cngb10884425.tsv cols: ", paste(colnames(lr_cngb), collapse=", "))

message("=== All column checks passed ===\n")

# =============================================================================
# Extract Layer-2 data
# =============================================================================
l2 <- target_raw %>%
  filter(gene %in% TIER2_GENES) %>%
  select(gene, tier, claim_label, PP_H4, pval, OR,
         ot_tier, modalities, clinical_known, phewas_top_disease, single_iv)

message("Layer-2 Tier-2 rows:")
print(l2)

# =============================================================================
# L3-1: Top celltype per gene (highest mean_expr in SS, from localization table)
# =============================================================================
top_ct_loc <- loc_raw %>%
  filter(gene %in% TIER2_GENES, disease == "SS") %>%
  group_by(gene) %>%
  slice_max(mean_expr, n=1, with_ties=FALSE) %>%
  ungroup() %>%
  select(gene, top_celltype=celltype_harmonized,
         top_mean_expr=mean_expr, top_detectability=detectability)

message("Top celltype from localization (SS condition):")
print(top_ct_loc)

# IL12B check -- is it in localization table?
il12b_in_loc <- any(loc_raw$gene == "IL12B")
message(sprintf("IL12B in 01_target_localization.tsv: %s", il12b_in_loc))

# If IL12B is absent from localization: add a placeholder for bridge join
if (!il12b_in_loc) {
  il12b_top <- tibble(gene="IL12B",
                       top_celltype="absent (below L3-1 detection threshold)",
                       top_mean_expr=NA_real_,
                       top_detectability="undetected")
  top_ct_full <- bind_rows(top_ct_loc, il12b_top)
} else {
  top_ct_full <- top_ct_loc
}

message("Full top_celltype table:")
print(top_ct_full)

# =============================================================================
# L3-2: Disease-DE summary per gene in its primary celltype
# =============================================================================
de_all <- bind_rows(
  de_cngb %>% mutate(dataset = "cngb10884425"),
  de_cxg  %>% mutate(dataset = "cxg_gzmk"),
  de_zen  %>% mutate(dataset = "zen20588865")
)

get_de_summary <- function(g, ct) {
  rows <- de_all %>%
    filter(gene == g, celltype == ct) %>%
    select(dataset, log2FC_shrunk, pval, padj, powered, contrast)
  if (nrow(rows) == 0) {
    return(paste0("absent in celltype=", ct))
  }
  pos <- sum(rows$log2FC_shrunk > 0.05, na.rm=TRUE)
  neg <- sum(rows$log2FC_shrunk < -0.05, na.rm=TRUE)
  ns  <- sum(abs(rows$log2FC_shrunk) <= 0.05 |
               is.na(rows$log2FC_shrunk), na.rm=TRUE)
  pwr <- sum(rows$powered == TRUE, na.rm=TRUE)
  paste0("pos=", pos, ",neg=", neg, ",ns=", ns,
         ";powered=", pwr, "/", nrow(rows))
}

# Assign top celltype for DE query
de_ct_map <- c(CD40="B", SH2B3="Myeloid", IL12B="Myeloid", STAT4="CD8_T")

de_summary_df <- tibble(
  gene = TIER2_GENES,
  de_query_celltype = de_ct_map[TIER2_GENES]
) %>%
  rowwise() %>%
  mutate(ss_vs_ctrl_DE_dir = get_de_summary(gene, de_query_celltype)) %>%
  ungroup() %>%
  select(gene, ss_vs_ctrl_DE_dir)

message("DE summary per gene in primary celltype:")
print(de_summary_df)

# =============================================================================
# Pathway context per gene (from L3-7 supported findings)
# Supported in L3-7: CXCL13_disease_DE, HALLMARK_IFN_ALPHA, GOBP_B_CELL_ACTIVATION
# =============================================================================
pathway_contexts <- tibble(
  gene = TIER2_GENES,
  pathway_context = c(
    # CD40: GOBP_B_CELL_ACTIVATION is L3-7 supported but via structural/T celltypes (not B-specific)
    "GOBP_B_CELL_ACTIVATION is L3-7-supported but via structural/T celltypes, NOT B-cell-specific (per L3-7 note) -> does NOT qualify as CD40 B-cell-compartment context",
    # SH2B3: Myeloid; IFN supported; SH2B3 is JAK2 adaptor, not an IFN gene; Myeloid-specific signal 3/3 datasets
    "HALLMARK_INTERFERON_ALPHA_RESPONSE: Myeloid independently confirmatory in ALL 3 datasets (NES/padj: cngb NES=2.74 padj=2.0e-08; cxg NES=1.95 padj=1.3e-03; zen NES=2.94 padj=4.9e-08); SH2B3 is a JAK2 adaptor, independent of the IFN gene set. NOTE: L3-7 best-padj celltype for this pathway was structural (Ductal/Acinar) in some datasets, but the Myeloid-specific signal is separately confirmatory 3/3",
    # IL12B: undetected in L3-1; IFN pathway context exists at disease level but not linked to IL12B expression
    "HALLMARK_INTERFERON_ALPHA_RESPONSE (L3-7 supported; Myeloid context present; IL12B itself not detected above threshold)",
    # STAT4: IFN pathway is NOT independent (STAT4 IS the IFN TF); GOBP_B_CELL_ACTIVATION not relevant
    "none (IFN pathway is NOT independent of STAT4 - STAT4 encodes the IFN transcription factor; GOBP_B_CELL_ACTIVATION not relevant to CD8_T)"
  )
)

# =============================================================================
# Communication role (L3-4)
# =============================================================================
cd40_comm_top <- lr_cngb %>%
  filter(str_detect(interaction_name, "CD40LG_CD40"),
         str_detect(target_celltype, "B|Plasma")) %>%
  slice_max(abs(log2fc_ss_ctrl), n=1, with_ties=FALSE)
message("CD40 comm top row:")
print(cd40_comm_top)

comm_roles <- tibble(
  gene = TIER2_GENES,
  communication_role = c(
    "CD40LG-CD40 receptor (CD4_T/Myeloid -> B/Plasma; cngb donor-level wilcoxon; exploratory per L3-7)",
    "not tested in L3-4",
    "not tested in L3-4",
    "not tested in L3-4"
  )
)

# =============================================================================
# Trajectory evidence (L3-5; CD40 only)
# =============================================================================
traj_rows <- traj %>%
  select(dataset, gate_pass, cd40_pseudotime_spearman_rho, cd40_pseudotime_spearman_p)
message("Trajectory data:")
print(traj_rows)

traj_evidences <- tibble(
  gene = TIER2_GENES,
  trajectory_evidence = c(
    paste0("B->plasma pseudotime (L3-5): cngb rho=-0.323 p=0.164 (descriptive); ",
           "cxg rho=-0.687 p=0.0008 (descriptive); zen: no trajectory; ",
           "n_powered=0 across datasets (L3-7 verdict: exploratory)"),
    "not tested (trajectory restricted to B->plasma for CD40)",
    "not tested (trajectory restricted to B->plasma for CD40)",
    "not tested (trajectory restricted to B->plasma for CD40)"
  )
)

# =============================================================================
# Spatial evidence (L3-6; CD40 only; INCONCLUSIVE per L3-7)
# =============================================================================
spatial_evidences <- tibble(
  gene = TIER2_GENES,
  spatial_evidence = c(
    paste0("TLS colocalization (L3-6): INCONCLUSIVE; ",
           "cellxgene all24 rho=0.256 p=0.227 (NS); ",
           "partial rho controlling immune_frac=-0.047 (confound ~null); ",
           "SS_only rho=0.782 p=0.012 but underpowered (n=10) and confound-driven; ",
           "zenodo 5 slides rho=0.300 p=0.683 (underpowered); ",
           "L3-7 verdict: exploratory"),
    "not tested (spatial analysis restricted to CD40/TLS)",
    "not tested (spatial analysis restricted to CD40/TLS)",
    "not tested (spatial analysis restricted to CD40/TLS)"
  )
)

# =============================================================================
# Evidence grade and note (see header for taxonomy)
# Key judgments:
#   CD40: (i) B localization detected; (ii) B-cell DE absent; (iii) GOBP_B_CELL_ACTIVATION
#         supported but per L3-7 corrected note: pan-glandular/structural-T celltypes, NO B-specific signal
#         -> does NOT qualify as independent supported context for CD40 B-cell compartment
#         -> grade: localization-compatible (downgraded from cellularly-compatible)
#   SH2B3: (i) Myeloid localization detected; (ii) Myeloid DE NS/prior_dominated;
#           (iii) Myeloid IFN independently confirmatory 3/3 datasets (cngb NES=2.74 padj=2e-8;
#           cxg NES=1.95 padj=1.3e-3; zen NES=2.94 padj=4.9e-8); independent of SH2B3 -> cellularly-compatible
#   IL12B: NOT in localization table (undetected) -> no-cellular-data
#           IFN context is disease-level, not attributable to IL12B expression
#   STAT4: (i) CD8_T localization; (ii) DE NS; (iii) IFN NOT independent of STAT4
#           -> localization-compatible
# =============================================================================
evidence_grades <- tibble(
  gene = TIER2_GENES,
  evidence_grade = c(
    "localization-compatible", # CD40: i only; GOBP_B_CELL_ACTIVATION is pan-glandular/structural NOT B-specific -> grade downgraded
    "cellularly-compatible",   # SH2B3: i + iii_supported (Myeloid IFN 3/3 datasets)
    "no-cellular-data",        # IL12B: localization absent (below detection threshold)
    "localization-compatible"  # STAT4: i + ii_NS; no independent supported context
  ),
  note = c(
    paste0(
      "CD40: (i) localized to B cells (mean_expr=0.681 in SS, detected cngb); ",
      "(ii) B-cell pseudobulk DE absent in all 3 datasets (B below donor-threshold); ",
      "all other celltypes: log2FC prior_dominated/shrunk to zero; ",
      "(iii) GOBP_B_CELL_ACTIVATION (L3-7 supported): per L3-7 corrected note, supported verdict ",
      "is pan-glandular/structural-T celltypes with NO B-cell-specific confirmatory signal; ",
      "L3-7 note explicitly states do NOT interpret as B-cell-compartment activation; ",
      "(iv) CD40LG-CD40 LR axis detected in cngb (exploratory per L3-7); ",
      "(v) trajectory + spatial both exploratory per L3-7; ",
      "grade: localization-compatible (B-cell localization present; disease-DE absent/NS; ",
      "no qualifying independent supported context pertains to CD40 B-cell compartment); ",
      "framing: genetically suggestive (PP.H4=0.697), localization + associational only; ",
      "associational evidence only, no mechanistic attribution"
    ),
    paste0(
      "SH2B3: (i) localized to Myeloid (mean_expr=0.484, detected cngb); ",
      "(ii) Myeloid DE: all prior_dominated or NS across all 3 datasets; ",
      "(iii) HALLMARK_INTERFERON_ALPHA_RESPONSE: Myeloid independently confirmatory in ALL 3 datasets ",
      "(cngb NES=2.74 padj=2.0e-08; cxg NES=1.95 padj=1.3e-03; zen NES=2.94 padj=4.9e-08); ",
      "SH2B3 is a JAK2 adaptor, independent of the IFN gene set; ",
      "NOTE: L3-7 best-padj celltype overall was structural (Ductal/Acinar) but ",
      "the Myeloid-specific signal is separately confirmatory 3/3; ",
      "grade: cellularly-compatible (i + independent Myeloid-IFN supported context iii); ",
      "caveat: no powered DE for SH2B3 itself in any dataset"
    ),
    paste0(
      "IL12B: NOT detected in 01_target_localization.tsv (below per-celltype threshold); ",
      "appears in Myeloid DE for cngb and zen but log2FC prior_dominated/NS; ",
      "IFN pathway context (L3-7 supported) is disease-level, not attributed to IL12B expression; ",
      "grade: no-cellular-data (localization absent; DE present in 1-2 datasets but prior_dominated); ",
      "MR association (p=0.0053, OR=0.879) and clinical (ustekinumab Phase II pSS) noted; ",
      "PP.H4=0.009 indicates eQTL coloc not supported"
    ),
    paste0(
      "STAT4: (i) localized to CD8_T (mean_expr=0.524, detected cngb); ",
      "(ii) CD8_T DE: all NS/prior_dominated across all 3 datasets; ",
      "(iii) IFN pathway (L3-7 supported) is NOT independent of STAT4: ",
      "STAT4 encodes the canonical IFN-alpha/IFN-gamma transcription factor; ",
      "the supported IFN enrichment reflects STAT4 activity itself -> not independent; ",
      "GOBP_B_CELL_ACTIVATION pertains to B cells, not CD8_T -> not relevant; ",
      "grade: localization-compatible (i present + ii present but NS; no independent supported context)"
    )
  )
)

# =============================================================================
# Evidence types present
# =============================================================================
evidence_types_tbl <- tibble(
  gene = TIER2_GENES,
  evidence_types_present = c(
    "i,iv,v (i:B-cell localization; iii:GOBP_B_CELL_ACTIVATION supported but pan-glandular NOT B-specific per L3-7; iv:CD40LG-CD40 comm exploratory; v:trajectory+spatial exploratory; grade:localization-compatible)",
    "i,ii(NS),iii (i:Myeloid localization; ii:DE NS/prior_dominated [ii is NS so listed as ii(NS)]; iii:Myeloid-IFN pathway confirmatory 3/3 datasets independent of SH2B3)",
    "iii_context_only (IL12B undetected; IFN pathway context at disease level; localization absent)",
    "i,ii (i:CD8_T localization; ii:DE NS/prior_dominated; IFN not independent of STAT4)"
  )
)

# =============================================================================
# Assemble bridge table
# =============================================================================
bridge <- l2 %>%
  left_join(top_ct_full %>% select(gene, top_celltype), by="gene") %>%
  left_join(de_summary_df,      by="gene") %>%
  left_join(pathway_contexts,   by="gene") %>%
  left_join(comm_roles,         by="gene") %>%
  left_join(traj_evidences,     by="gene") %>%
  left_join(spatial_evidences,  by="gene") %>%
  left_join(evidence_grades,    by="gene") %>%
  left_join(evidence_types_tbl, by="gene") %>%
  rename(genetic_tier=tier, genetic_claim=claim_label) %>%
  select(gene, genetic_tier, genetic_claim, PP_H4,
         top_celltype, ss_vs_ctrl_DE_dir, pathway_context,
         communication_role, trajectory_evidence, spatial_evidence,
         evidence_grade, evidence_types_present, note)

message("\nBridge table:")
print(bridge)

# =============================================================================
# ASSERTIONS (NEUTRAL rule-compliance checks)
# =============================================================================
message("\n=== Running assertions ===")

# 1. Exactly one row per Tier-2 gene
stopifnot("bridge must have exactly 4 rows" = nrow(bridge) == 4)
stopifnot("one row per gene"                = length(unique(bridge$gene)) == 4)
stopifnot("all TIER2_GENES present"         = all(TIER2_GENES %in% bridge$gene))
message("PASS: bridge has exactly 4 rows, one per Tier-2 gene")

# 2. Evidence grade ∈ allowed set
ALLOWED_GRADES <- c("no-cellular-data","localization-only",
                     "localization-compatible","cellularly-compatible")
bad_grades <- setdiff(bridge$evidence_grade, ALLOWED_GRADES)
if (length(bad_grades) > 0)
  stop("Non-allowed evidence_grade: ", paste(bad_grades, collapse=", "))
message("PASS: all evidence_grades in allowed set: ",
        paste(bridge$evidence_grade, collapse=", "))

# 3. Framing gate: no AFFIRMATIVE forbidden words.
#    Allowed: negating phrases ("no causal", "not causal", "non-causal", "no causal inference",
#    "associational not causal", "does not establish causality")
#    Strategy: remove negating phrases first, then grep for forbidden bare words.
check_framing <- function(text_vec, label) {
  # Remove known-legitimate negating contexts
  clean <- gsub(
    "no causal inference|not causal|non-causal|does not establish causality|no causal claim|no causal|NOT causal|associational.*not causal",
    "NEGATED",
    text_vec, ignore.case=TRUE, perl=FALSE)
  # Check for bare forbidden words
  FORBIDDEN <- "\\bstrongest?\\b|\\bconfirms\\b|\\bvalidates\\b|\\bcausal\\b"
  bad_idx <- grep(FORBIDDEN, clean, ignore.case=TRUE, perl=TRUE)
  if (length(bad_idx) > 0) {
    for (i in bad_idx[1:min(3, length(bad_idx))]) {
      message("FRAMING VIOLATION in ", label, "[", i, "]: ", text_vec[i])
    }
    stop("FRAMING GATE FAILED in ", label)
  }
}
for (col in colnames(bridge)) {
  vals <- as.character(na.omit(bridge[[col]]))
  check_framing(vals, paste0("bridge$", col))
}
message("PASS: framing gate - no affirmative forbidden words in bridge table")

# 4. CD40 row checks
cd40_row <- bridge %>% filter(gene == "CD40")
stopifnot("CD40 PP_H4 must be numeric and > 0.69" =
            !is.na(cd40_row$PP_H4) && cd40_row$PP_H4 > 0.69)
stopifnot("CD40 top_celltype must be populated" =
            !is.na(cd40_row$top_celltype) && nchar(cd40_row$top_celltype) > 0)
message("PASS: CD40 PP_H4=", round(cd40_row$PP_H4, 4),
        " top_celltype=", cd40_row$top_celltype)

message("=== All assertions passed ===\n")

# =============================================================================
# Write bridge table
# =============================================================================
write_tsv(bridge, OUTTSV)
message("Bridge table written: ", OUTTSV)

# =============================================================================
# FIGURE 1: Evidence grid (genes x evidence types)
# =============================================================================
message("Building evidence grid figure...")

evid_mat <- tibble(
  gene = rep(c("CD40","SH2B3","IL12B","STAT4"), each=5),
  etype = rep(c("(i) Localization\ndetected",
                 "(ii) Disease-DE\n(same target)",
                 "(iii) Independent\npathway (supported)",
                 "(iv) Communication\nrole (LR)",
                 "(v) Spatial/\nTrajectory"), 4),
  verdict = c(
    # CD40
    "localization",   # i: B detected
    "absent",         # ii: B-cell DE absent in all datasets
    "supported",      # iii: GOBP_B_CELL_ACTIVATION supported
    "exploratory",    # iv: CD40LG-CD40 exploratory
    "exploratory",    # v: spatial+traj both exploratory
    # SH2B3
    "localization",   # i: Myeloid detected
    "exploratory",    # ii: DE NS/prior_dominated
    "supported",      # iii: IFN pathway supported
    "absent",         # iv: not tested
    "absent",         # v: not tested
    # IL12B
    "absent",         # i: NOT in localization table
    "exploratory",    # ii: DE in Myeloid (1-2 datasets, prior_dominated)
    "context-only",   # iii: IFN context exists but IL12B undetected
    "absent",         # iv: not tested
    "absent",         # v: not tested
    # STAT4
    "localization",   # i: CD8_T detected
    "exploratory",    # ii: DE NS/prior_dominated
    "not-independent",# iii: IFN is STAT4 pathway (not independent)
    "absent",         # iv: not tested
    "absent"          # v: not tested
  )
)

evid_mat$gene <- factor(evid_mat$gene, levels=c("STAT4","IL12B","SH2B3","CD40"))
evid_mat$etype <- factor(evid_mat$etype, levels=c(
  "(i) Localization\ndetected",
  "(ii) Disease-DE\n(same target)",
  "(iii) Independent\npathway (supported)",
  "(iv) Communication\nrole (LR)",
  "(v) Spatial/\nTrajectory"))

verdict_fill <- c(
  "supported"      = "#2ecc71",
  "localization"   = "#3498db",
  "exploratory"    = "#f39c12",
  "context-only"   = "#9b59b6",
  "not-independent"= "#e74c3c",
  "absent"         = "#ecf0f1"
)
verdict_label <- c(
  "supported"      = "Supported (L3-7)",
  "localization"   = "Localization\n(detected)",
  "exploratory"    = "Exploratory\n(not powered)",
  "context-only"   = "Context only\n(gene undetected)",
  "not-independent"= "Not independent\n(same pathway)",
  "absent"         = "Absent/not\ntested"
)

# Grade annotation on right
grade_ann <- bridge %>%
  select(gene, evidence_grade) %>%
  mutate(
    label = case_when(
      evidence_grade == "cellularly-compatible"  ~ "Cellularly\ncompatible",
      evidence_grade == "localization-compatible" ~ "Localization-\ncompatible",
      evidence_grade == "localization-only"       ~ "Localization\nonly",
      evidence_grade == "no-cellular-data"        ~ "No cellular\ndata",
      TRUE ~ evidence_grade
    ),
    gene = factor(gene, levels=c("STAT4","IL12B","SH2B3","CD40"))
  )

fig1 <- ggplot(evid_mat, aes(x=etype, y=gene, fill=verdict)) +
  geom_tile(colour="white", linewidth=1.2) +
  scale_fill_manual(values=verdict_fill, labels=verdict_label, name="Evidence verdict") +
  geom_text(data=grade_ann,
            aes(x=5.8, y=gene, label=label),
            inherit.aes=FALSE, size=2.9, hjust=0, fontface="bold") +
  coord_cartesian(clip="off") +
  scale_x_discrete(position="top") +
  labs(
    title    = "Layer-2 to Layer-3 Evidence Grid: Tier-2 SS Targets",
    subtitle = paste0("Evidence types (i)-(v) rated per L3-7 consistency verdicts. ",
                      "Grade: cellularly-compatible = i/ii + independent supported context (iii/iv/v)."),
    x=NULL, y=NULL,
    caption = paste0(
      "Datasets: cngb n=16 (11 SS, 5 ctrl); cxg n=25 (11 SS, 14 ctrl); zen n=27 (17 SS, 8 Sicca).\n",
      "All L3 evidence is associational, not mechanistic. Framing: cellular compatibility only.\n",
      "Supported = L3-7 consistency gate: >=2 powered same-sign datasets + effect threshold."
    )
  ) +
  theme_minimal(base_size=11) +
  theme(
    plot.title    = element_text(face="bold", size=12),
    plot.subtitle = element_text(size=8.5, color="grey40"),
    plot.caption  = element_text(size=7.5, color="grey50", hjust=0),
    axis.text.x   = element_text(size=8, angle=0, hjust=0.5),
    axis.text.y   = element_text(size=11, face="bold"),
    legend.position = "bottom",
    legend.text   = element_text(size=7.5),
    plot.margin   = margin(t=10, r=120, b=10, l=10, unit="pt"),
    panel.grid    = element_blank()
  )

ggsave(file.path(L3FIGS,"08_evidence_grid.pdf"), fig1, width=11, height=5.5)
ggsave(file.path(L3FIGS,"08_evidence_grid.png"), fig1, width=11, height=5.5, dpi=150)
message("Figure 08_evidence_grid saved")

# =============================================================================
# FIGURE 2: CD40 genetic + cellular panel
# =============================================================================
message("Building CD40 evidence panel...")

# Panel A: CD40 localization (cngb, SS vs Control)
cd40_loc_df <- loc_raw %>%
  filter(gene=="CD40", dataset=="cngb10884425") %>%
  mutate(disease=factor(disease, levels=c("Control","SS")))

pA <- ggplot(cd40_loc_df, aes(x=reorder(celltype_harmonized, mean_expr),
                                y=mean_expr, fill=disease)) +
  geom_bar(stat="identity", position="dodge", alpha=0.85) +
  scale_fill_manual(values=c("Control"="#95a5a6","SS"="#e74c3c")) +
  coord_flip() +
  labs(
    title    = "A: CD40 expression by celltype (cngb, n=16 donors: 11 SS, 5 ctrl)",
    subtitle = "Mean normalized expression per celltype; B-cell highest in SS",
    x=NULL, y="Mean expression", fill="Disease"
  ) +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold", size=10),
        plot.subtitle=element_text(size=8, color="grey40"),
        legend.position="bottom")

# Panel B: PP.H4 by evidence grade for all 4 genes
gen_sum <- bridge %>%
  select(gene, PP_H4, evidence_grade) %>%
  mutate(gene=factor(gene, levels=rev(TIER2_GENES)))

pB <- ggplot(gen_sum, aes(x=gene, y=PP_H4, fill=evidence_grade)) +
  geom_col(alpha=0.85) +
  geom_hline(yintercept=0.5, linetype="dashed", color="grey40") +
  geom_hline(yintercept=0.8, linetype="dashed", color="grey60", linewidth=0.5) +
  scale_fill_manual(
    values=c("cellularly-compatible"  ="#2ecc71",
             "localization-compatible" ="#f39c12",
             "localization-only"       ="#3498db",
             "no-cellular-data"        ="#bdc3c7"),
    name="L3 evidence grade"
  ) +
  coord_flip() +
  scale_y_continuous(limits=c(0,1)) +
  labs(
    title    = "B: PP.H4 (coloc posterior) by L3 evidence grade",
    subtitle = "Dashed lines: PP.H4=0.5 and 0.8 thresholds; grade = cellular compatibility only",
    x=NULL, y="PP.H4"
  ) +
  theme_minimal(base_size=10) +
  theme(plot.title=element_text(face="bold", size=10),
        plot.subtitle=element_text(size=8, color="grey40"),
        legend.position="bottom",
        legend.text=element_text(size=7.5))

fig2 <- gridExtra::arrangeGrob(pA, pB, ncol=2,
  top=grid::textGrob(
    "CD40: genetically suggestive (PP.H4=0.697), localization-compatible (B-cell localization; no B-specific supported context)",
    gp=grid::gpar(fontsize=10, fontface="bold")
  ))
ggsave(file.path(L3FIGS,"08_cd40_genetic_cellular.pdf"), fig2, width=12, height=6)
ggsave(file.path(L3FIGS,"08_cd40_genetic_cellular.png"), fig2, width=12, height=6, dpi=150)
message("Figure 08_cd40_genetic_cellular saved")

# =============================================================================
# Write figure captions
# =============================================================================
captions_md <- '# Figure Captions: L3-8 Outputs

## 08_evidence_grid.pdf

**Title**: Layer-2 to Layer-3 Evidence Grid: Tier-2 SS Targets

**Datasets**:
- cngb10884425: salivary gland scRNA-seq; n=16 donors (11 SS, 5 Control); powered = 8+ celltypes
- cxg_gzmk: salivary gland scRNA-seq; n=25 donors (11 SS, 14 Control); all major celltypes powered
- zen20588865: salivary gland multimodal; n=27 donors (17 SS, 8 Sicca); powered for Acinar/T/Ductal/Plasma/Myeloid

**Evidence types**:
- (i) Localization: gene detected in SS-relevant celltype per 01_target_localization.tsv (L3-1)
- (ii) Disease-DE: pseudobulk DE of same target gene in top celltype (L3-2); powered = >=4 SS + >=3 ctrl donors
- (iii) Independent pathway context: GSEA/pathway finding rated "supported" in L3-7 and independent of the target gene
- (iv) Communication role: CD40LG-CD40 LR axis (L3-4, donor-level wilcoxon; CD40 only)
- (v) Spatial/trajectory: TLS colocalization (L3-6) or B->plasma pseudotime (L3-5); CD40 only

**Verdict coding**:
- Green (Supported): L3-7 gate met (>=2 powered, same-sign, effect threshold)
- Blue (Localization): gene detected in SS-relevant celltype
- Amber (Exploratory): present but not powered or single-cohort only
- Purple (Context only): pathway context present but gene itself undetected
- Red (Not independent): pathway overlaps with target gene mechanism
- Grey (Absent): not tested or below detection threshold

**Evidence grades** (right margin): see bridge table 08_layer2_layer3_bridge.tsv for justification.
All evidence is associational, not mechanistic.

---

## 08_cd40_genetic_cellular.pdf

**Title**: CD40: genetically suggestive (PP.H4=0.697), localization-compatible (B-cell localization; no B-specific supported context)

**Panel A**: CD40 mean normalized expression by celltype (cngb10884425, n=16 donors).
B cells show highest CD40 expression in SS (mean_expr=0.681) vs Control (mean_expr=0.362).
Note: no pseudobulk DE data available for B cells in any dataset (below donor pseudobulk threshold);
B-cell evidence relies on localization only (L3-1).

**Panel B**: PP.H4 (colocalization posterior) for all 4 Tier-2 genes, coloured by L3 evidence grade.
CD40 PP.H4=0.697 (below 0.8 high-confidence threshold); SH2B3 PP.H4=0.662; IL12B PP.H4=0.009; STAT4 PP.H4=0.0004.
Dashed lines: PP.H4=0.5 (grey) and 0.8 (light grey) conventional thresholds.
L3 evidence grade does not change genetic inference; it indicates cellular data compatibility only.

**Framing**: CD40 is genetically suggestive with B-cell localization (localization-compatible grade).
GOBP_B_CELL_ACTIVATION is L3-7 supported via structural/T celltypes, NOT B-cell-specific per L3-7 note.
No claim of mechanistic attribution or directionality is made from L3 data.
'
writeLines(captions_md, CAPTIONS)
message("Figure captions written: ", CAPTIONS)

# =============================================================================
# Write SS_layer3_summary.md
# =============================================================================
message("Writing SS_layer3_summary.md...")

# Get donor counts
cngb_ss   <- traj$n_donors_SS[traj$dataset == "cngb10884425"]
cngb_ctrl <- traj$n_donors_Control[traj$dataset == "cngb10884425"]
cxg_ss    <- traj$n_donors_SS[traj$dataset == "cxg_gzmk"]
cxg_ctrl  <- traj$n_donors_Control[traj$dataset == "cxg_gzmk"]
zen_ss    <- max(de_zen$n_donors_case[de_zen$powered == TRUE], na.rm=TRUE)
zen_sicca <- max(de_zen$n_donors_ctrl[de_zen$powered == TRUE], na.rm=TRUE)

# Use DE table for cngb and cxg donor counts (more representative than trajectory subset)
cngb_ss_de   <- max(de_cngb$n_donors_case[de_cngb$powered == TRUE], na.rm=TRUE)
cngb_ctrl_de <- max(de_cngb$n_donors_ctrl[de_cngb$powered == TRUE], na.rm=TRUE)
cxg_ss_de    <- max(de_cxg$n_donors_case[de_cxg$powered == TRUE], na.rm=TRUE)
cxg_ctrl_de  <- max(de_cxg$n_donors_ctrl[de_cxg$powered == TRUE], na.rm=TRUE)

message(sprintf("Donor counts (DE table): cngb SS=%d ctrl=%d; cxg SS=%d ctrl=%d; zen SS=%d Sicca=%d",
                 cngb_ss_de, cngb_ctrl_de, cxg_ss_de, cxg_ctrl_de, zen_ss, zen_sicca))

summary_lines <- c(
'# SS Layer 3 Single-Cell / Spatial Summary',
'',
paste0('**Generated**: 2026-07-02  '),
'**Pipeline stage**: L3-8 (final bridge + summary)  ',
'**Preceding stages**: L3-0 harmonization -> L3-1 localization -> L3-2 pseudobulk DE -> L3-3 IFN/pathway -> L3-4 CellChat LR -> L3-5 trajectory -> L3-6 spatial -> L3-7 consistency -> L3-8 bridge',
'',
'---',
'',
'## Overview',
'',
'This Layer-3 analysis maps the four Tier-2 genetic targets nominated by Layer-2',
'(MR + colocalization pipeline) onto three independent SS single-cell / spatial datasets.',
'The goal is **cellular compatibility assessment**, not mechanistic attribution.',
'All findings are associational, small-n, and non-mechanistic by design.',
'',
'**Datasets**:',
sprintf('- `cngb10884425`: salivary gland scRNA-seq (CNGB/Zenodo 10884425); n=%d SS donors, n=%d Control', cngb_ss_de, cngb_ctrl_de),
sprintf('- `cxg_gzmk`: salivary gland scRNA-seq (CELLxGENE GZMK cohort); n=%d SS donors, n=%d Control', cxg_ss_de, cxg_ctrl_de),
sprintf('- `zen20588865`: salivary gland multimodal (Zenodo 20588865, NatComm 2025); n=%d SS donors, n=%d Sicca', zen_ss, zen_sicca),
'',
'All datasets are salivary gland tissue (not PBMC). `zen20588865` uses SS-vs-Sicca',
'(non-SS sicca syndrome as comparator), not SS-vs-healthy-control.',
'',
'---',
'',
'## Layer-2 Tier-2 Targets',
'',
'Four genes passed the Layer-2 genetic filter (MR + colocalization with eQTL):',
'',
'| Gene | PP.H4 | MR p-val | OR | Genetic claim |',
'|------|-------|----------|----|--------------|',
'| CD40 | 0.697 | 0.0055 | 0.816 | suggestive |',
'| SH2B3 | 0.662 | 7.7e-4 | 3.72 | suggestive |',
'| IL12B | 0.009 | 0.0053 | 0.879 | suggestive |',
'| STAT4 | 0.0004 | 2.0e-4 | 0.115 | suggestive |',
'',
'Note: PP.H4 < 0.8 for all genes; "suggestive" framing is appropriate.',
'STAT4 and IL12B have near-zero PP.H4 (coloc not supported despite MR association).',
'',
'---',
'',
'## Layer-3 Consistency Verdicts (L3-7 gate)',
'',
'L3-7 applied: >=2 datasets same-sign + effect threshold + (padj<0.1 OR credible meta).',
'Three findings passed the gate:',
'',
'| Finding | Verdict | n_powered / n_descriptive |',
'|---------|---------|--------------------------|',
'| CXCL13 disease-DE (CD4_T) | supported | 3 / 0 |',
'| HALLMARK_INTERFERON_ALPHA_RESPONSE | supported | 3 / 0 |',
'| GOBP_B_CELL_ACTIVATION | supported | 2 / 1 |',
'',
'All CD40-specific findings (B-cell DE, CD40LG communication, trajectory, spatial) = exploratory.',
'',
'---',
'',
'## Layer-3 Bridge: Evidence Summary per Gene',
'',
'### CD40 (PP.H4=0.697, OR=0.816, MR p=0.0055)',
'',
'**Genetic framing**: genetically suggestive, localization + associational evidence only (see grade below).',
paste0('**Top celltype**: B cell (cngb mean_expr=0.681 SS vs 0.362 Control; detected).'),
'**Disease-DE**: absent in B-cell compartment (all 3 datasets: B cells below pseudobulk donor-threshold).',
'**Pathway context**: GOBP_B_CELL_ACTIVATION (L3-7 supported, 2 powered, 1 descriptive) --',
'per L3-7 corrected note, supported via pan-glandular/structural-T celltypes with NO B-cell-specific',
'confirmatory signal; L3-7 explicitly states do NOT interpret as B-cell-compartment activation.',
'This does NOT qualify as an independent supported context for CD40 B-cell compartment.',
'**Communication**: CD40LG-CD40 LR axis detected (CD4_T/Myeloid -> B/Plasma; cngb donor-level',
'wilcoxon; exploratory per L3-7; cxg Tfh-CXCL13 correlation weak rho=0.278 p=0.19).',
'**Trajectory**: B->plasma pseudotime: cxg rho=-0.687 p=0.0008 (descriptive); cngb rho=-0.323 p=0.164;',
'zen: no trajectory; n_powered=0 (L3-7: exploratory).',
'**Spatial**: TLS colocalization INCONCLUSIVE (L3-6): all24 rho=0.256 NS; partial rho controlling',
'immune_frac=-0.047 (confound ~null); SS_only rho=0.782 underpowered; zenodo 5 slides rho=0.300 NS.',
'**Evidence grade**: `localization-compatible` (B-cell localization present; disease-DE absent/NS;',
'no qualifying independent supported context pertains to CD40 B-cell compartment).',
'**Clinical**: iscalimab (anti-CD40 mAb; Phase II pSS NCT02733029); CD40-CD40L B-cell hyperactivity axis.',
'',
'---',
'',
'### SH2B3 / LNK (PP.H4=0.662, OR=3.72, MR p=7.7e-4)',
'',
'**Genetic framing**: genetically suggestive; LNK/SH2B3 is a JAK2/TPO/EPO adaptor;',
'risk allele associates with increased SS risk (OR=3.72).',
'**Top celltype**: Myeloid (mean_expr=0.484; detected cngb; consistent across datasets).',
'**Disease-DE**: Myeloid: all NS / prior_dominated across all 3 datasets (no powered DE for SH2B3).',
'**Pathway context**: HALLMARK_INTERFERON_ALPHA_RESPONSE: Myeloid independently confirmatory in ALL',
'3 datasets (cngb NES=2.74 padj=2.0e-08; cxg NES=1.95 padj=1.3e-03; zen NES=2.94 padj=4.9e-08);',
'independent of SH2B3 (JAK2 adaptor, not an IFN gene). NOTE: L3-7 best-padj celltype was structural',
'(Ductal/Acinar) overall, but the Myeloid-specific signal is separately confirmatory 3/3.',
'**Evidence grade**: `cellularly-compatible` (i: Myeloid localization +',
'iii: Myeloid-IFN independently confirmatory 3/3 datasets); caveat: no powered DE for SH2B3 itself.',
'**Clinical**: no direct SH2B3 inhibitor; JAK2 inhibitors (ruxolitinib) functionally downstream.',
'',
'---',
'',
'### IL12B (PP.H4=0.009, OR=0.879, MR p=0.0053)',
'',
'**Genetic framing**: genetically suggestive (MR passes) but PP.H4=0.009 -- eQTL coloc not supported.',
'**Top celltype**: absent from 01_target_localization.tsv (below per-celltype detection threshold).',
'**Disease-DE**: Myeloid NS (log2FC prior_dominated in cngb; absent in cxg; NS in zen).',
'**Pathway context**: IFN pathway context exists at disease level (Myeloid; supported L3-7)',
'but IL12B itself is not detected -- context is not attributable to IL12B expression.',
'**Evidence grade**: `no-cellular-data` (localization absent; DE prior_dominated; IFN context',
'present at disease level but not linked to IL12B expression in these datasets).',
'**Clinical**: ustekinumab (anti-p40 IL-12/23; Phase II pSS NCT02531009).',
'',
'---',
'',
'### STAT4 (PP.H4=0.0004, OR=0.115, MR p=2.0e-4)',
'',
'**Genetic framing**: genetically suggestive (MR: OR=0.115 p=2.0e-4, single IV) but PP.H4=0.0004 --',
'eQTL coloc not supported; MR association present but eQTL likely does not co-localize with GWAS signal.',
'**Top celltype**: CD8_T (mean_expr=0.524; detected cngb).',
'**Disease-DE**: CD8_T: all NS / prior_dominated across all 3 datasets.',
'**Pathway context**: IFN pathway (L3-7 supported) is NOT independent of STAT4 --',
'STAT4 encodes the canonical IFN-alpha/IFN-gamma transcription factor; the IFN enrichment',
'is consistent with STAT4 activity itself, not an independent context.',
'GOBP_B_CELL_ACTIVATION pertains to B cells, not CD8_T.',
'**Evidence grade**: `localization-compatible` (i: CD8_T localization + ii: DE present but NS;',
'no independent supported context for CD8_T compartment).',
'**Clinical**: no direct STAT4 inhibitor; JAK1/2 inhibitors (baricitinib) indirectly suppress STAT4.',
'',
'---',
'',
'## Evidence Grade Summary',
'',
'| Gene | PP.H4 | Top celltype | Evidence grade | Independent context |',
'|------|-------|-------------|----------------|---------------------|',
'| CD40 | 0.697 | B cell | localization-compatible | GOBP_B_CELL_ACTIVATION pan-glandular/structural, not B-specific (per L3-7) |',
'| SH2B3 | 0.662 | Myeloid | cellularly-compatible | IFN pathway (supported) |',
'| IL12B | 0.009 | undetected | no-cellular-data | none (gene undetected) |',
'| STAT4 | 0.0004 | CD8_T | localization-compatible | none (IFN not independent) |',
'',
'---',
'',
'## Key Finding: CD40 as Lead Candidate',
'',
'CD40 is the only Tier-2 gene with both B-cell localization and a genetic anchor (PP.H4=0.697),',
'though its Layer-3 cellular support is localization + associational only (grade: localization-compatible).',
'Key attributes:',
'- Highest PP.H4 (0.697, though below the 0.8 threshold)',
'- Detected in B cells with enrichment in SS vs Control',
'- GOBP_B_CELL_ACTIVATION is L3-7 supported but via structural/T celltypes, NOT B-cell-specific',
'  (per L3-7 corrected note; does NOT qualify as independent supported context for CD40 B-cell biology)',
'- Ligand-receptor axis (CD40LG-CD40) detected in CD4_T->B/Plasma (exploratory per L3-7)',
'- Existing Phase II trial (iscalimab) as translational anchor',
'',
'**Framing**: CD40 is genetically suggestive with B-cell localization and associational context.',
'Layer-3 cellular support is localization-compatible only. No claim of mechanistic attribution',
'or directionality is made from L3 data.',
'',
'---',
'',
'## Limitations',
'',
'1. **Tiny donor numbers**: cngb n=16, cxg n=25, zen n=27. Most powered analyses have',
'   <15 donors per group. Effect estimates are imprecise; single donors can drive results.',
'',
'2. **Associational, not mechanistic**: All L3 evidence (localization, DE, pathway,',
'   communication, spatial, trajectory) is observational/cross-sectional. L3-7 consistency',
'   gate improves confidence but does not establish mechanism or directionality.',
'   Genetic MR (Layer 2) provides the inferential anchor; L3 provides cellular context only.',
'',
'3. **PBMC/gland non-equivalence**: The Tier-2 gene eQTLs may derive from PBMC or',
'   whole-blood tissues, not salivary gland. eQTL-level colocalization results may not',
'   reflect gland tissue biology where the L3 data originates.',
'',
'4. **Per-spot spatial confound (CD40)**: CD40 TLS colocalization (L3-6) is INCONCLUSIVE.',
'   B-cell infiltration drives both CD40 expression and TLS score at the spot level.',
'   Partial rho controlling for immune fraction is ~null (-0.047), indicating the initial',
'   positive association is confounded by immune cell abundance, not TLS-specific.',
'',
'5. **cxg Tfh threshold-0 collapse**: In cxg_gzmk, CD40LG/Tfh fraction was computed with',
'   a zero threshold, collapsing Tfh fraction variability in some donors. This limits',
'   the CD40LG-CXCL13 donor correlation in cxg (rho=0.278 p=0.19; exploratory only).',
'',
'6. **SS-vs-Sicca contrast (zen)**: zen20588865 uses SS-vs-Sicca as the comparison,',
'   not SS-vs-healthy-control. Sicca controls are not equivalent to healthy donors;',
'   this likely attenuates DE effect sizes and reduces sensitivity.',
'',
'7. **B-cell pseudobulk gap**: CD40 disease-DE is absent in B-cell compartment across',
'   all three datasets (too few B-cell donors for pseudobulk). CD40 cellular evidence',
'   relies on localization (detectability) rather than powered DE.',
'',
'8. **Single-modality trajectory**: L3-5 trajectory analysis uses only cngb and cxg',
'   (zen lacks trajectory). The cxg rho=-0.687 finding is descriptive (n_powered=0 per',
'   L3-7) and does not establish that CD40 regulates the B->plasma transition.',
'',
'---',
'',
'## Layer-3 vs Layer-2 Framing',
'',
'Layer-3 evidence does not change Layer-2 genetic tiers. Evidence grades indicate',
'cellular compatibility, not mechanistic attribution:',
'',
'- CD40: "genetically suggestive" at PP.H4=0.697; Layer-3 grade = localization-compatible',
'  (B-cell localization present; GOBP_B_CELL_ACTIVATION supported via structural/T celltypes NOT B-specific)',
'- SH2B3: "genetically suggestive" at PP.H4=0.662; Layer-3 adds "cellularly compatible"',
'  (Myeloid IFN confirmatory 3/3 datasets; caveat: no powered direct DE)',
'- IL12B: PP.H4=0.009 (coloc not supported); Layer-3 finds no cellular evidence',
'  (grade: no-cellular-data)',
'- STAT4: PP.H4=0.0004 (coloc not supported); Layer-3 finds CD8_T localization',
'  but no independent supported context (grade: localization-compatible)',
'',
'**Overall**: Cellular data are compatible with a B-cell/myeloid role for SS-associated',
'genetic variants. The evidence is associational and exploratory. CD40 is the only Tier-2 gene',
'with both B-cell localization and a genetic anchor (PP.H4=0.697); its Layer-3 grade is',
'localization-compatible (no qualifying independent supported context for the B-cell compartment).',
'No Tier-2 gene has a powered disease-DE finding that passes the L3-7 consistency gate;',
'the pathway and B-cell activation findings (IFN, GOBP_B_CELL_ACTIVATION) reflect disease-level',
'immune dysregulation, not target-specific gene activity.',
'',
'---',
'',
'## Figures',
'',
'The following figures cover the manuscript figure set. Figures from prior modules are referenced',
'here with their evidence class; L3-8 generated two new figures.',
'',
'| Figure file | Module | Evidence class | What it shows |',
'|-------------|--------|---------------|---------------|',
'| `01_localization_heatmap.pdf` | L3-1 | descriptive/powered | pct_expr by celltype x dataset (SS group) |',
'| `02_volcano_cngb10884425.pdf` | L3-2 | powered (11 celltypes) | Volcano: pseudobulk DE per celltype, cngb |',
'| `02_volcano_cxg_gzmk.pdf` | L3-2 | powered (10 celltypes) | Volcano: pseudobulk DE per celltype, cxg |',
'| `02_volcano_zen20588865.pdf` | L3-2 | powered (5 celltypes) | Volcano: pseudobulk DE per celltype, zen |',
'| `03_pathway_heatmap.pdf` | L3-3 | powered (3/3 datasets) | Hallmark NES heatmap celltypes x datasets |',
'| `04c_cd40_bridge_scatter.pdf` | L3-4 | exploratory | Donor-level scatter: CD40LG-Tfh vs CXCL13 |',
'| `05_trajectory.pdf` | L3-5 | exploratory | B->plasma pseudotime: CD40 along trajectory |',
'| `06_spatial_cd40_colocalization.pdf` | L3-6 | exploratory (INCONCLUSIVE) | CD40 vs TLS score, capture-level Spearman |',
'| `08_evidence_grid.pdf` | L3-8 | descriptive (summary) | Evidence-type grid (i-v) x Tier-2 genes |',
'| `08_cd40_genetic_cellular.pdf` | L3-8 | descriptive (summary) | CD40 expression by celltype + PP.H4 by grade |',
''
)

writeLines(summary_lines, SUMMARY)
message("SS_layer3_summary.md written: ", SUMMARY)

# Assert Limitations section
summ_content <- readLines(SUMMARY)
stopifnot("## Limitations section must be present in SS_layer3_summary.md" =
            any(grepl("^## Limitations", summ_content)))
message("PASS: SS_layer3_summary.md contains ## Limitations section")

# Framing gate on summary
check_framing(summ_content, "SS_layer3_summary.md")
message("PASS: SS_layer3_summary.md framing gate passed")

message("\n=== L3-8 COMPLETE ===")
message("Outputs:")
message("  ", OUTTSV)
message("  ", file.path(L3FIGS, "08_evidence_grid.pdf"))
message("  ", file.path(L3FIGS, "08_cd40_genetic_cellular.pdf"))
message("  ", SUMMARY)
message("  ", CAPTIONS)
